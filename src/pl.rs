use crate::schema::{
    AlleleBytes, FilterStatus, GenotypeAllele, REF_FLAG_EXACT_SITE_ONLY, REF_FLAG_HAPLOID,
    REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT, REF_FLAG_PARTIAL_GAP, REF_FLAG_PHASED, RefBlock,
    VariantRecord,
};
use smallvec::SmallVec;

/// Number of haploid genotypes (`Number=G`) for `num_alleles` total alleles (including `REF`).
#[inline]
pub const fn haploid_pl_count(num_alleles: usize) -> usize {
    num_alleles
}

/// Number of diploid genotypes (`Number=G`) for `num_alleles` total alleles (including `REF`).
#[inline]
pub const fn diploid_pl_count(num_alleles: usize) -> usize {
    (num_alleles * (num_alleles + 1)) / 2
}

/// VCF 4.3 colexicographical 0-based index for diploid genotype `(a, b)`.
#[inline]
pub const fn diploid_pl_index(a: usize, b: usize) -> usize {
    let (u, v) = if a <= b { (a, b) } else { (b, a) };
    (v * (v + 1)) / 2 + u
}

/// Checks whether a sample's local allele (`sample_alt` with `sample_ref`), when right-padded
/// or right-trimmed to match `cohort_ref`, is identical to `cohort_alt` without allocating.
#[inline]
pub fn allele_matches_padded(
    sample_ref: &[u8],
    sample_alt: &[u8],
    cohort_ref: &[u8],
    cohort_alt: &[u8],
) -> bool {
    // Symbolic alleles like `<*>` or `*` do not get right-padded or right-trimmed with reference bases.
    if sample_alt.starts_with(b"<") || sample_alt == b"*" {
        return sample_alt == cohort_alt;
    }
    if sample_ref.len() <= cohort_ref.len() {
        if !cohort_ref.starts_with(sample_ref) {
            return false;
        }
        let pad_len = cohort_ref.len() - sample_ref.len();
        if cohort_alt.len() != sample_alt.len() + pad_len {
            return false;
        }
        if !cohort_alt.starts_with(sample_alt) {
            return false;
        }
        let ref_suffix = &cohort_ref[sample_ref.len()..];
        &cohort_alt[sample_alt.len()..] == ref_suffix
    } else {
        // `sample_ref` is longer than `cohort_ref` (e.g. after pruning an uncalled longer
        // deletion from the sample record and right-trimming `cohort_ref`).
        if !sample_ref.starts_with(cohort_ref) {
            return false;
        }
        let trim_len = sample_ref.len() - cohort_ref.len();
        if sample_alt.len() != cohort_alt.len() + trim_len {
            return false;
        }
        if !sample_alt.starts_with(cohort_alt) {
            return false;
        }
        let ref_suffix = &sample_ref[cohort_ref.len()..];
        &sample_alt[cohort_alt.len()..] == ref_suffix
    }
}

/// Strips redundant trailing bases shared across `cohort_ref` and all concrete (non-`*`)
/// `cohort_alts` while preserving at least 1 base in every allele (VCF 4.3 parsimony).
///
/// Does not trim if `cohort_alts` contains any `<...>` symbolic allele or has no concrete alleles.
#[inline]
pub fn trim_common_allele_suffix(cohort_ref: &mut AlleleBytes, cohort_alts: &mut [AlleleBytes]) {
    if cohort_alts.is_empty() || cohort_alts.iter().any(|a| a.starts_with(b"<")) {
        return;
    }

    let mut min_len = cohort_ref.len();
    let mut has_concrete = false;
    for alt in cohort_alts.iter() {
        if alt.as_slice() != b"*" {
            has_concrete = true;
            min_len = min_len.min(alt.len());
        }
    }
    if !has_concrete || min_len <= 1 {
        return;
    }

    let max_trim = min_len - 1;
    let mut trim_len = 0;
    while trim_len < max_trim {
        let ref_byte = cohort_ref[cohort_ref.len() - 1 - trim_len];
        if cohort_alts
            .iter()
            .filter(|alt| alt.as_slice() != b"*")
            .all(|alt| alt[alt.len() - 1 - trim_len] == ref_byte)
        {
            trim_len += 1;
        } else {
            break;
        }
    }

    if trim_len > 0 {
        cohort_ref.truncate(cohort_ref.len() - trim_len);
        for alt in cohort_alts.iter_mut() {
            if alt.as_slice() != b"*" {
                alt.truncate(alt.len() - trim_len);
            }
        }
    }
}

/// Returns true if the alternate allele `sample_alt` (against `sample_ref` at `var_pos`,
/// with `var_pos < target_pos`) deletes the reference base at `target_pos` (requiring `*`
/// at `target_pos`).
#[inline]
pub fn allele_deletes_pos(
    var_pos: u32,
    sample_ref: &[u8],
    sample_alt: &[u8],
    target_pos: u32,
) -> bool {
    if target_pos <= var_pos {
        return false;
    }
    if sample_alt == b"*" {
        return false;
    }
    if sample_alt.starts_with(b"<") {
        return false;
    }

    // 1. Strip any shared right-padding suffix between `sample_ref` and `sample_alt`
    let min_len = sample_ref.len().min(sample_alt.len());
    let mut trim_suffix = 0usize;
    while trim_suffix + 1 < min_len
        && sample_ref[sample_ref.len() - 1 - trim_suffix]
            == sample_alt[sample_alt.len() - 1 - trim_suffix]
    {
        trim_suffix += 1;
    }
    let min_ref = &sample_ref[..sample_ref.len() - trim_suffix];
    let min_alt = &sample_alt[..sample_alt.len() - trim_suffix];

    // Must be a net deletion whose trimmed reference span reaches `target_pos`
    if min_alt.len() >= min_ref.len() {
        return false;
    }
    let true_end = var_pos + (min_ref.len() as u32).saturating_sub(1);
    if target_pos > true_end {
        return false;
    }

    // 2. Strip any shared unchanged leading prefix (anchor bases)
    let mut prefix_len = 0usize;
    while prefix_len < min_alt.len() && min_ref[prefix_len] == min_alt[prefix_len] {
        prefix_len += 1;
    }
    let del_start = var_pos + (prefix_len.max(1) as u32);
    target_pos >= del_start
}

/// Right-pads a sample's alternate allele with trailing reference bases from `cohort_ref`.
#[inline]
pub fn normalize_allele(sample_ref: &[u8], sample_alt: &[u8], cohort_ref: &[u8]) -> AlleleBytes {
    if sample_alt.starts_with(b"<") || sample_alt == b"*" || sample_ref.len() >= cohort_ref.len() {
        return AlleleBytes::from_slice(sample_alt);
    }
    let suffix = &cohort_ref[sample_ref.len()..];
    let mut out = AlleleBytes::with_capacity(sample_alt.len() + suffix.len());
    out.extend_from_slice(sample_alt);
    out.extend_from_slice(suffix);
    out
}

/// Conservatively aggregates one or more sorted `RefBlock`s overlapping `[span_start, span_end]`.
///
/// - If `blocks` do not contiguously cover `[span_start, span_end]` (a coverage gap), returns a
///   missing `RefBlock` (`REF_FLAG_MISSING_GT`, without `REF_FLAG_HAS_GQ`) and zeroed `PL`s (`[0, 0, 0]`).
/// - If `blocks` contiguously cover `[span_start, span_end]`, aggregates conservative likelihoods
///   and depths (`max(pl_00)`, `min(pl_01)`, `min(pl_11)` normalized by `min`, `min(dp)`, `min(min_dp)`,
///   `min(gq)`), preserving `./.` missingness and non-zero `PL`s when an overlapping block is `./.`.
pub fn aggregate_ref_blocks(
    blocks: &[RefBlock],
    span_start: u32,
    span_end: u32,
) -> Option<RefBlock> {
    if blocks.is_empty() || span_start > span_end {
        return None;
    }

    if let Some(first) = blocks.first()
        && first.start <= span_start
        && first.end >= span_end
        && (!first.is_exact_site_only()
            || (first.start == span_start && first.end == span_end))
        && blocks.get(1).is_none_or(|next| next.start > span_end)
    {
        let raw_00 = first.pl_00;
        let raw_01 = first.pl_01;
        let raw_11 = first.pl_11;
        let min_pl = if raw_00 == 0 {
            0
        } else {
            raw_00.min(raw_01).min(raw_11)
        };
        let any_haploid = first.is_haploid();
        let any_missing_gt = first.is_missing();
        let all_have_gq = first.has_gq();
        let mut flags = if any_haploid { REF_FLAG_HAPLOID } else { 0 };
        if first.is_phased() && !any_haploid && !any_missing_gt {
            flags |= REF_FLAG_PHASED;
        }
        if any_missing_gt {
            flags |= REF_FLAG_MISSING_GT;
        }
        if first.has_partial_gap() {
            flags |= REF_FLAG_PARTIAL_GAP;
        }
        if all_have_gq {
            flags |= REF_FLAG_HAS_GQ;
        }
        let agg_filter = match first.filter_status() {
            FilterStatus::LowQual | FilterStatus::Other => FilterStatus::LowQual,
            f => f,
        };
        return Some(RefBlock::new_with_pl00(
            span_start,
            span_end,
            first.dp,
            first.min_dp,
            raw_00 - min_pl,
            raw_01 - min_pl,
            raw_11 - min_pl,
            if all_have_gq { first.gq } else { 0 },
            flags,
            agg_filter,
            if !any_haploid && !any_missing_gt {
                first.phase_set()
            } else {
                None
            },
        ));
    }

    let mut expected_pos = span_start;
    let mut agg_dp = u16::MAX;
    let mut min_dp = u16::MAX;
    let mut min_gq = u8::MAX;
    let mut max_pl_00: u16 = 0;
    let mut min_pl_01 = u16::MAX;
    let mut min_pl_11 = u16::MAX;
    let mut has_gap = false;
    let mut any_missing_gt = false;
    let mut any_overlap = false;
    let mut any_haploid = false;
    let mut all_phased = true;
    let mut all_have_gq = true;
    let mut agg_filter = FilterStatus::Pass;
    let mut agg_ps: Option<u32> = None;
    let mut ps_initialized = false;

    for b in blocks {
        if b.end < span_start {
            continue;
        }
        if b.start > span_end {
            break;
        }
        if b.is_exact_site_only() && (b.start < span_start || b.end > span_end) {
            continue;
        }
        any_overlap = true;

        // Check for gap before this block
        if b.start > expected_pos {
            has_gap = true;
        }
        if b.is_missing() {
            any_missing_gt = true;
        }
        if !b.has_gq() {
            all_have_gq = false;
        }
        if b.is_haploid() {
            any_haploid = true;
        }
        if !b.is_phased() {
            all_phased = false;
        }

        match b.filter_status() {
            FilterStatus::LowQual | FilterStatus::Other => agg_filter = FilterStatus::LowQual,
            FilterStatus::NoCall
                if matches!(agg_filter, FilterStatus::Pass | FilterStatus::RefCall) =>
            {
                agg_filter = FilterStatus::NoCall;
            }
            FilterStatus::RefCall if agg_filter == FilterStatus::Pass => {
                agg_filter = FilterStatus::RefCall;
            }
            _ => {}
        }

        if !ps_initialized {
            agg_ps = b.phase_set();
            ps_initialized = true;
        } else if agg_ps != b.phase_set() {
            agg_ps = None;
        }

        agg_dp = agg_dp.min(b.dp);
        min_dp = min_dp.min(b.min_dp);
        min_gq = min_gq.min(b.gq);
        max_pl_00 = max_pl_00.max(b.pl_00);
        min_pl_01 = min_pl_01.min(b.pl_01);
        min_pl_11 = min_pl_11.min(b.pl_11);

        if b.end >= expected_pos {
            expected_pos = b.end.saturating_add(1);
        }
    }

    if !any_overlap {
        return None;
    }

    if expected_pos <= span_end {
        // Span was not covered all the way to `span_end`
        has_gap = true;
    }

    let mut flags = if any_haploid { REF_FLAG_HAPLOID } else { 0 };
    if all_phased && !any_haploid && !has_gap && !any_missing_gt {
        flags |= REF_FLAG_PHASED;
    }

    if has_gap {
        Some(RefBlock::new_with_pl00(
            span_start,
            span_end,
            if agg_dp == u16::MAX { 0 } else { agg_dp },
            if min_dp == u16::MAX { 0 } else { min_dp },
            0,
            0,
            0,
            0,
            flags | REF_FLAG_MISSING_GT | REF_FLAG_PARTIAL_GAP,
            agg_filter,
            None,
        ))
    } else {
        let raw_00 = max_pl_00;
        let raw_01 = if min_pl_01 == u16::MAX { 0 } else { min_pl_01 };
        let raw_11 = if min_pl_11 == u16::MAX { 0 } else { min_pl_11 };
        let min_pl = raw_00.min(raw_01).min(raw_11);
        let pl_00 = raw_00 - min_pl;
        let pl_01 = raw_01 - min_pl;
        let pl_11 = raw_11 - min_pl;

        if any_missing_gt {
            flags |= REF_FLAG_MISSING_GT;
        }
        if all_have_gq {
            flags |= REF_FLAG_HAS_GQ;
        }

        Some(RefBlock::new_with_pl00(
            span_start,
            span_end,
            agg_dp,
            min_dp,
            pl_00,
            pl_01,
            pl_11,
            if all_have_gq { min_gq } else { 0 },
            flags,
            agg_filter,
            if !any_haploid && !any_missing_gt {
                agg_ps
            } else {
                None
            },
        ))
    }
}

/// Synthesizes a conservative `RefBlock` representing the coverage and non-`<*>` confidence
/// of a `VariantRecord` over its reference span `[v.pos, v.end_pos()]`.
#[inline]
pub fn variant_to_ref_block(v: &VariantRecord) -> RefBlock {
    let start = v.pos;
    let end = v.end_pos();
    let is_haploid = v.is_haploid();
    let is_missing = v.gt[0].is_missing() || (!is_haploid && v.gt[1].is_missing());
    let mut flags = 0u8;
    if is_missing {
        flags |= REF_FLAG_MISSING_GT;
    }
    if is_haploid {
        flags |= REF_FLAG_HAPLOID;
    }
    if v.phased && !is_haploid && !is_missing {
        flags |= REF_FLAG_PHASED;
    }

    let m_s = v.alt_alleles.len();
    let non_ref_idx = m_s + 1;
    let total_alleles = v.total_gvcf_alleles();
    let (pl_01, pl_11) = if is_missing {
        (0, 0)
    } else if is_haploid && v.pl.len() >= haploid_pl_count(total_alleles) {
        let p = v.pl[non_ref_idx];
        (p, p)
    } else if v.pl.len() >= diploid_pl_count(total_alleles) {
        let mut min_01 = u16::MAX;
        for a in 0..=m_s {
            min_01 = min_01.min(v.pl[diploid_pl_index(a, non_ref_idx)]);
        }
        if min_01 == u16::MAX {
            min_01 = u16::from(v.gq);
        }
        let p11 = v.pl[diploid_pl_index(non_ref_idx, non_ref_idx)];
        (min_01, p11)
    } else {
        let gq = u16::from(v.gq);
        (gq, gq.saturating_mul(10))
    };

    RefBlock::new_full(
        start,
        end,
        v.dp,
        v.min_dp.unwrap_or(v.dp),
        pl_01,
        pl_11,
        v.gq,
        flags,
        v.filter,
        v.ps,
    )
}

/// Conservatively aggregates sorted `RefBlock`s and any overlapping/interior `VariantRecord`s
/// across `[span_start, span_end]`.
///
/// When a multi-base variant (such as a deletion `1000..=1003` in Sample 0) overlaps a downstream
/// `VariantRecord` (such as a SNP at `1002` in Sample 1), Sample 1's `RefBlock`s are split into
/// `..=1001` and `1003..=`. Including `variants` in the span walk bridges `1002` so Sample 1 is
/// called `0/0` across `1000..=1003` instead of missing (`./.`).
pub fn aggregate_ref_blocks_with_variants(
    blocks: &[RefBlock],
    variants: &[VariantRecord],
    span_start: u32,
    span_end: u32,
) -> Option<RefBlock> {
    aggregate_ref_blocks_with_variants_scoped(blocks, variants, span_start, span_end, false)
}

/// Like [`aggregate_ref_blocks_with_variants`], with `scope_multibase_missing` set for
/// `--pVCF`-synthesized buffers so multi-base `./.` `VariantRecord`s are tagged
/// [`REF_FLAG_EXACT_SITE_ONLY`] without altering raw batch gVCF merges.
pub(crate) fn aggregate_ref_blocks_with_variants_scoped(
    blocks: &[RefBlock],
    variants: &[VariantRecord],
    span_start: u32,
    span_end: u32,
    scope_multibase_missing: bool,
) -> Option<RefBlock> {
    if span_start > span_end {
        return None;
    }
    if variants.is_empty() || variants[0].pos > span_end {
        return aggregate_ref_blocks(blocks, span_start, span_end);
    }
    // Fast path when no `VariantRecord` overlaps `[span_start, span_end]`
    let has_var_overlap = variants
        .iter()
        .take_while(|v| v.pos <= span_end)
        .any(|v| v.end_pos() >= span_start);
    if !has_var_overlap {
        return aggregate_ref_blocks(blocks, span_start, span_end);
    }

    let push_var_as_ref = |combined: &mut SmallVec<[RefBlock; 4]>, v: &VariantRecord| {
        let mut rb = variant_to_ref_block(v);
        if scope_multibase_missing && rb.is_missing() && v.ref_allele.len() > 1 {
            rb.flags |= REF_FLAG_EXACT_SITE_ONLY;
        }
        combined.push(rb);
    };

    let mut combined: SmallVec<[RefBlock; 4]> = SmallVec::new();
    let mut b_idx = 0usize;
    let mut v_idx = 0usize;

    while b_idx < blocks.len() && blocks[b_idx].end < span_start {
        b_idx += 1;
    }
    while v_idx < variants.len() && variants[v_idx].end_pos() < span_start {
        v_idx += 1;
    }

    loop {
        let next_b = blocks.get(b_idx).filter(|b| b.start <= span_end);
        let next_v = variants
            .get(v_idx)
            .filter(|v| v.pos <= span_end && v.end_pos() >= span_start);

        match (next_b, next_v) {
            (Some(b), Some(v)) => {
                if b.start <= v.pos {
                    combined.push(*b);
                    b_idx += 1;
                } else {
                    push_var_as_ref(&mut combined, v);
                    v_idx += 1;
                    // Advance past any subsequent variants that ended before `span_start`
                    while v_idx < variants.len()
                        && variants[v_idx].pos <= span_end
                        && variants[v_idx].end_pos() < span_start
                    {
                        v_idx += 1;
                    }
                }
            }
            (Some(b), None) => {
                combined.push(*b);
                b_idx += 1;
            }
            (None, Some(v)) => {
                push_var_as_ref(&mut combined, v);
                v_idx += 1;
                while v_idx < variants.len()
                    && variants[v_idx].pos <= span_end
                    && variants[v_idx].end_pos() < span_start
                {
                    v_idx += 1;
                }
            }
            (None, None) => break,
        }
    }

    aggregate_ref_blocks(&combined, span_start, span_end)
}

/// Projects a `RefBlock`'s likelihoods into a cohort site with `num_cohort_alts` concrete
/// alternate alleles (`K`) for the requested `target_ploidy` (`0`, `1`, or `2`).
///
/// - When `target_ploidy == 0`: leaves `out_pl` empty.
/// - When `target_ploidy == 1` (haploid): writes `1 + K` entries (`[0, pl_non_ref, ..., pl_non_ref]`).
/// - When `target_ploidy == 2` (diploid): writes `(K+1)(K+2)/2` entries.
#[inline]
pub fn project_ref_block_pl_with_ploidy(
    block: &RefBlock,
    num_cohort_alts: usize,
    target_ploidy: u8,
    out_pl: &mut SmallVec<[u16; 6]>,
) {
    let total_alleles = 1 + num_cohort_alts;
    out_pl.clear();

    if target_ploidy == 0 {
        return;
    }

    if target_ploidy == 1 {
        let len = haploid_pl_count(total_alleles);
        out_pl.reserve(len);
        if block.is_missing() && block.pl_00 == 0 && block.pl_01 == 0 && block.pl_11 == 0 {
            out_pl.resize(len, 0);
            return;
        }
        // In a native haploid RefBlock, compare REF (`pl_00`) vs non-REF (`pl_11`, falling back
        // to `pl_01` if `pl_11 == 0`). For a coerced diploid RefBlock, use `pl_11` directly so
        // ambiguous diploid `PL=0,990,0` projects to `[0, 0]` rather than `[0, 990]`.
        let pl_ref = block.pl_00;
        let pl_non_ref = if block.is_haploid() {
            if block.pl_11 > 0 {
                block.pl_11
            } else {
                block.pl_01
            }
        } else {
            block.pl_11
        };
        let base = pl_ref.min(pl_non_ref);
        out_pl.push(pl_ref - base);
        for _ in 1..total_alleles {
            out_pl.push(pl_non_ref - base);
        }
        return;
    }

    out_pl.reserve(diploid_pl_count(total_alleles));

    // k = 0: (0, 0) -> REF/REF
    out_pl.push(block.pl_00);

    // k = 1..=K:
    //   j = 0 -> (0, k) uses pl_01 (REF / <*>)
    //   j = 1..=k -> (j, k) uses pl_11 (<*> / <*>)
    for k in 1..total_alleles {
        out_pl.push(block.pl_01);
        for _j in 1..=k {
            out_pl.push(block.pl_11);
        }
    }
}

/// Shared PL/GT projection helper given precomputed allele mappings `sample_to_cohort` (`0..=m_s`)
/// and `cohort_to_sample` (`0..=K`).
fn project_pl_from_mapping(
    var: &VariantRecord,
    total_cohort_alleles: usize,
    target_ploidy: u8,
    sample_to_cohort: &[GenotypeAllele],
    cohort_to_sample: &[usize],
    zero_if_unseen_missing: bool,
    out_pl: &mut SmallVec<[u16; 6]>,
) -> [GenotypeAllele; 2] {
    let m_s = var.alt_alleles.len();
    let non_ref_idx = m_s + 1;
    let remap_gt = |g: GenotypeAllele| -> GenotypeAllele {
        match g.index() {
            None => GenotypeAllele::MISSING,
            Some(0) => GenotypeAllele::REF,
            Some(local_idx) if local_idx <= m_s => sample_to_cohort[local_idx],
            Some(_) => GenotypeAllele::MISSING,
        }
    };

    let sample_total_gvcf_alleles = var.total_gvcf_alleles();
    let expected_diploid_sample_pl = diploid_pl_count(sample_total_gvcf_alleles);
    let expected_haploid_sample_pl = haploid_pl_count(sample_total_gvcf_alleles);
    let all_cohort_alts_unseen =
        zero_if_unseen_missing && cohort_to_sample[1..].iter().all(|&idx| idx == non_ref_idx);

    if target_ploidy == 1 {
        let h0 = if var.is_haploid() {
            remap_gt(var.gt[0])
        } else {
            let g0 = remap_gt(var.gt[0]);
            let g1 = remap_gt(var.gt[1]);
            if g0 == g1 {
                g0
            } else {
                GenotypeAllele::MISSING
            }
        };
        let remapped_gt = [h0, GenotypeAllele::NONE];

        let num_out_pl = haploid_pl_count(total_cohort_alleles);
        out_pl.reserve(num_out_pl);

        if remapped_gt[0].is_missing() && all_cohort_alts_unseen {
            out_pl.resize(num_out_pl, 0);
            return remapped_gt;
        }

        if var.pl.len() == expected_haploid_sample_pl {
            // Native haploid PL table: direct 1-to-1 allele lookup
            for k in 0..total_cohort_alleles {
                out_pl.push(var.pl[cohort_to_sample[k]]);
            }
        } else if var.pl.len() >= expected_diploid_sample_pl {
            // Diploid PL table coerced to haploid: extract homozygous diagonal PL(sk, sk)
            let mut min_pl = u16::MAX;
            for &sk in cohort_to_sample.iter().take(total_cohort_alleles) {
                let p = var.pl[diploid_pl_index(sk, sk)];
                min_pl = min_pl.min(p);
                out_pl.push(p);
            }
            if min_pl > 0 && min_pl < u16::MAX {
                for p in out_pl.iter_mut() {
                    *p = p.saturating_sub(min_pl);
                }
            }
        } else {
            out_pl.resize(num_out_pl, 0);
        }

        return remapped_gt;
    }

    // Target ploidy == 2 (diploid)
    let remapped_gt = if var.is_haploid() {
        let g0 = remap_gt(var.gt[0]);
        [g0, g0]
    } else {
        [remap_gt(var.gt[0]), remap_gt(var.gt[1])]
    };

    let num_out_pl = diploid_pl_count(total_cohort_alleles);
    out_pl.reserve(num_out_pl);

    if (remapped_gt[0].is_missing() || remapped_gt[1].is_missing()) && all_cohort_alts_unseen {
        out_pl.resize(num_out_pl, 0);
        return remapped_gt;
    }

    if var.pl.len() >= expected_diploid_sample_pl {
        for (k, &sk) in cohort_to_sample.iter().take(total_cohort_alleles).enumerate() {
            for &sj in cohort_to_sample.iter().take(k + 1) {
                out_pl.push(var.pl[diploid_pl_index(sj, sk)]);
            }
        }
    } else if var.pl.len() == expected_haploid_sample_pl {
        // Haploid PL table projected into diploid space
        for (k, &sk) in cohort_to_sample.iter().take(total_cohort_alleles).enumerate() {
            for &sj in cohort_to_sample.iter().take(k + 1) {
                if sj == sk {
                    out_pl.push(var.pl[sk]);
                } else {
                    out_pl.push(var.pl[sj].max(var.pl[sk]));
                }
            }
        }
    } else {
        out_pl.resize(num_out_pl, 0);
    }

    remapped_gt
}

/// Projects a sample's `VariantRecord` (`GT` and `PL`) into the unified cohort allele list
/// `[cohort_ref, cohort_alts[0], ..., cohort_alts[K-1]]` under `target_ploidy` (`0`, `1`, or `2`),
/// populating `cohort_to_sample` for downstream `AD`/`VAF` remapping.
pub(crate) fn project_variant_record_pl_with_mapping(
    var: &VariantRecord,
    cohort_ref: &[u8],
    cohort_alts: &[AlleleBytes],
    target_ploidy: u8,
    out_pl: &mut SmallVec<[u16; 6]>,
    cohort_to_sample: &mut SmallVec<[usize; 8]>,
) -> [GenotypeAllele; 2] {
    out_pl.clear();
    cohort_to_sample.clear();
    if target_ploidy == 0 {
        return [GenotypeAllele::MISSING, GenotypeAllele::NONE];
    }

    let m_s = var.alt_alleles.len();
    let non_ref_idx = m_s + 1; // Index of `<*>` in the sample's gVCF PL table
    let total_cohort_alleles = 1 + cohort_alts.len();

    // Map each cohort allele (0..=K) to the sample's local allele index (0..=m_s+1)
    cohort_to_sample.reserve(total_cohort_alleles);
    cohort_to_sample.push(0); // REF -> 0

    let mut sample_to_cohort: SmallVec<[GenotypeAllele; 4]> = SmallVec::with_capacity(m_s + 1);
    sample_to_cohort.push(GenotypeAllele::REF);
    sample_to_cohort.resize(m_s + 1, GenotypeAllele::MISSING);

    for (c_idx, c_alt) in cohort_alts.iter().enumerate() {
        let cohort_allele_idx = c_idx + 1;
        let mut matched_local = None;
        for (s_idx, s_alt) in var.alt_alleles.iter().enumerate() {
            if allele_matches_padded(&var.ref_allele, s_alt, cohort_ref, c_alt) {
                matched_local = Some(s_idx + 1);
                if cohort_allele_idx < GenotypeAllele::NONE.0 as usize {
                    sample_to_cohort[s_idx + 1] = GenotypeAllele::allele(cohort_allele_idx as u16);
                }
                break;
            }
        }
        cohort_to_sample.push(matched_local.unwrap_or(non_ref_idx));
    }

    project_pl_from_mapping(
        var,
        total_cohort_alleles,
        target_ploidy,
        &sample_to_cohort,
        cohort_to_sample,
        true,
        out_pl,
    )
}

/// Projects a sample's `VariantRecord` (`GT`, `LAA`, and `LPL`) directly into its localized
/// subset of cohort alternate alleles (`out_laa`, sorted 1-based cohort `ALT` indices),
/// populating `local_to_sample` (`[0, s_idx_for_laa_0, ...]`) for `LAD`/`LVAF` extraction.
///
/// Only alleles that are called in `var.gt` or have positive `AD`/`VAF` support are localized
/// into `out_laa`, avoiding `O(K)` / `O(K^2)` dense buffer allocations on high-multiallelic sites.
pub(crate) fn project_variant_local_pl_with_ploidy(
    var: &VariantRecord,
    cohort_ref: &[u8],
    cohort_alts: &[AlleleBytes],
    target_ploidy: u8,
    out_laa: &mut SmallVec<[u16; 2]>,
    out_pl: &mut SmallVec<[u16; 6]>,
    local_to_sample: &mut SmallVec<[usize; 4]>,
) -> [GenotypeAllele; 2] {
    out_laa.clear();
    out_pl.clear();
    local_to_sample.clear();
    if target_ploidy == 0 {
        return [GenotypeAllele::MISSING, GenotypeAllele::NONE];
    }

    let m_s = var.alt_alleles.len();
    let mut sample_to_cohort: SmallVec<[GenotypeAllele; 4]> = SmallVec::with_capacity(m_s + 1);
    sample_to_cohort.push(GenotypeAllele::REF);
    sample_to_cohort.resize(m_s + 1, GenotypeAllele::MISSING);

    let mut matched_pairs: SmallVec<[(u16, usize); 4]> = SmallVec::new();
    for (s_idx, s_alt) in var.alt_alleles.iter().enumerate() {
        for (c_idx, c_alt) in cohort_alts.iter().enumerate() {
            let cohort_allele_idx = c_idx + 1;
            if allele_matches_padded(&var.ref_allele, s_alt, cohort_ref, c_alt) {
                if cohort_allele_idx < GenotypeAllele::NONE.0 as usize {
                    let c_u16 = cohort_allele_idx as u16;
                    sample_to_cohort[s_idx + 1] = GenotypeAllele::allele(c_u16);
                    let in_gt = var.gt[0].index() == Some(s_idx + 1)
                        || (!var.is_haploid() && var.gt[1].index() == Some(s_idx + 1));
                    let has_ad = var.ad.get(s_idx + 1).copied().unwrap_or(0) > 0;
                    let has_vaf = var.vaf.get(s_idx).copied().unwrap_or(0.0) > 0.0;
                    if in_gt || has_ad || has_vaf {
                        matched_pairs.push((c_u16, s_idx + 1));
                    }
                }
                break;
            }
        }
    }

    matched_pairs.sort_unstable_by_key(|&(c_u16, _)| c_u16);
    matched_pairs.dedup_by_key(|pair| pair.0);

    local_to_sample.push(0); // REF -> 0
    for &(c_u16, s_one_based) in &matched_pairs {
        out_laa.push(c_u16);
        local_to_sample.push(s_one_based);
    }

    let total_local_alleles = 1 + out_laa.len();
    let remapped_gt = project_pl_from_mapping(
        var,
        total_local_alleles,
        target_ploidy,
        &sample_to_cohort,
        local_to_sample,
        false,
        out_pl,
    );
    let is_missing_gt =
        remapped_gt[0].is_missing() && (target_ploidy == 1 || remapped_gt[1].is_missing());
    if out_laa.is_empty() && is_missing_gt {
        out_pl.clear();
    }
    remapped_gt
}

/// Projects an upstream spanning deletion `VariantRecord` (`span_var.pos < target_pos`)
/// into the downstream cohort site at `target_pos` with alternate alleles `cohort_alts`
/// (which includes `*` at some index), under `target_ploidy` (`0`, `1`, or `2`).
///
/// Returns `(remapped_gt, primary_del_local_idx)` where `primary_del_local_idx` (`1..=m_s`)
/// is the 1-based local alternate allele index in `span_var` that deletes `target_pos`.
pub fn project_spanning_variant_pl_with_ploidy(
    span_var: &VariantRecord,
    target_pos: u32,
    cohort_alts: &[AlleleBytes],
    target_ploidy: u8,
    out_pl: &mut SmallVec<[u16; 6]>,
) -> ([GenotypeAllele; 2], Option<usize>) {
    out_pl.clear();
    if target_ploidy == 0 {
        return ([GenotypeAllele::MISSING, GenotypeAllele::NONE], None);
    }

    let m_s = span_var.alt_alleles.len();
    let non_ref_idx = m_s + 1;
    let total_cohort_alleles = 1 + cohort_alts.len();

    let star_cohort_idx = cohort_alts
        .iter()
        .position(|a| a.as_slice() == b"*")
        .map(|idx| idx + 1);
    let star_allele = star_cohort_idx
        .filter(|&idx| idx < GenotypeAllele::NONE.0 as usize)
        .map(|idx| GenotypeAllele::allele(idx as u16))
        .unwrap_or(GenotypeAllele::MISSING);

    // Identify which concrete local alleles (0..=m_s) delete `target_pos` vs. carry REF at `target_pos`
    let mut primary_del_local_idx: Option<usize> = None;
    let mut sample_to_cohort: SmallVec<[GenotypeAllele; 4]> = SmallVec::with_capacity(m_s + 1);
    sample_to_cohort.push(GenotypeAllele::REF);
    let mut non_del_locals: SmallVec<[usize; 4]> = SmallVec::new();
    non_del_locals.push(0);
    let mut del_locals: SmallVec<[usize; 4]> = SmallVec::new();

    for (s_idx, s_alt) in span_var.alt_alleles.iter().enumerate() {
        let local_idx = s_idx + 1;
        if allele_deletes_pos(span_var.pos, &span_var.ref_allele, s_alt, target_pos) {
            if primary_del_local_idx.is_none()
                || span_var.gt[0].index() == Some(local_idx)
                || span_var.gt[1].index() == Some(local_idx)
            {
                primary_del_local_idx = Some(local_idx);
            }
            del_locals.push(local_idx);
            sample_to_cohort.push(star_allele);
        } else {
            // Non-deleting allele at `span_var.pos` carries reference base at `target_pos`
            non_del_locals.push(local_idx);
            sample_to_cohort.push(GenotypeAllele::REF);
        }
    }

    let del_local = primary_del_local_idx.unwrap_or(non_ref_idx);
    let mut cohort_to_sample: SmallVec<[usize; 8]> = SmallVec::with_capacity(total_cohort_alleles);
    cohort_to_sample.push(0); // REF -> 0
    for c_alt in cohort_alts {
        if c_alt.as_slice() == b"*" {
            cohort_to_sample.push(del_local);
        } else {
            cohort_to_sample.push(non_ref_idx);
        }
    }

    let normalize_pl = |pls: &mut SmallVec<[u16; 6]>| {
        if let Some(&min_pl) = pls.iter().min()
            && min_pl > 0
        {
            for p in pls.iter_mut() {
                *p -= min_pl;
            }
        }
    };

    if non_del_locals.len() == 1 && del_locals.len() <= 1 {
        let remapped_gt = project_pl_from_mapping(
            span_var,
            total_cohort_alleles,
            target_ploidy,
            &sample_to_cohort,
            &cohort_to_sample,
            false,
            out_pl,
        );
        normalize_pl(out_pl);
        return (remapped_gt, primary_del_local_idx);
    }

    // Multiple local alleles map to cohort `REF` and/or `*`: take conservative `min(PL)` across
    // each cohort allele's local allele set and re-normalize to `min(PL) == 0`.
    let non_ref_slice = [non_ref_idx];
    let cohort_local_sets = |c_idx: usize| -> &[usize] {
        if c_idx == 0 {
            non_del_locals.as_slice()
        } else if cohort_alts[c_idx - 1].as_slice() == b"*" {
            if del_locals.is_empty() {
                &non_ref_slice
            } else {
                del_locals.as_slice()
            }
        } else {
            &non_ref_slice
        }
    };

    let remap_gt = |g: GenotypeAllele| -> GenotypeAllele {
        match g.index() {
            None => GenotypeAllele::MISSING,
            Some(0) => GenotypeAllele::REF,
            Some(local_idx) if local_idx <= m_s => sample_to_cohort[local_idx],
            Some(_) => GenotypeAllele::MISSING,
        }
    };

    let sample_total_gvcf_alleles = span_var.total_gvcf_alleles();
    let expected_diploid_sample_pl = diploid_pl_count(sample_total_gvcf_alleles);
    let expected_haploid_sample_pl = haploid_pl_count(sample_total_gvcf_alleles);

    let remapped_gt = if target_ploidy == 1 {
        let h0 = if span_var.is_haploid() {
            remap_gt(span_var.gt[0])
        } else {
            let g0 = remap_gt(span_var.gt[0]);
            let g1 = remap_gt(span_var.gt[1]);
            if g0 == g1 { g0 } else { GenotypeAllele::MISSING }
        };
        let num_out_pl = haploid_pl_count(total_cohort_alleles);
        out_pl.reserve(num_out_pl);
        if span_var.pl.len() == expected_haploid_sample_pl {
            for k in 0..total_cohort_alleles {
                let best = cohort_local_sets(k)
                    .iter()
                    .map(|&sk| span_var.pl[sk])
                    .min()
                    .unwrap_or(0);
                out_pl.push(best);
            }
            normalize_pl(out_pl);
        } else if span_var.pl.len() >= expected_diploid_sample_pl {
            for k in 0..total_cohort_alleles {
                let locals_k = cohort_local_sets(k);
                let mut best = u16::MAX;
                for &a in locals_k {
                    for &b in locals_k {
                        best = best.min(span_var.pl[diploid_pl_index(a, b)]);
                    }
                }
                out_pl.push(if best == u16::MAX { 0 } else { best });
            }
            normalize_pl(out_pl);
        } else {
            out_pl.resize(num_out_pl, 0);
        }
        [h0, GenotypeAllele::NONE]
    } else {
        let gt = if span_var.is_haploid() {
            let g0 = remap_gt(span_var.gt[0]);
            [g0, g0]
        } else {
            [remap_gt(span_var.gt[0]), remap_gt(span_var.gt[1])]
        };
        let num_out_pl = diploid_pl_count(total_cohort_alleles);
        out_pl.reserve(num_out_pl);
        if span_var.pl.len() >= expected_diploid_sample_pl {
            for k in 0..total_cohort_alleles {
                let locals_k = cohort_local_sets(k);
                for j in 0..=k {
                    let locals_j = cohort_local_sets(j);
                    let mut best = u16::MAX;
                    for &a in locals_j {
                        for &b in locals_k {
                            best = best.min(span_var.pl[diploid_pl_index(a, b)]);
                        }
                    }
                    out_pl.push(if best == u16::MAX { 0 } else { best });
                }
            }
            normalize_pl(out_pl);
        } else if span_var.pl.len() == expected_haploid_sample_pl {
            let mut h_pl: SmallVec<[u16; 8]> = SmallVec::with_capacity(total_cohort_alleles);
            for k in 0..total_cohort_alleles {
                let best = cohort_local_sets(k)
                    .iter()
                    .map(|&sk| span_var.pl[sk])
                    .min()
                    .unwrap_or(0);
                h_pl.push(best);
            }
            for k in 0..total_cohort_alleles {
                for j in 0..=k {
                    if j == k {
                        out_pl.push(h_pl[k]);
                    } else {
                        out_pl.push(h_pl[j].max(h_pl[k]));
                    }
                }
            }
            normalize_pl(out_pl);
        } else {
            out_pl.resize(num_out_pl, 0);
        }
        gt
    };

    (remapped_gt, primary_del_local_idx)
}

/// Re-projects a diploid `PL` vector in place when combining a local variant call (`ALT` / `REF`)
/// with an upstream spanning deletion (`span_var` deleting `target_pos`) into a compound
/// heterozygote (`ALT/*`).
///
/// Combines the local allele likelihoods (`pl` before merging) with the upstream deletion's
/// copy-number penalties (`0`, `1`, or `2` deleting haplotype copies) and re-normalizes so
/// `min(PL) == 0`, clamping entries to `i16::MAX` (`32767`) for BCF `Int16` safety.
pub fn reproject_compound_het_spanning_pl(
    span_var: &VariantRecord,
    target_pos: u32,
    total_cohort_alleles: usize,
    star_cohort_idx: usize,
    pl: &mut SmallVec<[u16; 6]>,
) {
    if total_cohort_alleles < 2
        || star_cohort_idx == 0
        || star_cohort_idx >= total_cohort_alleles
    {
        return;
    }
    let expected_len = diploid_pl_count(total_cohort_alleles);
    if pl.len() != expected_len || pl.iter().all(|&p| p == 0) {
        return;
    }

    let m_s = span_var.alt_alleles.len();
    let mut is_deleting: SmallVec<[bool; 4]> = SmallVec::with_capacity(m_s + 1);
    is_deleting.push(false);
    for s_alt in &span_var.alt_alleles {
        is_deleting.push(allele_deletes_pos(
            span_var.pos,
            &span_var.ref_allele,
            s_alt,
            target_pos,
        ));
    }

    let sample_total_gvcf_alleles = span_var.total_gvcf_alleles();
    let expected_diploid = diploid_pl_count(sample_total_gvcf_alleles);
    let expected_haploid = haploid_pl_count(sample_total_gvcf_alleles);

    let (pl_span_0, pl_span_1, pl_span_2) = if span_var.pl.len() >= expected_diploid
        && span_var.pl.iter().any(|&p| p > 0)
    {
        let mut p0 = u16::MAX;
        let mut p1 = u16::MAX;
        let mut p2 = u16::MAX;
        for b in 0..=m_s {
            for a in 0..=b {
                let copies = usize::from(is_deleting[a]) + usize::from(is_deleting[b]);
                let val = span_var.pl[diploid_pl_index(a, b)];
                match copies {
                    0 => p0 = p0.min(val),
                    1 => p1 = p1.min(val),
                    _ => p2 = p2.min(val),
                }
            }
        }
        let p0 = if p0 == u16::MAX { 0 } else { p0 };
        let p1 = if p1 == u16::MAX { 0 } else { p1 };
        let p2 = if p2 == u16::MAX { 0 } else { p2 };
        let min_s = p0.min(p1).min(p2);
        (p0 - min_s, p1 - min_s, p2 - min_s)
    } else if span_var.pl.len() == expected_haploid && span_var.pl.iter().any(|&p| p > 0) {
        let mut min_non_del = u16::MAX;
        let mut min_del = u16::MAX;
        for a in 0..=m_s {
            let val = span_var.pl[a];
            if is_deleting[a] {
                min_del = min_del.min(val);
            } else {
                min_non_del = min_non_del.min(val);
            }
        }
        let p0 = if min_non_del == u16::MAX { 0 } else { min_non_del };
        let p2 = if min_del == u16::MAX { 0 } else { min_del };
        let p1 = p0.min(p2);
        let min_s = p0.min(p1).min(p2);
        (p0 - min_s, p1 - min_s, p2 - min_s)
    } else {
        let gq = u16::from(span_var.gq);
        (gq, 0, gq)
    };

    let old_pl = pl.clone();
    let max_bcf_pl = i16::MAX as u16;
    let mut min_out = u16::MAX;

    for k in 0..total_cohort_alleles {
        for j in 0..=k {
            let idx = diploid_pl_index(j, k);
            let raw = if j == star_cohort_idx && k == star_cohort_idx {
                old_pl[0].saturating_add(pl_span_2)
            } else if j == star_cohort_idx || k == star_cohort_idx {
                let u = if j == star_cohort_idx { k } else { j };
                let local_u = if u == 0 {
                    old_pl[0]
                } else {
                    old_pl[diploid_pl_index(0, u)].min(old_pl[diploid_pl_index(u, u)])
                };
                local_u.saturating_add(pl_span_1)
            } else {
                old_pl[idx].saturating_add(pl_span_0)
            };
            let clamped = raw.min(max_bcf_pl);
            pl[idx] = clamped;
            min_out = min_out.min(clamped);
        }
    }

    if min_out > 0 && min_out < u16::MAX {
        for p in pl.iter_mut() {
            *p -= min_out;
        }
    }
}

/// Appends synthetic `<*>` (`NON_REF`) `PL` entries to a dense `1 + k`-allele `PL` vector
/// (where `k` is the number of explicit `ALT` alleles without `<*>`), reusing an uncalled
/// zero-`AD` allele as a likelihood proxy when available and falling back to `gq` (for `0/0`
/// / `0`) or `max(max(pl), 990)` otherwise.
pub(crate) fn pad_non_ref_pl(
    k: usize,
    gt: [GenotypeAllele; 2],
    is_haploid: bool,
    gq: u8,
    ad: &[u16],
    pl: &mut SmallVec<[u16; 6]>,
) {
    let gq_u16 = u16::from(gq);
    let fallback_high = pl.iter().copied().max().unwrap_or(990).max(990);
    if is_haploid {
        if pl.len() == haploid_pl_count(1 + k) {
            let proxy_idx =
                (1..=k).find(|&u| gt[0].index() != Some(u) && ad.get(u).copied().unwrap_or(0) == 0);
            let non_ref_pl = if let Some(u) = proxy_idx {
                pl[u]
            } else if gt[0].index() == Some(0) {
                gq_u16
            } else {
                fallback_high
            };
            pl.push(non_ref_pl);
        }
    } else if pl.len() == diploid_pl_count(1 + k) {
        let proxy_idx = (1..=k).find(|&u| {
            gt[0].index() != Some(u)
                && gt[1].index() != Some(u)
                && ad.get(u).copied().unwrap_or(0) == 0
        });
        if let Some(u) = proxy_idx {
            for j in 0..=k {
                pl.push(pl[diploid_pl_index(j, u)]);
            }
            pl.push(pl[diploid_pl_index(u, u)]);
        } else {
            let is_hom_ref = gt[0].index() == Some(0) && gt[1].index() == Some(0);
            pl.push(if is_hom_ref { gq_u16 } else { fallback_high });
            for _ in 1..=k {
                pl.push(fallback_high);
            }
            pl.push(fallback_high);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schema::FilterStatus;
    use smallvec::smallvec;

    #[test]
    fn test_colexicographical_indexing() {
        assert_eq!(diploid_pl_index(0, 0), 0);
        assert_eq!(diploid_pl_index(0, 1), 1);
        assert_eq!(diploid_pl_index(1, 1), 2);
        assert_eq!(diploid_pl_index(0, 2), 3);
        assert_eq!(diploid_pl_index(1, 2), 4);
        assert_eq!(diploid_pl_index(2, 2), 5);
        assert_eq!(diploid_pl_count(3), 6);
        assert_eq!(diploid_pl_count(4), 10);
    }

    fn project_var_native(
        var: &VariantRecord,
        cohort_ref: &[u8],
        cohort_alts: &[AlleleBytes],
        out_pl: &mut SmallVec<[u16; 6]>,
    ) -> [GenotypeAllele; 2] {
        let mut mapping = SmallVec::new();
        let ploidy = if var.is_haploid() { 1 } else { 2 };
        project_variant_record_pl_with_mapping(var, cohort_ref, cohort_alts, ploidy, out_pl, &mut mapping)
    }

    #[test]
    fn test_ref_block_pl_projection_multiallelic() {
        // Sample is in a RefBlock with PL = [0, 45, 450]
        // Cohort site has 2 alternate alleles: ALT1, ALT2 (3 alleles total -> 6 PL values)
        let block = RefBlock::new(100, 200, 30, 45, 450, 45, 0);
        let mut out_pl = SmallVec::new();
        project_ref_block_pl_with_ploidy(&block, 2, 2, &mut out_pl);

        // Expected order:
        // (0,0)=0, (0,1)=45, (1,1)=450, (0,2)=45, (1,2)=450, (2,2)=450
        assert_eq!(out_pl.as_slice(), &[0, 45, 450, 45, 450, 450]);
    }

    #[test]
    fn test_variant_pl_projection_with_unseen_allele_and_padding() {
        // Sample A called SNP at pos=100: REF="A", ALT=["G"], implicit "<*>"
        // Sample A's gVCF PL for [A, G, <*>]:
        //   (A,A)=300, (A,G)=0, (G,G)=350, (A,<*>)=320, (G,<*>)=340, (<*>,<*>)=900
        let sample_a = VariantRecord {
            pos: 100,
            qual: 30.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 30,
            dp: 25,
            min_dp: None,
            ad: smallvec![12, 13],
            vaf: smallvec![0.52],
            pl: smallvec![300, 0, 350, 320, 340, 900],
            ps: None,
        };

        // Cohort at pos=100 also has a deletion from Sample B: REF="ACGT", ALT1="GCGT" (Sample A's SNP padded), ALT2="A" (Sample B's deletion)
        let cohort_ref = b"ACGT";
        let cohort_alts = [
            AlleleBytes::from_slice(b"GCGT"),
            AlleleBytes::from_slice(b"A"),
        ];

        let mut out_pl = SmallVec::new();
        let remapped_gt = project_var_native(&sample_a, cohort_ref, &cohort_alts, &mut out_pl);

        assert_eq!(
            remapped_gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        );
        // Cohort alleles: 0="ACGT"(->0), 1="GCGT"(->1), 2="A"(->2 i.e. <*>)
        // So cohort PL should match sample_a's 6-element PL table directly!
        assert_eq!(out_pl.as_slice(), &[300, 0, 350, 320, 340, 900]);

        // Now flip cohort ALT order: ALT1="A" (unseen in Sample A -> <*>), ALT2="GCGT" (Sample A's allele 1)
        let cohort_alts_flipped = [
            AlleleBytes::from_slice(b"A"),
            AlleleBytes::from_slice(b"GCGT"),
        ];
        let remapped_gt_flipped =
            project_var_native(&sample_a, cohort_ref, &cohort_alts_flipped, &mut out_pl);

        // Sample A's GT 0/1 should now be remapped to 0/2!
        assert_eq!(
            remapped_gt_flipped,
            [GenotypeAllele::REF, GenotypeAllele::allele(2)]
        );
        // Cohort alleles: 0->0(A), 1->2(<*>), 2->1(G)
        // (0,0) -> (0,0) = 300
        // (0,1) -> (0,2) = 320
        // (1,1) -> (2,2) = 900
        // (0,2) -> (0,1) = 0
        // (1,2) -> (2,1) = (1,2) = 340
        // (2,2) -> (1,1) = 350
        assert_eq!(out_pl.as_slice(), &[300, 320, 900, 0, 340, 350]);
    }

    #[test]
    fn test_aggregate_ref_blocks_across_deletion_span() {
        let blocks = [
            RefBlock::new(95, 101, 30, 60, 900, 60, 0),
            RefBlock::new(102, 110, 18, 24, 300, 24, 0),
        ];

        // Span 100..=103 crosses both blocks -> takes conservative minimum
        let agg = aggregate_ref_blocks(&blocks, 100, 103).unwrap();
        assert!(!agg.is_missing());
        assert_eq!(agg.min_dp, 18);
        assert_eq!(agg.gq, 24);
        assert_eq!(agg.pl_01, 24);
        assert_eq!(agg.pl_11, 300);

        // Gap in coverage (100..=115 extends past 110) -> marked missing
        let agg_gap = aggregate_ref_blocks(&blocks, 100, 115).unwrap();
        assert!(agg_gap.is_missing());
        assert!(!agg_gap.has_gq());
        assert_eq!(agg_gap.pl_array(), [0, 0, 0]);
    }

    #[test]
    fn test_haploid_ref_block_pl_coercion_and_native_fallback() {
        // 1. DeepVariant sex-aware diploid RefBlock: PL=0,9959,539 -> haploid [0, 539]
        let dv_block = RefBlock::new(2_781_480, 2_781_926, 17, 9959, 539, 50, 0);
        let mut out_pl = SmallVec::new();
        project_ref_block_pl_with_ploidy(&dv_block, 1, 1, &mut out_pl);
        assert_eq!(out_pl.as_slice(), &[0, 539]);

        // 2. Ambiguous diploid RefBlock: PL=0,990,0 -> haploid [0, 0] (NOT [0, 990])
        let ambig_block = RefBlock::new(2_844_628, 2_844_700, 3, 990, 0, 0, 0);
        project_ref_block_pl_with_ploidy(&ambig_block, 1, 1, &mut out_pl);
        assert_eq!(out_pl.as_slice(), &[0, 0]);

        // 3. Native haploid RefBlock with pl_01=45, pl_11=0 -> falls back to pl_01 -> [0, 45]
        let native_hap = RefBlock::new(5_000_001, 5_000_100, 20, 45, 0, 40, REF_FLAG_HAPLOID);
        project_ref_block_pl_with_ploidy(&native_hap, 1, 1, &mut out_pl);
        assert_eq!(out_pl.as_slice(), &[0, 45]);
    }

    #[test]
    fn test_allele_deletes_pos_ignores_symbolic_star() {
        // A `*` allele from an upstream deletion never defines a new deletion span.
        assert!(!allele_deletes_pos(1000, b"ACGTACGT", b"*", 1002));
        // Concrete deletion still deletes covered positions.
        assert!(allele_deletes_pos(1000, b"ACGTACGT", b"A", 1002));
    }

    #[test]
    fn test_missing_ref_block_preserves_nonzero_pl00_and_unseen_nocall_zeroes_pl() {
        // 1-bp `./.` RefBlock with PL = [29, 0, 2369] and GQ = 0
        let missing_rb = RefBlock::new_with_pl00(
            2701,
            2701,
            448,
            448,
            29,
            0,
            2369,
            0,
            REF_FLAG_MISSING_GT | REF_FLAG_HAS_GQ,
            FilterStatus::Pass,
            None,
        );
        let agg = aggregate_ref_blocks(&[missing_rb], 2701, 2701).unwrap();
        assert!(agg.is_missing());
        assert!(agg.has_gq());
        assert_eq!(agg.gq, 0);
        assert_eq!(agg.pl_array(), [29, 0, 2369]);

        let mut pl_out = SmallVec::new();
        project_ref_block_pl_with_ploidy(&agg, 2, 2, &mut pl_out);
        assert_eq!(pl_out.as_slice(), &[29, 0, 2369, 0, 2369, 2369]);

        // `./.` VariantRecord whose local ALT ("TC") is not in cohort ALTs (["TA"]) -> zeroes PL
        let nocall_unseen = VariantRecord {
            pos: 1422,
            qual: 0.3,
            filter: FilterStatus::NoCall,
            ref_allele: AlleleBytes::from_slice(b"T"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"TC")],
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            phased: false,
            gq: 12,
            dp: 249,
            min_dp: None,
            ad: smallvec![26, 54, 0],
            vaf: smallvec![0.2169, 0.0],
            pl: smallvec![0, 15, 13, 990, 990, 990],
            ps: None,
        };
        let gt_unseen = project_var_native(
            &nocall_unseen,
            b"T",
            &[AlleleBytes::from_slice(b"TA")],
            &mut pl_out,
        );
        assert_eq!(
            gt_unseen,
            [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
        );
        assert_eq!(pl_out.as_slice(), &[0, 0, 0]);

        // `./.` VariantRecord whose local ALT matches cohort ALT ("TA") -> preserves PL
        let gt_seen = project_var_native(
            &nocall_unseen,
            b"T",
            &[AlleleBytes::from_slice(b"TC")],
            &mut pl_out,
        );
        assert_eq!(gt_seen, [GenotypeAllele::MISSING, GenotypeAllele::MISSING]);
        assert_eq!(pl_out.as_slice(), &[0, 15, 13]);
    }

    #[test]
    fn test_reproject_compound_het_spanning_pl() {
        // Upstream het deletion ACGT -> A at pos=1000 overlapping pos=1002
        let span_var = VariantRecord {
            pos: 1000,
            qual: 55.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGT"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 42,
            dp: 24,
            min_dp: None,
            ad: smallvec![12, 12, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![360, 0, 340, 390, 370, 800],
            ps: None,
        };

        // 1. Biallelic + '*' (cohort alleles: [REF, T, *], star_idx = 2)
        let mut pl = smallvec![300, 0, 280, 330, 310, 750];
        reproject_compound_het_spanning_pl(&span_var, 1002, 3, 2, &mut pl);
        assert_eq!(pl.as_slice(), &[660, 360, 640, 300, 0, 640]);
        let min_idx = pl.iter().enumerate().min_by_key(|&(_, &v)| v).unwrap().0;
        assert_eq!(min_idx, diploid_pl_index(1, 2)); // argmin == (T, *)

        // 2. Multiallelic + '*' (cohort alleles: [REF, T, C, *], star_idx = 3)
        // Suppose sample had local call on C (index 2): PL(0/2)=0, PL(2/2)=250, PL(0/0)=350
        let mut multi_pl = smallvec![
            350, // 0/0
            400, 990, // 0/1, 1/1
            0, 990, 250, // 0/2, 1/2, 2/2
            450, 990, 420, 990, // 0/3, 1/3, 2/3, 3/3
        ];
        reproject_compound_het_spanning_pl(&span_var, 1002, 4, 3, &mut multi_pl);
        assert_eq!(multi_pl[diploid_pl_index(2, 3)], 0); // argmin == (2, *)
        assert_eq!(multi_pl[diploid_pl_index(0, 0)], 710); // 350 + 360
        assert_eq!(multi_pl[diploid_pl_index(0, 2)], 360); // 0 + 360 (AQ(*) = 360!)
        assert_eq!(multi_pl[diploid_pl_index(0, 3)], 350); // 350 + 0 (AQ(C) = 350!)
        assert_eq!(multi_pl[diploid_pl_index(3, 3)], 690); // 350 + 340

        // 3. Clamping at i16::MAX (32767) and all-zero PL no-op
        let mut big_pl = smallvec![32700, 0, 32700, 32700, 32700, 32700];
        reproject_compound_het_spanning_pl(&span_var, 1002, 3, 2, &mut big_pl);
        assert!(big_pl.iter().all(|&p| p <= i16::MAX as u16));

        let mut zero_pl = smallvec![0, 0, 0, 0, 0, 0];
        reproject_compound_het_spanning_pl(&span_var, 1002, 3, 2, &mut zero_pl);
        assert_eq!(zero_pl.as_slice(), &[0, 0, 0, 0, 0, 0]);
    }

    #[test]
    fn test_multiallelic_upstream_spanning_deletion_pl_projection_and_normalization() {
        // Case 1 (25:34856194 -> 25:34856201): 1|2 where allele 1 deletes target_pos and allele 2 is non-deleting insertion
        let span_mixed = VariantRecord {
            pos: 34_856_194,
            qual: 91.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"AAAAAAAAC"),
            alt_alleles: smallvec![
                AlleleBytes::from_slice(b"A"),
                AlleleBytes::from_slice(b"AAACAAAAAAAC"),
            ],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: true,
            gq: 48,
            dp: 33,
            min_dp: None,
            ad: smallvec![6, 11, 15, 0],
            vaf: smallvec![0.333333, 0.454545, 0.0],
            pl: smallvec![72, 36, 66, 30, 0, 58, 990, 990, 990, 990],
            ps: Some(34_825_202),
        };
        let cohort_alts = [
            AlleleBytes::from_slice(b"AAAAC"),
            AlleleBytes::from_slice(b"*"),
        ];
        let mut out_pl = SmallVec::new();
        let (gt, del_idx) = project_spanning_variant_pl_with_ploidy(
            &span_mixed,
            34_856_201,
            &cohort_alts,
            2,
            &mut out_pl,
        );
        assert_eq!(gt, [GenotypeAllele::allele(2), GenotypeAllele::REF]);
        assert_eq!(del_idx, Some(1));
        assert_eq!(out_pl.as_slice(), &[30, 990, 990, 0, 990, 66]);
        assert_eq!(out_pl.iter().copied().min(), Some(0));
        assert_eq!(out_pl[diploid_pl_index(0, 2)], 0);

        // Case 2: 1/2 where BOTH alleles 1 and 2 delete target_pos
        let span_both_del = VariantRecord {
            pos: 1000,
            qual: 80.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGTA"),
            alt_alleles: smallvec![
                AlleleBytes::from_slice(b"A"),
                AlleleBytes::from_slice(b"AC"),
            ],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: false,
            gq: 40,
            dp: 30,
            min_dp: None,
            ad: smallvec![2, 14, 14, 0],
            vaf: smallvec![0.4667, 0.4667, 0.0],
            pl: smallvec![80, 45, 50, 40, 0, 48, 990, 990, 990, 990],
            ps: None,
        };
        let cohort_alts_2 = [AlleleBytes::from_slice(b"T"), AlleleBytes::from_slice(b"*")];
        let (gt2, _) = project_spanning_variant_pl_with_ploidy(
            &span_both_del,
            1002,
            &cohort_alts_2,
            2,
            &mut out_pl,
        );
        assert_eq!(gt2, [GenotypeAllele::allele(2), GenotypeAllele::allele(2)]);
        assert_eq!(out_pl.iter().copied().min(), Some(0));
        assert_eq!(out_pl[diploid_pl_index(2, 2)], 0);
        assert_eq!(out_pl[diploid_pl_index(0, 0)], 80);
        assert_eq!(out_pl[diploid_pl_index(0, 2)], 40);
    }

    #[test]
    fn test_exact_site_only_missing_refblock_containment() {
        let mk_missing_var = |pos: u32, ref_b: &[u8]| VariantRecord {
            pos,
            qual: 0.0,
            filter: FilterStatus::LowQual,
            ref_allele: AlleleBytes::from_slice(ref_b),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            phased: false,
            gq: 0,
            dp: 5,
            min_dp: Some(5),
            ad: smallvec![3, 2],
            vaf: smallvec![0.4],
            pl: smallvec![0, 0, 0],
            ps: None,
        };

        // Raw `variant_to_ref_block` never sets `REF_FLAG_EXACT_SITE_ONLY` (preserving regular
        // batch gVCF coverage like `DP`/`FT`/`RNC=II` inside raw multi-base `NoCall` records).
        let mb_var = mk_missing_var(1000, b"CT"); // 1000..=1001
        assert!(!variant_to_ref_block(&mb_var).is_exact_site_only());
        let raw_sub = aggregate_ref_blocks_with_variants(&[], std::slice::from_ref(&mb_var), 1001, 1001).unwrap();
        assert!(raw_sub.is_missing() && raw_sub.dp == 5 && raw_sub.filter == FilterStatus::LowQual as u8);

        // When `scope_multibase_missing` is true (`--pVCF`), partial overlaps do not poison `0/0`,
        // while exact matches and wholly contained interior spans (`3001..=3002` in `3000..=3002`)
        // still apply.
        let exact = aggregate_ref_blocks_with_variants_scoped(&[], std::slice::from_ref(&mb_var), 1000, 1001, true).unwrap();
        assert!(exact.is_missing() && exact.dp == 5);
        assert!(aggregate_ref_blocks_with_variants_scoped(&[], std::slice::from_ref(&mb_var), 1001, 1001, true).is_none());

        let homref = RefBlock::new(1001, 1005, 25, 40, 400, 40, 0);
        let dn = aggregate_ref_blocks_with_variants_scoped(&[homref], &[mb_var], 1001, 1001, true).unwrap();
        assert!(!dn.is_missing() && dn.gq == 40);

        let up_miss = mk_missing_var(2006, b"TTCTTCTTC"); // 2006..=2014
        let up_ref = RefBlock::new(2000, 2007, 25, 40, 400, 40, 0);
        let up = aggregate_ref_blocks_with_variants_scoped(&[up_ref], &[up_miss], 2000, 2007, true).unwrap();
        assert!(!up.is_missing() && up.gq == 40);

        let interior = mk_missing_var(3001, b"CT"); // 3001..=3002
        let pre = RefBlock::new(3000, 3000, 25, 40, 400, 40, 0);
        let spanned = aggregate_ref_blocks_with_variants_scoped(&[pre], &[interior], 3000, 3002, true).unwrap();
        assert!(spanned.is_missing());
        assert_eq!(spanned.dp, 5);
        assert_eq!(spanned.filter, FilterStatus::LowQual as u8);
    }
}
