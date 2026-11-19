use crate::index::TargetInterval;
use crate::pl::{
    allele_deletes_pos, allele_matches_padded, normalize_allele, trim_common_allele_suffix,
};
use crate::ploidy::{ContigPloidyContext, EffectivePloidy, PloidyConfig};
use crate::schema::{AlleleBytes, FilterStatus, PackedWindowBuffer, VariantRecord};
use smallvec::SmallVec;

/// A unified cohort variant site discovered within a Micro-Window.
#[derive(Debug, Clone, PartialEq)]
pub struct UnifiedSite {
    /// 1-based genomic coordinate on the contig.
    pub pos: u32,
    /// Minimally right-trimmed reference allele across all called alleles at `pos`.
    pub ref_allele: AlleleBytes,
    /// Deduplicated concrete alternate alleles, normalized and minimally right-trimmed to `ref_allele`.
    pub alt_alleles: SmallVec<[AlleleBytes; 2]>,
    /// Deduplicated uncalled candidate alternate alleles observed at `pos` that were pruned from
    /// `alt_alleles` and recorded in `INFO/UNCALLED`.
    pub uncalled_alts: SmallVec<[AlleleBytes; 1]>,
    /// Cohort-level `QUAL` (maximum `QUAL` observed across qualifying sample variant records at `pos`).
    pub qual: f32,
}

impl UnifiedSite {
    /// Inclusive 1-based end coordinate of this unified site's reference allele.
    #[inline]
    pub fn end_pos(&self) -> u32 {
        self.pos + (self.ref_allele.len() as u32).saturating_sub(1)
    }

    /// Returns the maximum number of distinct single-base homopolymer indel alleles (across both
    /// called `alt_alleles` and pruned `uncalled_alts`) that expand or contract the same 1-bp
    /// nucleotide motif (`A`, `C`, `G`, or `T`).
    ///
    /// PacBio HiFi polymerase stutter artifacts typically produce `>= 2` alleles of varying length
    /// for the same single-base motif (either across samples in `ALT` or as uncalled pileup
    /// candidates in `INFO/UNCALLED`).
    pub fn max_homopolymer_indel_alleles(&self) -> usize {
        let mut counts = [0usize; 4]; // [A, C, G, T]
        let mut record_base = |b: u8| {
            let idx = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return,
            };
            counts[idx] += 1;
        };

        for alt in &self.alt_alleles {
            if let Some(base) = homopolymer_indel_base(&self.ref_allele, alt) {
                record_base(base);
            }
        }

        for u_alt in &self.uncalled_alts {
            let (u_ref, u_seq) = match u_alt.iter().position(|&b| b == b'>') {
                Some(sep) => (&u_alt[..sep], &u_alt[sep + 1..]),
                None => (self.ref_allele.as_slice(), u_alt.as_slice()),
            };
            if let Some(base) = homopolymer_indel_base(u_ref, u_seq) {
                record_base(base);
            }
        }

        counts.into_iter().max().unwrap_or(0)
    }
}

/// If `(ref_bytes, alt_bytes)` is a pure insertion or deletion whose inserted/deleted sequence
/// consists entirely of a single repeated nucleotide (`A`, `C`, `G`, or `T`), returns that
/// uppercase nucleotide byte (`Some(b'A' | b'C' | b'G' | b'T')`).
#[inline]
pub fn homopolymer_indel_base(ref_bytes: &[u8], alt_bytes: &[u8]) -> Option<u8> {
    if alt_bytes.is_empty()
        || ref_bytes.is_empty()
        || alt_bytes.starts_with(b"<")
        || alt_bytes == b"*"
        || ref_bytes.len() == alt_bytes.len()
    {
        return None;
    }

    let min_len = ref_bytes.len().min(alt_bytes.len());
    let mut prefix = 0usize;
    while prefix < min_len
        && ref_bytes[prefix].to_ascii_uppercase() == alt_bytes[prefix].to_ascii_uppercase()
    {
        prefix += 1;
    }
    if prefix == 0 {
        return None;
    }

    let ref_rem = &ref_bytes[prefix..];
    let alt_rem = &alt_bytes[prefix..];
    let rem_min = ref_rem.len().min(alt_rem.len());
    let mut suffix = 0usize;
    while suffix < rem_min
        && ref_rem[ref_rem.len() - 1 - suffix].to_ascii_uppercase()
            == alt_rem[alt_rem.len() - 1 - suffix].to_ascii_uppercase()
    {
        suffix += 1;
    }

    let ref_mid = &ref_rem[..ref_rem.len() - suffix];
    let alt_mid = &alt_rem[..alt_rem.len() - suffix];

    let delta = match (ref_mid.is_empty(), alt_mid.is_empty()) {
        (false, true) => ref_mid,
        (true, false) => alt_mid,
        _ => return None,
    };

    let base = delta[0].to_ascii_uppercase();
    if !matches!(base, b'A' | b'C' | b'G' | b'T') {
        return None;
    }
    if delta.iter().all(|b| b.to_ascii_uppercase() == base) {
        Some(base)
    } else {
        None
    }
}

/// Returns true if a `VariantRecord` qualifies to trigger a cohort variant site and contribute
/// concrete `ALT` alleles (i.e., either `FILTER=PASS` or at least one called non-reference allele).
#[inline]
pub fn is_qualifying_variant(var: &VariantRecord) -> bool {
    if var.filter == FilterStatus::Pass {
        return true;
    }
    var.gt
        .iter()
        .any(|g| matches!(g.index(), Some(idx) if idx >= 1))
}

/// Returns true if the 1-based alternate allele index `local_idx` (`1..=var.alt_alleles.len()`)
/// is called in `var.gt` under the sample's `eff_ploidy` at this site.
#[inline]
pub fn is_local_allele_called(
    var: &VariantRecord,
    local_idx: usize,
    eff_ploidy: EffectivePloidy,
) -> bool {
    match eff_ploidy {
        EffectivePloidy::Zero => false,
        EffectivePloidy::Haploid => {
            if var.is_haploid() {
                var.gt[0].index() == Some(local_idx)
            } else {
                // Diploid record coerced to haploid: only homozygous calls `a/a` survive coercion
                var.gt[0] == var.gt[1] && var.gt[0].index() == Some(local_idx)
            }
        }
        EffectivePloidy::Diploid => {
            if var.is_haploid() {
                var.gt[0].index() == Some(local_idx)
            } else {
                var.gt[0].index() == Some(local_idx) || var.gt[1].index() == Some(local_idx)
            }
        }
    }
}

/// Returns true if `var` (starting at `var.pos < target_pos`) has at least one called alternate
/// allele under `eff_ploidy` that deletes the reference base at `target_pos` (`*`).
#[inline]
pub fn has_called_spanning_deletion(
    var: &VariantRecord,
    target_pos: u32,
    eff_ploidy: EffectivePloidy,
) -> bool {
    if target_pos <= var.pos || target_pos > var.end_pos() || eff_ploidy == EffectivePloidy::Zero {
        return false;
    }
    for (alt_idx, alt) in var.alt_alleles.iter().enumerate() {
        if is_local_allele_called(var, alt_idx + 1, eff_ploidy)
            && allele_deletes_pos(var.pos, &var.ref_allele, alt, target_pos)
        {
            return true;
        }
    }
    false
}

/// Discovers and unifies all cohort variant sites within `[window_start, window_end]`
/// across `sample_windows`.
///
/// - Only positions with at least one qualifying `VariantRecord` (`PASS` or non-`0/0` call)
///   become `UnifiedSite`s; positions where all samples have `RefBlock`s or `0/0` `RefCall`s
///   are skipped.
/// - Uncalled candidate `ALT` alleles (`AC=0`) are pruned when at least one alternate allele
///   is called at `pos`, and shared trailing reference bases across `REF` and `ALT` are
///   right-trimmed to their minimal VCF 4.3 representation.
pub fn unify_window_sites(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
) -> Vec<UnifiedSite> {
    unify_window_sites_filtered(sample_windows, window_start, window_end, None)
}

/// Formats a pruned uncalled candidate allele `(sample_ref, sample_alt)` relative to
/// `cohort_ref` for `INFO/UNCALLED`.
#[inline]
pub(crate) fn format_uncalled_alt(s_ref: &[u8], s_alt: &[u8], cohort_ref: &[u8]) -> AlleleBytes {
    if s_alt.starts_with(b"<") || s_alt == b"*" {
        return AlleleBytes::from_slice(s_alt);
    }
    let min_len = s_ref.len().min(s_alt.len());
    let mut trim = 0;
    while trim + 1 < min_len && s_ref[s_ref.len() - 1 - trim] == s_alt[s_alt.len() - 1 - trim] {
        trim += 1;
    }
    let min_ref = &s_ref[..s_ref.len() - trim];
    let min_alt = &s_alt[..s_alt.len() - trim];
    if min_ref.len() <= cohort_ref.len() && cohort_ref.starts_with(min_ref) {
        normalize_allele(min_ref, min_alt, cohort_ref)
    } else {
        // Uncalled deletion spanning beyond the trimmed `cohort_ref`
        let mut desc = AlleleBytes::with_capacity(min_ref.len() + 1 + min_alt.len());
        desc.extend_from_slice(min_ref);
        desc.push(b'>');
        desc.extend_from_slice(min_alt);
        desc
    }
}

/// Discovers and unifies cohort variant sites within `[window_start, window_end]`, optionally
/// filtering emitted sites to those whose reference span `[pos, end_pos()]` overlaps at least
/// one interval in `target_intervals`.
pub fn unify_window_sites_filtered(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
) -> Vec<UnifiedSite> {
    unify_window_sites_with_ploidy(
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        None,
    )
}

/// Discovers and unifies cohort variant sites within `[window_start, window_end]`, optionally
/// filtering by `target_intervals` and ignoring samples whose effective ploidy at `(contig, pos)`
/// is [`EffectivePloidy::Zero`] (e.g. female `XX` samples on `chrY`).
pub fn unify_window_sites_with_ploidy(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
    ploidy_context: Option<(&str, &[String], &PloidyConfig)>,
) -> Vec<UnifiedSite> {
    let owned_ctx = ploidy_context.map(|(contig_name, sample_names, cfg)| {
        ContigPloidyContext::new(contig_name, sample_names, cfg)
    });
    unify_window_sites_with_context(
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        owned_ctx.as_ref(),
    )
}

/// Discovers and unifies cohort variant sites within `[window_start, window_end]` using a
/// pre-resolved [`ContigPloidyContext`] and flat sorted vector grouping (zero `BTreeMap` or
/// `HashMap` allocations).
pub fn unify_window_sites_with_context(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
    contig_ploidy: Option<&ContigPloidyContext>,
) -> Vec<UnifiedSite> {
    unify_window_sites_with_options(
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        contig_ploidy,
        true,
    )
}

/// Discovers and unifies cohort variant sites within `[window_start, window_end]`, optionally
/// injecting symbolic spanning deletion (`*`) alleles when `spanning_deletions` is `true`.
pub fn unify_window_sites_with_options(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
    contig_ploidy: Option<&ContigPloidyContext>,
    spanning_deletions: bool,
) -> Vec<UnifiedSite> {
    if let Some(ivs) = target_intervals {
        if ivs.is_empty() {
            return Vec::new();
        }
    }

    let total_variants: usize = sample_windows.iter().map(|b| b.variants.len()).sum();
    if total_variants == 0 {
        return Vec::new();
    }

    // Flat buffer of `(pos, eff_ploidy, var)` pushed in monotonic `(s_idx, v_idx)` order
    // and stably sorted by `pos` so `(s_idx, v_idx)` tie-breaking order is preserved.
    let mut flat_records: Vec<(u32, EffectivePloidy, &VariantRecord)> =
        Vec::with_capacity(total_variants);
    let mut multi_base_records: Vec<(usize, &VariantRecord)> = Vec::new();

    for (s_idx, sample_buf) in sample_windows.iter().enumerate() {
        for var in &sample_buf.variants {
            let var_end = var.end_pos();
            if var_end < window_start || var.pos > window_end {
                continue;
            }
            let eff_ploidy = if let Some(ctx) = contig_ploidy {
                ctx.effective_ploidy_for_sample(s_idx, var.pos, var_end, var.is_haploid())
            } else if var.is_haploid() {
                EffectivePloidy::Haploid
            } else {
                EffectivePloidy::Diploid
            };
            if eff_ploidy == EffectivePloidy::Zero {
                continue;
            }
            if spanning_deletions && is_qualifying_variant(var) && var_end > var.pos {
                multi_base_records.push((s_idx, var));
            }
            if var.pos >= window_start {
                flat_records.push((var.pos, eff_ploidy, var));
            }
        }
    }

    if flat_records.is_empty() {
        return Vec::new();
    }

    flat_records.sort_by_key(|&(pos, _, _)| pos);

    let mut unified_sites = Vec::with_capacity(flat_records.len().min(4096));
    let mut group_start = 0usize;

    while group_start < flat_records.len() {
        let pos = flat_records[group_start].0;
        let mut group_end = group_start + 1;
        while group_end < flat_records.len() && flat_records[group_end].0 == pos {
            group_end += 1;
        }
        let records = &flat_records[group_start..group_end];
        group_start = group_end;

        // 1. Find the longest REF allele and max QUAL across qualifying records at `pos`
        let mut qualifying_iter = records
            .iter()
            .filter(|&&(_, _, r)| is_qualifying_variant(r));
        let Some(&(_, _, first_q)) = qualifying_iter.next() else {
            continue;
        };
        let mut longest_ref: &[u8] = &first_q.ref_allele;
        let mut max_qual: f32 = first_q.qual.max(0.0);
        for &(_, _, r) in qualifying_iter {
            if r.ref_allele.len() > longest_ref.len() {
                longest_ref = &r.ref_allele;
            }
            if r.qual > max_qual {
                max_qual = r.qual;
            }
        }

        let mut cohort_ref = AlleleBytes::from_slice(longest_ref);

        // 2. Collect called concrete ALT alleles (pruning uncalled candidate alleles)
        let mut cohort_alts: SmallVec<[AlleleBytes; 2]> = SmallVec::new();
        for &(_, eff_ploidy, r) in records {
            let same_ref = r.ref_allele.as_slice() == cohort_ref.as_slice();
            for (alt_idx, alt) in r.alt_alleles.iter().enumerate() {
                if !is_local_allele_called(r, alt_idx + 1, eff_ploidy) {
                    continue;
                }
                if same_ref {
                    if alt.as_slice() == cohort_ref.as_slice()
                        || cohort_alts.iter().any(|c| c.as_slice() == alt.as_slice())
                    {
                        continue;
                    }
                    cohort_alts.push(alt.clone());
                    continue;
                }
                let norm_alt = normalize_allele(&r.ref_allele, alt, &cohort_ref);
                if norm_alt.as_slice() == cohort_ref.as_slice() {
                    continue;
                }
                if !cohort_alts.contains(&norm_alt) {
                    cohort_alts.push(norm_alt);
                }
            }
        }

        // Fallback for `FILTER=PASS` records with `GT=0/0` where no alternate allele was called
        // across any sample at `pos` (emitted downstream with `FILTER=RefCall` and `AC=0`).
        let mut used_uncalled_fallback = false;
        if cohort_alts.is_empty() {
            used_uncalled_fallback = true;
            for &(_, _, r) in records {
                if r.filter != FilterStatus::Pass {
                    continue;
                }
                let same_ref = r.ref_allele.as_slice() == cohort_ref.as_slice();
                for alt in &r.alt_alleles {
                    if same_ref {
                        if alt.as_slice() == cohort_ref.as_slice()
                            || cohort_alts.iter().any(|c| c.as_slice() == alt.as_slice())
                        {
                            continue;
                        }
                        cohort_alts.push(alt.clone());
                        continue;
                    }
                    let norm_alt = normalize_allele(&r.ref_allele, alt, &cohort_ref);
                    if norm_alt.as_slice() == cohort_ref.as_slice() {
                        continue;
                    }
                    if !cohort_alts.contains(&norm_alt) {
                        cohort_alts.push(norm_alt);
                    }
                }
            }
        }

        if cohort_alts.is_empty() {
            continue;
        }

        // 3. Minimally right-trim shared trailing bases across `cohort_ref` and `cohort_alts`
        trim_common_allele_suffix(&mut cohort_ref, &mut cohort_alts);

        // 4. Record any pruned uncalled candidate ALT alleles for `INFO/UNCALLED`
        let mut uncalled_alts: SmallVec<[AlleleBytes; 1]> = SmallVec::new();
        if !used_uncalled_fallback {
            for &(_, eff_ploidy, r) in records {
                for (alt_idx, alt) in r.alt_alleles.iter().enumerate() {
                    if is_local_allele_called(r, alt_idx + 1, eff_ploidy) {
                        continue;
                    }
                    if alt.as_slice() == r.ref_allele.as_slice() {
                        continue;
                    }
                    if cohort_alts
                        .iter()
                        .any(|c_alt| allele_matches_padded(&r.ref_allele, alt, &cohort_ref, c_alt))
                    {
                        continue;
                    }

                    // Minimally right-trim `(r.ref_allele, alt)` before formatting for `INFO/UNCALLED`
                    let formatted_uncalled = format_uncalled_alt(&r.ref_allele, alt, &cohort_ref);

                    if !uncalled_alts.contains(&formatted_uncalled) {
                        uncalled_alts.push(formatted_uncalled);
                    }
                }
            }
        }

        let site_end = pos + (cohort_ref.len() as u32).saturating_sub(1);
        if let Some(ivs) = target_intervals {
            if !ivs.iter().any(|iv| iv.overlaps(pos, site_end)) {
                continue;
            }
        }

        unified_sites.push(UnifiedSite {
            pos,
            ref_allele: cohort_ref,
            alt_alleles: cohort_alts,
            uncalled_alts,
            qual: max_qual,
        });
    }

    // 5. Inject spanning deletion allele `*` into any downstream `UnifiedSite` overlapped by
    //    an upstream called deletion.
    if spanning_deletions && !multi_base_records.is_empty() && !unified_sites.is_empty() {
        for (s_idx, var) in multi_base_records {
            let var_end = var.end_pos();
            let first_idx = unified_sites.partition_point(|s| s.pos <= var.pos);
            for site in &mut unified_sites[first_idx..] {
                if site.pos > var_end {
                    break;
                }
                let eff_ploidy = if let Some(ctx) = contig_ploidy {
                    ctx.effective_ploidy_for_sample(
                        s_idx,
                        site.pos,
                        site.end_pos(),
                        var.is_haploid(),
                    )
                } else if var.is_haploid() {
                    EffectivePloidy::Haploid
                } else {
                    EffectivePloidy::Diploid
                };
                if has_called_spanning_deletion(var, site.pos, eff_ploidy) {
                    if !site.alt_alleles.iter().any(|a| a.as_slice() == b"*") {
                        site.alt_alleles.push(AlleleBytes::from_slice(b"*"));
                    }
                    site.uncalled_alts.retain(|a| a.as_slice() != b"*");
                }
            }
        }
    }

    unified_sites
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schema::GenotypeAllele;
    use smallvec::smallvec;

    fn make_var(
        pos: u32,
        qual: f32,
        filter: FilterStatus,
        ref_b: &[u8],
        alts: &[&[u8]],
        gt: [GenotypeAllele; 2],
    ) -> VariantRecord {
        VariantRecord {
            pos,
            qual,
            filter,
            ref_allele: AlleleBytes::from_slice(ref_b),
            alt_alleles: alts.iter().map(|a| AlleleBytes::from_slice(a)).collect(),
            gt,
            phased: false,
            gq: 40,
            dp: 30,
            min_dp: None,
            ad: smallvec![15, 15],
            vaf: smallvec![0.5],
            pl: smallvec![400, 0, 400, 450, 450, 900],
            ps: None,
        }
    }

    #[test]
    fn test_refcall_only_site_is_not_emitted() {
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(make_var(
            1050,
            3.2,
            FilterStatus::RefCall,
            b"A",
            &[b"G"],
            [GenotypeAllele::REF, GenotypeAllele::REF],
        ));

        let sites = unify_window_sites(&[s0], 1, 100_000);
        assert!(sites.is_empty());
    }

    #[test]
    fn test_unify_snp_and_deletion_at_same_position() {
        // Sample 0 has SNP at 500: A -> G (QUAL 35)
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(make_var(
            500,
            35.0,
            FilterStatus::Pass,
            b"A",
            &[b"G"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
        ));

        // Sample 1 has Deletion at 500: ACGT -> A (QUAL 60)
        // plus a RefCall at 500 for A -> T (0/0) which should NOT pollute cohort_alts
        let mut s1 = PackedWindowBuffer::new();
        s1.variants.push(make_var(
            500,
            60.0,
            FilterStatus::Pass,
            b"ACGT",
            &[b"A"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
        ));

        let mut s2 = PackedWindowBuffer::new();
        s2.variants.push(make_var(
            500,
            2.1,
            FilterStatus::RefCall,
            b"A",
            &[b"T"],
            [GenotypeAllele::REF, GenotypeAllele::REF],
        ));

        let sites = unify_window_sites(&[s0, s1, s2], 1, 100_000);
        assert_eq!(sites.len(), 1);
        let site = &sites[0];
        assert_eq!(site.pos, 500);
        assert_eq!(site.ref_allele.as_slice(), b"ACGT");
        assert_eq!(site.qual, 60.0);
        assert_eq!(site.alt_alleles.len(), 2);
        // Sample 0's A->G padded to ACGT->GCGT, and Sample 1's deletion ACGT->A
        assert_eq!(site.alt_alleles[0].as_slice(), b"GCGT");
        assert_eq!(site.alt_alleles[1].as_slice(), b"A");
    }

    #[test]
    fn test_prune_uncalled_alt_alleles_and_trim_common_suffix() {
        // 1. Pos 600: Sample 0 has multi-allelic candidates REF=A, ALT=[G, T] with GT=0/1.
        //    Candidate T (allele 2) is uncalled and must be pruned.
        // 2. Pos 700: Sample 0 has REF=ACGT, ALT=[GCGT, A] with GT=0/1 (calls SNP GCGT,
        //    while 3bp deletion A is uncalled).
        //    After pruning A, REF=ACGT and ALT=GCGT must be right-trimmed to REF=A, ALT=G!
        // 3. Pos 800: Sample 0 has REF=ACGT, ALT=[GCGT, A] with GT=0/1 (calls SNP GCGT; 3bp deletion A uncalled),
        //    and Sample 1 has REF=AC, ALT=[A] with GT=0/1 (calls 1bp deletion A).
        //    After pruning the uncalled 3bp deletion, unified REF=ACGT, ALTs=[GCGT, AGT] share
        //    trailing suffix "GT" and must be right-trimmed to REF=AC, ALTs=[GC, A]!
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(make_var(
            600,
            42.0,
            FilterStatus::Pass,
            b"A",
            &[b"G", b"T"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
        ));
        s0.variants.push(make_var(
            700,
            55.0,
            FilterStatus::Pass,
            b"ACGT",
            &[b"GCGT", b"A"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
        ));
        s0.variants.push(make_var(
            800,
            50.0,
            FilterStatus::Pass,
            b"ACGT",
            &[b"GCGT", b"A"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
        ));

        let mut s1 = PackedWindowBuffer::new();
        s1.variants.push(make_var(
            800,
            65.0,
            FilterStatus::Pass,
            b"AC",
            &[b"A"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
        ));

        let sites = unify_window_sites(&[s0, s1], 1, 100_000);
        assert_eq!(sites.len(), 3);

        // Pos 600: T pruned -> REF=A, ALT=[G], UNCALLED=[T]
        assert_eq!(sites[0].pos, 600);
        assert_eq!(sites[0].ref_allele.as_slice(), b"A");
        assert_eq!(sites[0].alt_alleles.len(), 1);
        assert_eq!(sites[0].alt_alleles[0].as_slice(), b"G");
        assert_eq!(sites[0].uncalled_alts.len(), 1);
        assert_eq!(sites[0].uncalled_alts[0].as_slice(), b"T");

        // Pos 700: uncalled 3bp deletion A pruned, then ACGT->GCGT right-trimmed to A->G, UNCALLED=[ACGT>A]
        assert_eq!(sites[1].pos, 700);
        assert_eq!(sites[1].ref_allele.as_slice(), b"A");
        assert_eq!(sites[1].alt_alleles.len(), 1);
        assert_eq!(sites[1].alt_alleles[0].as_slice(), b"G");
        assert_eq!(sites[1].uncalled_alts.len(), 1);
        assert_eq!(sites[1].uncalled_alts[0].as_slice(), b"ACGT>A");

        // Pos 800: uncalled 3bp deletion pruned, leaving SNP + 1bp deletion right-trimmed to AC -> [GC, A], UNCALLED=[ACGT>A]
        assert_eq!(sites[2].pos, 800);
        assert_eq!(sites[2].ref_allele.as_slice(), b"AC");
        assert_eq!(sites[2].alt_alleles.len(), 2);
        assert_eq!(sites[2].alt_alleles[0].as_slice(), b"GC");
        assert_eq!(sites[2].alt_alleles[1].as_slice(), b"A");
        assert_eq!(sites[2].uncalled_alts.len(), 1);
        assert_eq!(sites[2].uncalled_alts[0].as_slice(), b"ACGT>A");
    }

    #[test]
    fn test_uncalled_candidates_from_nocall_and_refcall_samples() {
        // Sample 0 has PASS T->TA (1/1) at pos 1422; Sample 1 has NoCall T->TC (./.)
        // Sample 0 has PASS C->CT (0/1) at pos 40378; Sample 1 has RefCall CT->C (0/0)
        // Expected:
        // - pos 1422: REF=T, ALT=[TA], UNCALLED=[TC]
        // - pos 40378: REF=C (NOT expanded by uncalled RefCall deletion!), ALT=[CT], UNCALLED=[CT>C]
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(make_var(
            1422,
            28.0,
            FilterStatus::Pass,
            b"T",
            &[b"TA"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
        ));
        s0.variants.push(make_var(
            40378,
            12.7,
            FilterStatus::Pass,
            b"C",
            &[b"CT"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
        ));

        let mut s1 = PackedWindowBuffer::new();
        s1.variants.push(make_var(
            1422,
            0.3,
            FilterStatus::NoCall,
            b"T",
            &[b"TC"],
            [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
        ));
        s1.variants.push(make_var(
            40378,
            0.0,
            FilterStatus::RefCall,
            b"CT",
            &[b"C"],
            [GenotypeAllele::REF, GenotypeAllele::REF],
        ));

        let sites = unify_window_sites(&[s0, s1], 1, 100_000);
        assert_eq!(sites.len(), 2);

        assert_eq!(sites[0].pos, 1422);
        assert_eq!(sites[0].ref_allele.as_slice(), b"T");
        assert_eq!(sites[0].alt_alleles.len(), 1);
        assert_eq!(sites[0].alt_alleles[0].as_slice(), b"TA");
        assert_eq!(sites[0].uncalled_alts.len(), 1);
        assert_eq!(sites[0].uncalled_alts[0].as_slice(), b"TC");

        assert_eq!(sites[1].pos, 40378);
        assert_eq!(sites[1].ref_allele.as_slice(), b"C");
        assert_eq!(sites[1].alt_alleles.len(), 1);
        assert_eq!(sites[1].alt_alleles[0].as_slice(), b"CT");
        assert_eq!(sites[1].uncalled_alts.len(), 1);
        assert_eq!(sites[1].uncalled_alts[0].as_slice(), b"CT>C");
    }
}
