use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

use anyhow::{Result, bail};
use rayon::prelude::*;

use crate::export::IndexedFasta;
use crate::index::{ContigInfo, TargetRegions};
use crate::pl::{
    aggregate_ref_blocks, diploid_pl_count, diploid_pl_index, haploid_pl_count, normalize_allele,
    variant_to_ref_block,
};
use crate::ploidy::{ContigPloidyContext, EffectivePloidy};
use crate::schema::{
    AlleleBytes, CompactSlice, CompactVec, FilterStatus, GenotypeAllele, PackedWindowBuffer,
    RefBlock, StackVec, VariantRecord, VariantStorage,
};
use crate::unifier::is_local_allele_called;

/// Minimum fallback FASTA read chunk size (in bp) when `--window-size` is tiny in synthetic tests.
const MIN_FASTA_FALLBACK_CHUNK_BP: u32 = 4_096;

/// Opens an indexed FASTA file and validates every active contig (scoped to `target_regions`
/// when provided) exists with matching length.
pub fn open_and_validate_fasta(
    fasta_path: &Path,
    active_contigs: &[ContigInfo],
    target_regions: Option<&TargetRegions>,
) -> Result<IndexedFasta> {
    let fasta = IndexedFasta::open(fasta_path)?;
    for contig in active_contigs {
        if target_regions.is_some_and(|tr| !tr.contains_contig(&contig.name)) {
            continue;
        }
        let Some(fa_len) = fasta.contig_length(&contig.name) else {
            bail!(
                "contig '{}' is missing from FASTA {}",
                contig.name,
                fasta_path.display()
            );
        };
        if u32::try_from(fa_len).is_err() {
            bail!(
                "contig '{}' length {} bp in FASTA {} exceeds u32::MAX",
                contig.name,
                fa_len,
                fasta_path.display()
            );
        }
        if let Some(expected_len) = contig.length
            && fa_len != u64::from(expected_len)
        {
            bail!(
                "contig '{}' length mismatch: input has {} bp, FASTA {} has {} bp",
                contig.name,
                expected_len,
                fasta_path.display(),
                fa_len
            );
        }
    }
    Ok(fasta)
}

/// Immutable, `Sync`-safe view over an uppercased 1-based genomic slice of a reference contig.
pub struct ContigFastaView<'a> {
    pub contig_name: &'a str,
    pub seq: &'a [u8],
    pub seq_start_1based: u32,
    pub contig_len: u32,
    pub fasta_fallback: Option<&'a IndexedFasta>,
    pub fallback_chunk_bp: u32,
    #[cfg(test)]
    pub(crate) fallback_fetches: std::sync::atomic::AtomicUsize,
    #[cfg(test)]
    pub(crate) fallback_fetched_bp: std::sync::atomic::AtomicU64,
}

impl<'a> ContigFastaView<'a> {
    /// Creates a view backed solely by `seq` starting at 1-based position `seq_start_1based`.
    pub fn from_slice(contig_name: &'a str, seq: &'a [u8], seq_start_1based: u32) -> Self {
        let contig_len = seq_start_1based
            .saturating_sub(1)
            .saturating_add(seq.len() as u32);
        Self {
            contig_name,
            seq,
            seq_start_1based,
            contig_len,
            fasta_fallback: None,
            fallback_chunk_bp: MIN_FASTA_FALLBACK_CHUNK_BP,
            #[cfg(test)]
            fallback_fetches: std::sync::atomic::AtomicUsize::new(0),
            #[cfg(test)]
            fallback_fetched_bp: std::sync::atomic::AtomicU64::new(0),
        }
    }

    #[inline]
    fn base_at(
        &self,
        pos_1based: u32,
        min_pos_floor: u32,
        forward_span: u32,
        fallback_buf: &mut Option<(u32, Vec<u8>)>,
    ) -> Result<u8> {
        if pos_1based >= self.seq_start_1based {
            let off = (pos_1based - self.seq_start_1based) as usize;
            if off < self.seq.len() {
                return Ok(self.seq[off].to_ascii_uppercase());
            }
        }
        if let Some((fb_start, fb_seq)) = fallback_buf.as_ref()
            && pos_1based >= *fb_start
        {
            let off = (pos_1based - *fb_start) as usize;
            if off < fb_seq.len() {
                return Ok(fb_seq[off].to_ascii_uppercase());
            }
        }
        let Some(fa) = self.fasta_fallback else {
            bail!(
                "FASTA view missing base at {}:{} (view covers {}..={})",
                self.contig_name,
                pos_1based,
                self.seq_start_1based,
                self.seq_start_1based
                    .saturating_sub(1)
                    .saturating_add(self.seq.len() as u32),
            );
        };
        let fallback_chunk_bp = self.fallback_chunk_bp.max(MIN_FASTA_FALLBACK_CHUNK_BP);
        let fetch_start = if pos_1based < self.seq_start_1based {
            pos_1based
                .saturating_sub(fallback_chunk_bp)
                .max(min_pos_floor.max(1))
        } else {
            pos_1based
        };
        let fetch_end = if pos_1based < self.seq_start_1based {
            pos_1based
                .saturating_add(forward_span)
                .min(self.seq_start_1based.saturating_sub(1))
                .max(pos_1based)
        } else {
            pos_1based
                .saturating_add(fallback_chunk_bp.max(forward_span))
                .min(self.contig_len)
                .max(pos_1based)
        };
        let fetched = fa.fetch_region_upper(self.contig_name, fetch_start, fetch_end)?;
        #[cfg(test)]
        {
            self.fallback_fetches.fetch_add(1, Ordering::Relaxed);
            self.fallback_fetched_bp
                .fetch_add(fetched.len() as u64, Ordering::Relaxed);
        }
        let off = (pos_1based - fetch_start) as usize;
        let base = fetched[off];
        *fallback_buf = Some((fetch_start, fetched));
        Ok(base)
    }
}

#[inline]
fn is_concrete_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

#[inline]
fn is_symbolic_or_breakend(allele: &[u8]) -> bool {
    allele.is_empty()
        || allele == b"*"
        || allele.starts_with(b"<")
        || allele.contains(&b'[')
        || allele.contains(&b']')
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn allele_byte_at(
    view: &ContigFastaView<'_>,
    cur_pos: u32,
    prepended: usize,
    allele: &[u8],
    offset: usize,
    min_pos_floor: u32,
    forward_span: u32,
    fallback_buf: &mut Option<(u32, Vec<u8>)>,
) -> Result<u8> {
    if offset < prepended {
        view.base_at(
            cur_pos + offset as u32,
            min_pos_floor,
            forward_span,
            fallback_buf,
        )
    } else {
        Ok(allele[offset - prepended].to_ascii_uppercase())
    }
}

/// Result of normalizing a single [`VariantRecord`] in memory.
pub enum NormOutcome {
    Unchanged,
    Single(VariantRecord),
    Split(Box<[VariantRecord; 2]>),
}

/// Normalized `(new_pos, new_ref, new_alts)` allele tuple returned by left-alignment.
pub type NormalizedAlleles = (u32, AlleleBytes, CompactSlice<AlleleBytes, 1>);

/// Left-aligns and parsimony-trims `(pos, ref_allele, alt_alleles)` using the Tan et al. (2015)
/// algorithm (`bcftools norm -f`), with `min_pos_floor = 1`.
///
/// Returns `Ok(None)` when the record is unchanged or safely skipped (pure SNV, symbolic/breakend
/// allele, or ambiguous `N`/IUPAC mismatch). Returns `Err` on a concrete `A/C/G/T` mismatch against
/// the reference FASTA.
pub fn left_align_and_trim_alleles<A: AsRef<[u8]>>(
    fasta_view: &ContigFastaView<'_>,
    pos: u32,
    ref_allele: &[u8],
    alt_alleles: &[A],
) -> Result<Option<NormalizedAlleles>> {
    left_align_and_trim_alleles_with_floor(fasta_view, pos, ref_allele, alt_alleles, 1)
}

/// Left-aligns and parsimony-trims `(pos, ref_allele, alt_alleles)` without shifting left past
/// `min_pos_floor` (1-based inclusive).
pub fn left_align_and_trim_alleles_with_floor<A: AsRef<[u8]>>(
    fasta_view: &ContigFastaView<'_>,
    pos: u32,
    ref_allele: &[u8],
    alt_alleles: &[A],
    min_pos_floor: u32,
) -> Result<Option<NormalizedAlleles>> {
    left_align_and_trim_alleles_inner(fasta_view, pos, ref_allele, alt_alleles, min_pos_floor, None)
}

fn left_align_and_trim_alleles_inner<A: AsRef<[u8]>>(
    fasta_view: &ContigFastaView<'_>,
    pos: u32,
    ref_allele: &[u8],
    alt_alleles: &[A],
    min_pos_floor: u32,
    mut floor_clamped: Option<&mut bool>,
) -> Result<Option<NormalizedAlleles>> {
    if pos == 0 || ref_allele.is_empty() || alt_alleles.is_empty() {
        return Ok(None);
    }
    if ref_allele.len() == 1 && alt_alleles.iter().all(|a| a.as_ref().len() == 1) {
        return Ok(None);
    }
    if alt_alleles.iter().any(|a| is_symbolic_or_breakend(a.as_ref())) {
        return Ok(None);
    }
    let Some(ref_end) = pos.checked_add((ref_allele.len() - 1) as u32) else {
        return Ok(None);
    };
    if ref_end > fasta_view.contig_len {
        return Ok(None);
    }

    let floor = min_pos_floor.max(1);
    let max_allele_len = alt_alleles
        .iter()
        .fold(ref_allele.len(), |m, a| m.max(a.as_ref().len())) as u32;
    let mut fallback_buf: Option<(u32, Vec<u8>)> = None;

    // Validate REF bases against FASTA.
    let mut has_mismatch = false;
    let mut concrete_mismatch = false;
    for (i, &raw_r) in ref_allele.iter().enumerate() {
        let r = raw_r.to_ascii_uppercase();
        let f = fasta_view.base_at(pos + i as u32, floor, max_allele_len, &mut fallback_buf)?;
        if r != f {
            has_mismatch = true;
            if is_concrete_acgt(r) && is_concrete_acgt(f) {
                concrete_mismatch = true;
            }
        }
    }
    if concrete_mismatch {
        let rec_ref = String::from_utf8_lossy(ref_allele).to_ascii_uppercase();
        let mut fa_ref = String::with_capacity(ref_allele.len());
        for i in 0..ref_allele.len() {
            fa_ref.push(fasta_view.base_at(
                pos + i as u32,
                floor,
                max_allele_len,
                &mut fallback_buf,
            )? as char);
        }
        bail!(
            "REF allele mismatch against FASTA at {}:{}: record has '{}', FASTA has '{}'",
            fasta_view.contig_name,
            pos,
            rec_ref,
            fa_ref
        );
    }
    if has_mismatch {
        return Ok(None);
    }
    if alt_alleles
        .iter()
        .all(|a| a.as_ref().eq_ignore_ascii_case(ref_allele))
    {
        return Ok(None);
    }

    let mut cur_pos = pos;
    let mut prepended = 0usize;
    let mut right_trimmed = 0usize;
    let mut min_len = ref_allele.len();
    for alt in alt_alleles {
        min_len = min_len.min(alt.as_ref().len());
    }

    // Loop 1: right-trim shared trailing bases, extending left on the reference when min_len == 1.
    loop {
        let ref_len = prepended + ref_allele.len() - right_trimmed;
        let last_ref = allele_byte_at(
            fasta_view,
            cur_pos,
            prepended,
            ref_allele,
            ref_len - 1,
            floor,
            max_allele_len,
            &mut fallback_buf,
        )?;
        let mut all_match = true;
        for alt in alt_alleles {
            let alt_b = alt.as_ref();
            let alt_len = prepended + alt_b.len() - right_trimmed;
            let last_alt = allele_byte_at(
                fasta_view,
                cur_pos,
                prepended,
                alt_b,
                alt_len - 1,
                floor,
                max_allele_len,
                &mut fallback_buf,
            )?;
            if last_alt != last_ref {
                all_match = false;
                break;
            }
        }
        if !all_match {
            break;
        }
        if min_len == 1 {
            if cur_pos <= floor {
                if floor > 1
                    && let Some(flag) = floor_clamped.as_deref_mut()
                {
                    *flag = true;
                }
                break;
            }
            right_trimmed += 1;
            cur_pos -= 1;
            prepended += 1;
        } else {
            right_trimmed += 1;
            min_len -= 1;
        }
    }

    // Loop 2: left-trim shared leading bases while all alleles retain length >= 2.
    let mut left_trim = 0usize;
    while min_len - left_trim >= 2 {
        let first_ref = allele_byte_at(
            fasta_view,
            cur_pos,
            prepended,
            ref_allele,
            left_trim,
            floor,
            max_allele_len,
            &mut fallback_buf,
        )?;
        let mut all_match = true;
        for alt in alt_alleles {
            let first_alt = allele_byte_at(
                fasta_view,
                cur_pos,
                prepended,
                alt.as_ref(),
                left_trim,
                floor,
                max_allele_len,
                &mut fallback_buf,
            )?;
            if first_alt != first_ref {
                all_match = false;
                break;
            }
        }
        if !all_match {
            break;
        }
        left_trim += 1;
    }

    let final_pos = cur_pos + left_trim as u32;
    if final_pos == pos && left_trim == prepended && right_trimmed == 0 {
        return Ok(None);
    }

    let materialize = |allele: &[u8], fb: &mut Option<(u32, Vec<u8>)>| -> Result<AlleleBytes> {
        let total_len = prepended + allele.len() - right_trimmed;
        let out_len = total_len - left_trim;
        AlleleBytes::try_from_fn(out_len, |idx| {
            allele_byte_at(
                fasta_view,
                cur_pos,
                prepended,
                allele,
                left_trim + idx,
                floor,
                max_allele_len,
                fb,
            )
        })
    };

    let new_ref = materialize(ref_allele, &mut fallback_buf)?;
    let new_alts = CompactSlice::<AlleleBytes, 1>::try_from_fn(alt_alleles.len(), |i| {
        materialize(alt_alleles[i].as_ref(), &mut fallback_buf)
    })?;
    Ok(Some((final_pos, new_ref, new_alts)))
}

#[inline]
fn subtract_min_pl(pl: &mut [u16]) {
    let min_pl = pl.iter().copied().min().unwrap_or(0);
    if min_pl > 0 {
        for p in pl {
            *p -= min_pl;
        }
    }
}

#[inline]
fn with_replaced_alleles(
    raw_var: &VariantRecord,
    new_pos: u32,
    new_ref: &AlleleBytes,
    new_alts: &CompactSlice<AlleleBytes, 1>,
) -> VariantRecord {
    VariantRecord::from_storage(
        new_pos,
        raw_var.qual,
        raw_var.filter,
        VariantStorage::from_slices(
            new_ref.as_slice(),
            new_alts.as_slice(),
            raw_var.ad(),
            raw_var.vaf(),
            raw_var.pl(),
        ),
        raw_var.gt,
        raw_var.phased(),
        raw_var.gq,
        raw_var.dp,
        raw_var.min_dp(),
        raw_var.ps(),
    )
}

#[inline]
fn apply_aligned(raw_var: &VariantRecord, aligned: Option<NormalizedAlleles>) -> NormOutcome {
    match aligned {
        None => NormOutcome::Unchanged,
        Some((new_pos, new_ref, new_alts)) => {
            NormOutcome::Single(with_replaced_alleles(raw_var, new_pos, &new_ref, &new_alts))
        }
    }
}

/// Subsets a `VariantRecord`'s concrete `alt_alleles` using `keep_mask`, remapping `gt`, `ad`,
/// `vaf`, and exact `Number=G` `pl` submatrix over `[REF, kept_ALTs..., <*>]`.
fn subset_variant_record_alts(raw_var: &VariantRecord, keep_mask: &[bool]) -> VariantRecord {
    let m = raw_var.alt_count();
    debug_assert_eq!(keep_mask.len(), m);

    let mut new_alts_b: CompactVec<AlleleBytes, 1> = CompactVec::new();
    let mut old_to_new: StackVec<u16, 8> = StackVec::with_capacity(m + 2);
    old_to_new.push(0); // REF -> 0
    let mut kept_old_indices: StackVec<usize, 8> = StackVec::with_capacity(m + 2);
    kept_old_indices.push(0);

    let mut next_new = 1u16;
    let mut dropped_ref_alt = false;
    for (j, &keep) in keep_mask.iter().enumerate() {
        if keep {
            new_alts_b.push(AlleleBytes::from_bytes(raw_var.alt_bytes(j)));
            old_to_new.push(next_new);
            kept_old_indices.push(j + 1);
            next_new += 1;
        } else if raw_var.alt_bytes(j).eq_ignore_ascii_case(raw_var.ref_bytes()) {
            old_to_new.push(0);
            dropped_ref_alt = true;
        } else {
            old_to_new.push(u16::MAX);
        }
    }
    old_to_new.push(next_new);
    kept_old_indices.push(m + 1);

    let mut new_gt = raw_var.gt;
    for slot in &mut new_gt {
        if let Some(idx) = slot.index() {
            *slot = if idx < old_to_new.len() && old_to_new[idx] != u16::MAX {
                GenotypeAllele::allele(old_to_new[idx])
            } else {
                GenotypeAllele::MISSING
            };
        }
    }

    let raw_ad = raw_var.ad();
    let mut ad_buf: StackVec<u16, 10> = StackVec::new();
    if raw_ad.len() > m {
        let mut ref_ad = u32::from(raw_ad[0]);
        for (j, &keep) in keep_mask.iter().enumerate() {
            if !keep && old_to_new[j + 1] == 0 {
                ref_ad = ref_ad.saturating_add(u32::from(raw_ad[j + 1]));
            }
        }
        ad_buf.push(ref_ad.min(u32::from(u16::MAX)) as u16);
        for (j, &keep) in keep_mask.iter().enumerate() {
            if keep {
                ad_buf.push(raw_ad[j + 1]);
            }
        }
        if raw_ad.len() >= m + 2 {
            ad_buf.push(raw_ad[m + 1]);
        }
    }

    let raw_vaf = raw_var.vaf();
    let mut vaf_buf: StackVec<f32, 5> = StackVec::new();
    if raw_vaf.len() >= m {
        for (j, &keep) in keep_mask.iter().enumerate() {
            if keep {
                vaf_buf.push(raw_vaf[j]);
            }
        }
        if raw_vaf.len() > m {
            vaf_buf.push(raw_vaf[m]);
        }
    }

    let raw_pl = raw_var.pl();
    let mut pl_buf: StackVec<u16, 28> = StackVec::new();
    let old_total = raw_var.total_gvcf_alleles();
    if dropped_ref_alt {
        let new_total = (next_new + 1) as usize;
        if raw_var.is_haploid() {
            if raw_pl.len() >= haploid_pl_count(old_total) {
                pl_buf.resize(new_total, u16::MAX);
                for oa in 0..old_total {
                    let na = old_to_new[oa];
                    if na != u16::MAX {
                        let dst = na as usize;
                        pl_buf[dst] = pl_buf[dst].min(raw_pl[oa]);
                    }
                }
                subtract_min_pl(pl_buf.as_mut_slice());
            }
        } else if raw_pl.len() >= diploid_pl_count(old_total) {
            pl_buf.resize(diploid_pl_count(new_total), u16::MAX);
            for ob in 0..old_total {
                let nb = old_to_new[ob];
                if nb == u16::MAX {
                    continue;
                }
                for oa in 0..=ob {
                    let na = old_to_new[oa];
                    if na != u16::MAX {
                        let dst = diploid_pl_index(na as usize, nb as usize);
                        pl_buf[dst] = pl_buf[dst].min(raw_pl[diploid_pl_index(oa, ob)]);
                    }
                }
            }
            subtract_min_pl(pl_buf.as_mut_slice());
        }
    } else if raw_var.is_haploid() {
        if raw_pl.len() >= haploid_pl_count(old_total) {
            for &oi in kept_old_indices.as_slice() {
                pl_buf.push(raw_pl[oi]);
            }
            subtract_min_pl(pl_buf.as_mut_slice());
        }
    } else if raw_pl.len() >= diploid_pl_count(old_total) {
        let kept = kept_old_indices.as_slice();
        pl_buf.reserve(diploid_pl_count(kept.len()));
        for (nb, &ob) in kept.iter().enumerate() {
            for &oa in &kept[..=nb] {
                pl_buf.push(raw_pl[diploid_pl_index(oa, ob)]);
            }
        }
        subtract_min_pl(pl_buf.as_mut_slice());
    }

    VariantRecord::from_parts(
        raw_var.pos,
        raw_var.qual,
        raw_var.filter,
        AlleleBytes::from_bytes(raw_var.ref_bytes()),
        new_alts_b.into_compact(),
        CompactSlice::from_slice(&ad_buf),
        CompactSlice::from_slice(&vaf_buf),
        CompactSlice::from_slice(&pl_buf),
        new_gt,
        raw_var.phased(),
        raw_var.gq,
        raw_var.dp,
        raw_var.min_dp(),
        raw_var.ps(),
    )
}

fn sibling_supports_split_ref(
    target_pos: u32,
    target_ref: &[u8],
    target_alt: &[u8],
    sib_pos: u32,
    sib_ref: &[u8],
    sib_alt: &[u8],
) -> bool {
    if is_symbolic_or_breakend(sib_alt) {
        return false;
    }
    if sib_ref.eq_ignore_ascii_case(sib_alt) {
        return true;
    }
    if sib_pos == target_pos {
        return false;
    }
    let (t_lcp, t_end_off, _) = edit_span(target_ref, target_alt);
    let (s_lcp, s_end_off, _) = edit_span(sib_ref, sib_alt);
    let t_start = target_pos + t_lcp as u32;
    let t_end = target_pos + t_end_off as u32;
    let s_start = sib_pos + s_lcp as u32;
    let s_end = sib_pos + s_end_off as u32;
    if s_start <= target_pos && target_pos < s_end {
        return false;
    }
    if t_start == t_end && s_start == s_end {
        return t_start != s_start;
    }
    let target_is_indel = target_ref.len() != target_alt.len();
    let sib_is_indel = sib_ref.len() != sib_alt.len();
    if target_is_indel && !sib_is_indel {
        true
    } else {
        s_end <= t_start || t_end <= s_start
    }
}

/// Builds a biallelic `[REF, ALT_k, <*>]` diploid `VariantRecord` from a compound-het multiallelic
/// record by folding non-`k` concrete `ALT` read depths that support `REF` at the split target
/// into `AD[0]` and min-marginalizing `PL` over all non-`k` concrete alleles into `REF`.
fn build_split_biallelic_record(
    raw_var: &VariantRecord,
    indiv_results: &[Option<NormalizedAlleles>],
    alt_idx: usize,
    new_pos: u32,
    new_ref: AlleleBytes,
    new_alt: AlleleBytes,
    gt: [GenotypeAllele; 2],
) -> VariantRecord {
    let m = raw_var.alt_count();
    let old_star = m + 1;
    let target_local = alt_idx + 1;
    let old_total = raw_var.total_gvcf_alleles();

    let raw_ad = raw_var.ad();
    let mut ad: StackVec<u16, 3> = StackVec::new();
    if raw_ad.len() > m {
        let folded_ref_ad = (0..m)
            .filter(|&j| {
                if j == alt_idx {
                    return false;
                }
                let (sib_pos, sib_ref, sib_alt) = match &indiv_results[j] {
                    Some((pj, rj, aj)) => (*pj, rj.as_slice(), aj[0].as_slice()),
                    None => (raw_var.pos, raw_var.ref_bytes(), raw_var.alt_bytes(j)),
                };
                sibling_supports_split_ref(
                    new_pos,
                    new_ref.as_slice(),
                    new_alt.as_slice(),
                    sib_pos,
                    sib_ref,
                    sib_alt,
                )
            })
            .fold(u32::from(raw_ad[0]), |acc, j| {
                acc.saturating_add(u32::from(raw_ad[j + 1]))
            })
            .min(u32::from(u16::MAX)) as u16;
        ad.push(folded_ref_ad);
        ad.push(raw_ad[target_local]);
        if raw_ad.len() >= m + 2 {
            ad.push(raw_ad[old_star]);
        }
    }

    let raw_vaf = raw_var.vaf();
    let mut vaf: StackVec<f32, 2> = StackVec::new();
    if raw_vaf.len() >= m {
        vaf.push(raw_vaf[alt_idx]);
        if raw_vaf.len() > m {
            vaf.push(raw_vaf[m]);
        }
    }

    let raw_pl = raw_var.pl();
    let mut pl: StackVec<u16, 6> = StackVec::new();
    if raw_pl.len() >= diploid_pl_count(old_total) {
        let mut marg = [u16::MAX; 6];
        let map_allele = |a: usize| {
            if a == target_local {
                1
            } else if a == old_star {
                2
            } else {
                0
            }
        };
        for ob in 0..old_total {
            let mb = map_allele(ob);
            for oa in 0..=ob {
                let dst = diploid_pl_index(map_allele(oa), mb);
                marg[dst] = marg[dst].min(raw_pl[diploid_pl_index(oa, ob)]);
            }
        }
        let min_pl = marg.into_iter().min().unwrap_or(0);
        for p in marg {
            pl.push(p.saturating_sub(min_pl));
        }
    }

    VariantRecord::from_storage(
        new_pos,
        raw_var.qual,
        raw_var.filter,
        VariantStorage::from_slices(
            new_ref.as_slice(),
            std::slice::from_ref(&new_alt),
            &ad,
            &vaf,
            &pl,
        ),
        gt,
        raw_var.phased(),
        raw_var.gq,
        raw_var.dp,
        raw_var.min_dp(),
        raw_var.ps(),
    )
}

/// Normalizes a single [`VariantRecord`], unblocking multiallelic indels trapped by uncalled
/// candidate `ALT`s and splitting compound-het records only when called `ALT`s normalize to
/// distinct genomic positions.
pub fn normalize_variant_record(
    raw_var: &VariantRecord,
    eff_ploidy: EffectivePloidy,
    fasta_view: &ContigFastaView<'_>,
    min_pos_floor: u32,
) -> Result<NormOutcome> {
    normalize_variant_record_inner(raw_var, eff_ploidy, fasta_view, min_pos_floor, None)
}

fn normalize_variant_record_inner(
    raw_var: &VariantRecord,
    eff_ploidy: EffectivePloidy,
    fasta_view: &ContigFastaView<'_>,
    min_pos_floor: u32,
    mut floor_clamped: Option<&mut bool>,
) -> Result<NormOutcome> {
    let m = raw_var.alt_count();
    if m == 0 {
        return Ok(NormOutcome::Unchanged);
    }

    if m == 1 {
        let a0 = raw_var.alt_bytes(0);
        return Ok(apply_aligned(
            raw_var,
            left_align_and_trim_alleles_inner(
                fasta_view,
                raw_var.pos,
                raw_var.ref_bytes(),
                std::slice::from_ref(&a0),
                min_pos_floor,
                floor_clamped,
            )?,
        ));
    }

    let mut non_ref_mask: StackVec<bool, 4> = StackVec::with_capacity(m);
    let mut has_ref_alt = false;
    let mut has_non_ref_alt = false;
    for alt in raw_var.iter_alts() {
        let is_non_ref = !alt.eq_ignore_ascii_case(raw_var.ref_bytes());
        non_ref_mask.push(is_non_ref);
        if is_non_ref {
            has_non_ref_alt = true;
        } else {
            has_ref_alt = true;
        }
    }
    if !has_non_ref_alt {
        return Ok(NormOutcome::Unchanged);
    }
    if has_ref_alt {
        let cleaned = subset_variant_record_alts(raw_var, &non_ref_mask);
        return Ok(match normalize_variant_record_inner(
            &cleaned,
            eff_ploidy,
            fasta_view,
            min_pos_floor,
            floor_clamped,
        )? {
            NormOutcome::Unchanged => NormOutcome::Single(cleaned),
            other => other,
        });
    }

    let mut raw_alts: StackVec<&[u8], 4> = StackVec::with_capacity(m);
    for alt in raw_var.iter_alts() {
        raw_alts.push(alt);
    }
    let mut called_indices: StackVec<usize, 4> = StackVec::new();
    for j in 0..m {
        if is_local_allele_called(raw_var, j + 1, eff_ploidy) {
            called_indices.push(j);
        }
    }

    if called_indices.is_empty() {
        return Ok(apply_aligned(
            raw_var,
            left_align_and_trim_alleles_inner(
                fasta_view,
                raw_var.pos,
                raw_var.ref_bytes(),
                &raw_alts,
                min_pos_floor,
                floor_clamped,
            )?,
        ));
    }

    let mut indiv_results: Vec<Option<NormalizedAlleles>> = Vec::with_capacity(m);
    let mut indiv_clamped: StackVec<bool, 4> = StackVec::with_capacity(m);
    for j in 0..m {
        let mut jc = false;
        indiv_results.push(left_align_and_trim_alleles_inner(
            fasta_view,
            raw_var.pos,
            raw_var.ref_bytes(),
            std::slice::from_ref(&raw_alts[j]),
            min_pos_floor,
            Some(&mut jc),
        )?);
        indiv_clamped.push(jc);
    }
    let indiv_pos = |j: usize| indiv_results[j].as_ref().map_or(raw_var.pos, |(p, _, _)| *p);
    let target_pos = indiv_pos(called_indices[0]);

    if called_indices.iter().all(|&j| indiv_pos(j) == target_pos) {
        let mut holistic_clamped = false;
        let holistic = left_align_and_trim_alleles_inner(
            fasta_view,
            raw_var.pos,
            raw_var.ref_bytes(),
            &raw_alts,
            min_pos_floor,
            Some(&mut holistic_clamped),
        )?;
        let holistic_pos = holistic.as_ref().map_or(raw_var.pos, |(p, _, _)| *p);
        if holistic_pos != target_pos {
            let mut keep_mask: StackVec<bool, 4> = StackVec::with_capacity(m);
            let mut dropped_any = false;
            for j in 0..m {
                let keep = called_indices.contains(&j) || indiv_pos(j) == target_pos;
                if !keep {
                    dropped_any = true;
                }
                keep_mask.push(keep);
            }
            if dropped_any {
                let mut subset = subset_variant_record_alts(raw_var, &keep_mask);
                let mut sub_alts: StackVec<&[u8], 4> = StackVec::with_capacity(subset.alt_count());
                for alt in subset.iter_alts() {
                    sub_alts.push(alt);
                }
                let mut subset_clamped = false;
                if let Some((new_pos, new_ref, new_alts)) = left_align_and_trim_alleles_inner(
                    fasta_view,
                    subset.pos,
                    subset.ref_bytes(),
                    &sub_alts,
                    min_pos_floor,
                    Some(&mut subset_clamped),
                )? {
                    subset = with_replaced_alleles(&subset, new_pos, &new_ref, &new_alts);
                }
                if subset_clamped
                    && let Some(flag) = floor_clamped.as_deref_mut()
                {
                    *flag = true;
                }
                return Ok(NormOutcome::Single(subset));
            }
        }
        if holistic_clamped
            && let Some(flag) = floor_clamped.as_deref_mut()
        {
            *flag = true;
        }
        return Ok(apply_aligned(raw_var, holistic));
    }

    // Divergent compound-het (`GT=a1/a2` with distinct normalized positions): split into two
    // biallelic records preserving phasing and min-marginalized `Number=G` PLs.
    let (alt0_idx, alt1_idx, gt0, gt1) = if !raw_var.is_haploid()
        && let (Some(h0), Some(h1)) = (raw_var.gt[0].index(), raw_var.gt[1].index())
        && h0 >= 1
        && h1 >= 1
        && h0 != h1
    {
        let gt0 = if raw_var.phased() {
            [GenotypeAllele::allele(1), GenotypeAllele::REF]
        } else {
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        };
        (
            h0 - 1,
            h1 - 1,
            gt0,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
        )
    } else {
        (
            called_indices[0],
            called_indices[1],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
        )
    };
    if (indiv_clamped[alt0_idx] || indiv_clamped[alt1_idx])
        && let Some(flag) = floor_clamped
    {
        *flag = true;
    }

    let build_one = |idx: usize, gt: [GenotypeAllele; 2]| {
        let (np, nr, na) = match &indiv_results[idx] {
            Some((p, r, alts)) => (*p, r.clone(), alts[0].clone()),
            None => (
                raw_var.pos,
                AlleleBytes::from_bytes(raw_var.ref_bytes()),
                AlleleBytes::from_bytes(raw_alts[idx]),
            ),
        };
        build_split_biallelic_record(raw_var, &indiv_results, idx, np, nr, na, gt)
    };
    Ok(NormOutcome::Split(Box::new([
        build_one(alt0_idx, gt0),
        build_one(alt1_idx, gt1),
    ])))
}

#[inline]
fn record_has_called_alt(var: &VariantRecord, eff_ploidy: EffectivePloidy) -> bool {
    (0..var.alt_count()).any(|j| is_local_allele_called(var, j + 1, eff_ploidy))
}

#[inline]
fn record_is_missing(var: &VariantRecord) -> bool {
    var.gt[0].is_missing() || (!var.is_haploid() && var.gt[1].is_missing())
}

#[inline]
fn right_pad_allele(orig_ref_len: usize, allele: &[u8], common_ref: &[u8]) -> AlleleBytes {
    if is_symbolic_or_breakend(allele) || orig_ref_len >= common_ref.len() {
        return AlleleBytes::from_slice(allele);
    }
    normalize_allele(&common_ref[..orig_ref_len], allele, common_ref)
}

fn edit_span<'a>(ref_b: &[u8], alt_b: &'a [u8]) -> (usize, usize, &'a [u8]) {
    let min_len = ref_b.len().min(alt_b.len());
    let mut lcp = 0usize;
    while lcp < min_len && ref_b[lcp].eq_ignore_ascii_case(&alt_b[lcp]) {
        lcp += 1;
    }
    let rem_ref = &ref_b[lcp..];
    let rem_alt = &alt_b[lcp..];
    let rem_min = rem_ref.len().min(rem_alt.len());
    let mut lcs = 0usize;
    while lcs < rem_min
        && rem_ref[rem_ref.len() - 1 - lcs]
            .eq_ignore_ascii_case(&rem_alt[rem_alt.len() - 1 - lcs])
    {
        lcs += 1;
    }
    (lcp, ref_b.len() - lcs, &rem_alt[..rem_alt.len() - lcs])
}

/// Composes two cis-phased edits onto `common_ref` when their modified reference spans are disjoint.
fn compose_disjoint_cis_alleles(
    common_ref: &[u8],
    alt_a: &[u8],
    alt_b: &[u8],
) -> Option<AlleleBytes> {
    if is_symbolic_or_breakend(alt_a) || is_symbolic_or_breakend(alt_b) {
        return None;
    }
    let (sa, ea, rep_a) = edit_span(common_ref, alt_a);
    let (sb, eb, rep_b) = edit_span(common_ref, alt_b);
    if sa == ea && sb == eb && sa == sb {
        return None;
    }
    let ((s1, e1, r1), (s2, e2, r2)) = if ea <= sb {
        ((sa, ea, rep_a), (sb, eb, rep_b))
    } else if eb <= sa {
        ((sb, eb, rep_b), (sa, ea, rep_a))
    } else {
        return None;
    };
    let out = AlleleBytes::concat_slices(&[
        &common_ref[..s1],
        r1,
        &common_ref[e1..s2],
        r2,
        &common_ref[e2..],
    ]);
    if out.is_empty() || out.as_slice() == common_ref {
        None
    } else {
        Some(out)
    }
}

fn intern_padded_alt(
    merged_alts: &mut Vec<AlleleBytes>,
    padded: AlleleBytes,
    common_ref: &[u8],
) -> u16 {
    if padded.as_slice() == common_ref {
        0
    } else if let Some(pos) = merged_alts.iter().position(|x| x == &padded) {
        (pos + 1) as u16
    } else if merged_alts.len() < (u16::MAX as usize - 2) {
        merged_alts.push(padded);
        merged_alts.len() as u16
    } else {
        u16::MAX
    }
}

/// Merges two called `VariantRecord`s at the exact same `pos` into a single compound record.
fn merge_two_called_same_pos(
    a: &VariantRecord,
    b: &VariantRecord,
    eff_ploidy: EffectivePloidy,
) -> VariantRecord {
    let common_ref = if a.ref_len() >= b.ref_len() {
        AlleleBytes::from_bytes(a.ref_bytes())
    } else {
        AlleleBytes::from_bytes(b.ref_bytes())
    };

    let mut merged_alts: Vec<AlleleBytes> = Vec::new();
    let mut build_alt_map = |v: &VariantRecord| -> StackVec<u16, 8> {
        let mut map = StackVec::with_capacity(v.alt_count() + 1);
        map.push(0);
        for alt in v.iter_alts() {
            let padded = right_pad_allele(v.ref_len(), alt, &common_ref);
            map.push(intern_padded_alt(&mut merged_alts, padded, &common_ref));
        }
        map
    };

    let a_map = build_alt_map(a);
    let b_map = build_alt_map(b);

    let collect_called_mapped = |v: &VariantRecord, map: &[u16]| -> StackVec<u16, 4> {
        let mut out = StackVec::new();
        for j in 0..v.alt_count() {
            if is_local_allele_called(v, j + 1, eff_ploidy) {
                let mapped = map[j + 1];
                if mapped >= 1 && mapped != u16::MAX && !out.contains(&mapped) {
                    out.push(mapped);
                }
            }
        }
        out
    };
    let a_called = collect_called_mapped(a, &a_map);
    let b_called = collect_called_mapped(b, &b_map);

    let same_ps = a.phased() && b.phased() && a.ps().is_some() && a.ps() == b.ps();
    let both_rec_haploid = a.is_haploid() && b.is_haploid();
    let treat_as_haploid = both_rec_haploid || eff_ploidy == EffectivePloidy::Haploid;
    let emit_haploid_gt = both_rec_haploid
        || (eff_ploidy == EffectivePloidy::Haploid && (a.is_haploid() || b.is_haploid()));
    let is_diploid_hom = |v: &VariantRecord| {
        !v.is_haploid() && !v.gt[0].is_missing() && v.gt[0] == v.gt[1]
    };
    let a_is_hom = is_diploid_hom(a);
    let b_is_hom = is_diploid_hom(b);
    let mut cis_composed: StackVec<(u16, u16, u16), 2> = StackVec::new();
    let orig_merged_len = merged_alts.len();
    let resolve_hap = |merged_alts: &mut Vec<AlleleBytes>, ha: Option<u16>, hb: Option<u16>| {
        match (ha, hb) {
            (Some(x), Some(y)) if x != y => {
                let alt_x = merged_alts[x as usize - 1].clone();
                let alt_y = merged_alts[y as usize - 1].clone();
                let composed = compose_disjoint_cis_alleles(&common_ref, &alt_x, &alt_y)?;
                let c = intern_padded_alt(merged_alts, composed, &common_ref);
                if c == u16::MAX {
                    None
                } else {
                    Some((c, Some((c, x, y))))
                }
            }
            (Some(x), _) | (_, Some(x)) => Some((x, None)),
            (None, None) => Some((0, None)),
        }
    };
    let diploid_hap_resolution = if !treat_as_haploid
        && !a.is_haploid()
        && !b.is_haploid()
        && (same_ps || a_is_hom || b_is_hom)
    {
        let hap_at = |v: &VariantRecord, map: &[u16], slot: usize| {
            v.gt[slot]
                .index()
                .filter(|&i| i >= 1 && i < map.len() && map[i] >= 1 && map[i] != u16::MAX)
                .map(|i| map[i])
        };
        let r0 = resolve_hap(&mut merged_alts, hap_at(a, &a_map, 0), hap_at(b, &b_map, 0));
        let r1 = resolve_hap(&mut merged_alts, hap_at(a, &a_map, 1), hap_at(b, &b_map, 1));
        match (r0, r1) {
            (Some((h0, c0)), Some((h1, c1))) => {
                if let Some(c) = c0 {
                    cis_composed.push(c);
                }
                if let Some(c) = c1
                    && !cis_composed.iter().any(|&(prev_c, _, _)| prev_c == c.0)
                {
                    cis_composed.push(c);
                }
                if same_ps {
                    Some((
                        [GenotypeAllele::allele(h0), GenotypeAllele::allele(h1)],
                        true,
                        a.ps(),
                    ))
                } else {
                    Some((
                        [
                            GenotypeAllele::allele(h0.min(h1)),
                            GenotypeAllele::allele(h0.max(h1)),
                        ],
                        false,
                        None,
                    ))
                }
            }
            _ => {
                merged_alts.truncate(orig_merged_len);
                None
            }
        }
    } else {
        None
    };

    let (gt, phased, ps) = if treat_as_haploid {
        let ha = a_called.first().copied();
        let hb = b_called.first().copied();
        let h = match (ha, hb) {
            (Some(x), Some(y)) if x != y => match resolve_hap(&mut merged_alts, Some(x), Some(y)) {
                Some((c, comp)) => {
                    if let Some(comp_entry) = comp {
                        cis_composed.push(comp_entry);
                    }
                    c
                }
                None => {
                    merged_alts.truncate(orig_merged_len);
                    let b_wins = b
                        .gq
                        .cmp(&a.gq)
                        .then_with(|| b.qual.total_cmp(&a.qual))
                        .then_with(|| b.ref_len().cmp(&a.ref_len()))
                        .is_gt();
                    if b_wins { y } else { x }
                }
            },
            (Some(x), _) | (_, Some(x)) => x,
            (None, None) => 0,
        };
        let g = if emit_haploid_gt {
            [GenotypeAllele::allele(h), GenotypeAllele::NONE]
        } else {
            [GenotypeAllele::allele(h), GenotypeAllele::allele(h)]
        };
        (g, false, None)
    } else if let Some(res) = diploid_hap_resolution {
        res
    } else {
        let mut combined: StackVec<u16, 4> = StackVec::new();
        for &x in a_called.iter().chain(b_called.iter()) {
            if !combined.contains(&x) && combined.len() < 2 {
                combined.push(x);
            }
        }
        let g = match combined.as_slice() {
            [x, y] => [GenotypeAllele::allele((*x).min(*y)), GenotypeAllele::allele((*x).max(*y))],
            [x] => [GenotypeAllele::REF, GenotypeAllele::allele(*x)],
            _ => [GenotypeAllele::REF, GenotypeAllele::REF],
        };
        (g, false, None)
    };

    let m_new = merged_alts.len();
    let total_new = m_new + 2; // REF + concrete ALTs + <*>
    let gq = a.gq.min(b.gq);
    let min_dp = match (a.min_dp(), b.min_dp()) {
        (Some(x), Some(y)) => Some(x.min(y)),
        (x, y) => x.or(y),
    };
    let filter = if a.filter == FilterStatus::Pass || b.filter == FilterStatus::Pass {
        FilterStatus::Pass
    } else {
        a.filter
    };

    let is_in_gt = |k1: u16| -> bool {
        gt[0].index() == Some(k1 as usize) || gt[1].index() == Some(k1 as usize)
    };
    let is_absorbed = |k1: u16| -> bool {
        !cis_composed.is_empty()
            && (a_called.contains(&k1) || b_called.contains(&k1))
            && !is_in_gt(k1)
    };

    let pair = [(a, a_map.as_slice()), (b, b_map.as_slice())];
    let a_ad = a.ad();
    let b_ad = b.ad();
    let mut ad: StackVec<u16, 10> = StackVec::new();
    if a_ad.len() > a.alt_count() && b_ad.len() > b.alt_count() {
        ad.resize(total_new, 0);
        ad[0] = a_ad[0].min(b_ad[0]);
        for &(rec, map) in &pair {
            let rec_ad = rec.ad();
            let rec_m = rec.alt_count();
            for (j, &mj) in map[1..].iter().enumerate() {
                if mj >= 1 && (mj as usize) <= m_new {
                    ad[mj as usize] = ad[mj as usize].max(rec_ad[j + 1]);
                }
            }
            ad[m_new + 1] = ad[m_new + 1].max(rec_ad.get(rec_m + 1).copied().unwrap_or(0));
        }
        for &(c, x, y) in &cis_composed {
            if c >= 1 && (c as usize) <= m_new && (x as usize) <= m_new && (y as usize) <= m_new {
                let comp_ad = ad[x as usize].min(ad[y as usize]);
                ad[c as usize] = ad[c as usize].max(comp_ad);
                if x != c && is_in_gt(x) {
                    ad[x as usize] = ad[x as usize].saturating_sub(comp_ad);
                }
                if y != c && y != x && is_in_gt(y) {
                    ad[y as usize] = ad[y as usize].saturating_sub(comp_ad);
                }
            }
        }
        let merged_dp = u32::from(a.dp.min(b.dp));
        if merged_dp > 0 {
            let mut kept_alt_sum = u32::from(ad[m_new + 1]);
            for k in 0..m_new {
                let k1 = (k + 1) as u16;
                if !is_absorbed(k1) {
                    kept_alt_sum = kept_alt_sum.saturating_add(u32::from(ad[k + 1]));
                }
            }
            ad[0] = ad[0].min(merged_dp.saturating_sub(kept_alt_sum) as u16);
        }
    }
    let a_vaf = a.vaf();
    let b_vaf = b.vaf();
    let mut vaf: StackVec<f32, 5> = StackVec::new();
    if a_vaf.len() >= a.alt_count() && b_vaf.len() >= b.alt_count() {
        vaf.resize(m_new + 1, 0.0);
        for &(rec, map) in &pair {
            let rec_vaf = rec.vaf();
            let rec_m = rec.alt_count();
            for (j, &mj) in map[1..].iter().enumerate() {
                if mj >= 1 && (mj as usize) <= m_new {
                    vaf[mj as usize - 1] = vaf[mj as usize - 1].max(rec_vaf[j]);
                }
            }
            vaf[m_new] = vaf[m_new].max(rec_vaf.get(rec_m).copied().unwrap_or(0.0));
        }
        for &(c, x, y) in &cis_composed {
            if c >= 1 && (c as usize) <= m_new && (x as usize) <= m_new && (y as usize) <= m_new {
                vaf[c as usize - 1] = vaf[c as usize - 1].max(vaf[x as usize - 1].min(vaf[y as usize - 1]));
            }
        }
    }

    let gq_penalty = u16::from(gq).max(1);
    let non_ref_penalty = gq_penalty.saturating_mul(10);
    let mut pl: StackVec<u16, 28> = StackVec::new();
    if emit_haploid_gt {
        let called = gt[0].index().unwrap_or(0);
        pl.resize(haploid_pl_count(total_new), gq_penalty);
        pl[m_new + 1] = non_ref_penalty;
        if called < pl.len() {
            pl[called] = 0;
        }
    } else {
        pl.resize(diploid_pl_count(total_new), gq_penalty);
        let star = m_new + 1;
        for u in 0..=star {
            pl[diploid_pl_index(u, star)] = non_ref_penalty;
        }
        if let (Some(g0), Some(g1)) = (gt[0].index(), gt[1].index())
            && g0 <= m_new
            && g1 <= m_new
        {
            pl[diploid_pl_index(g0, g1)] = 0;
        }
    }

    let out = VariantRecord::from_parts(
        a.pos,
        a.qual.max(b.qual),
        filter,
        common_ref,
        CompactSlice::from_vec(merged_alts),
        CompactSlice::from_slice(&ad),
        CompactSlice::from_slice(&vaf),
        CompactSlice::from_slice(&pl),
        gt,
        phased,
        gq,
        a.dp.min(b.dp),
        min_dp,
        ps,
    );
    if !cis_composed.is_empty() {
        let mut keep_mask: StackVec<bool, 8> = StackVec::with_capacity(m_new);
        let mut dropped_any = false;
        for k in 0..m_new {
            let k1 = (k + 1) as u16;
            let absorbed = is_absorbed(k1);
            if absorbed {
                dropped_any = true;
            }
            keep_mask.push(!absorbed);
        }
        if dropped_any {
            return subset_variant_record_alts(&out, &keep_mask);
        }
    }
    out
}

/// Sorts `variants` by `pos` and reconciles any intra-sample records sharing the exact same `pos`,
/// appending `variant_to_ref_block` for every dropped or merged record to `bridge_blocks`.
fn reconcile_same_pos_variants(
    variants: &mut Vec<VariantRecord>,
    bridge_blocks: &mut Vec<RefBlock>,
    ploidy_ctx: Option<&ContigPloidyContext>,
    sample_idx: usize,
    win_start: u32,
    win_end: u32,
) {
    if variants.len() <= 1 {
        return;
    }
    variants.sort_by_key(|v| v.pos);

    let mut write_idx = 0usize;
    let mut read_idx = 0usize;
    while read_idx < variants.len() {
        let pos = variants[read_idx].pos;
        let mut group_end = read_idx + 1;
        while group_end < variants.len() && variants[group_end].pos == pos {
            group_end += 1;
        }
        if group_end - read_idx == 1 {
            if write_idx != read_idx {
                variants.swap(write_idx, read_idx);
            }
            write_idx += 1;
        } else {
            // Reconcile collision group at `pos`.
            let mut acc = variants[read_idx].clone();
            if let Some(clamped) = variant_to_ref_block(&acc).clamp(win_start, win_end) {
                bridge_blocks.push(clamped);
            }
            for cand in &variants[read_idx + 1..group_end] {
                if let Some(clamped) = variant_to_ref_block(cand).clamp(win_start, win_end) {
                    bridge_blocks.push(clamped);
                }
                let span_end = acc.end_pos().max(cand.end_pos());
                let both_haploid = acc.is_haploid() && cand.is_haploid();
                let eff_ploidy = ploidy_ctx.map_or(
                    if both_haploid {
                        EffectivePloidy::Haploid
                    } else {
                        EffectivePloidy::Diploid
                    },
                    |ctx| ctx.effective_ploidy_for_sample(sample_idx, pos, span_end, both_haploid),
                );
                let acc_called = record_has_called_alt(&acc, eff_ploidy);
                let cand_called = record_has_called_alt(cand, eff_ploidy);
                acc = match (acc_called, cand_called) {
                    (true, true) => merge_two_called_same_pos(&acc, cand, eff_ploidy),
                    (true, false) => acc,
                    (false, true) => cand.clone(),
                    (false, false) => {
                        let acc_miss = record_is_missing(&acc);
                        let cand_miss = record_is_missing(cand);
                        match (acc_miss, cand_miss) {
                            (false, true) => acc,
                            (true, false) => cand.clone(),
                            _ => {
                                if cand.ref_len() > acc.ref_len()
                                    || (cand.ref_len() == acc.ref_len()
                                        && cand.gq > acc.gq)
                                {
                                    cand.clone()
                                } else {
                                    acc
                                }
                            }
                        }
                    }
                };
            }
            variants[write_idx] = acc;
            write_idx += 1;
        }
        read_idx = group_end;
    }
    variants.truncate(write_idx);
}

#[inline]
fn push_coalesced_ref_block(out: &mut Vec<RefBlock>, blk: RefBlock) {
    if let Some(last) = out.last_mut()
        && last.end < blk.start
        && u64::from(last.end) + 1 == u64::from(blk.start)
        && last.same_attrs(&blk)
    {
        last.end = blk.end;
        return;
    }
    out.push(blk);
}

/// Repairs a sample's `ref_blocks` within `[win_start, win_end]` by merging `bridge_blocks`,
/// flattening overlaps into strictly sorted disjoint blocks, and subtracting every final
/// variant's reference span `[v.pos, v.end_pos()]`.
fn repair_window_ref_blocks(
    ref_blocks: &mut Vec<RefBlock>,
    bridge_blocks: &[RefBlock],
    final_variants: &[VariantRecord],
    win_start: u32,
    win_end: u32,
) {
    if ref_blocks.is_empty() && bridge_blocks.is_empty() {
        return;
    }

    let mut combined: Vec<RefBlock> = Vec::with_capacity(ref_blocks.len() + bridge_blocks.len());
    for blk in ref_blocks.iter().chain(bridge_blocks.iter()) {
        if let Some(c) = blk.clamp(win_start, win_end) {
            combined.push(c);
        }
    }
    if combined.is_empty() {
        ref_blocks.clear();
        return;
    }
    combined.sort_unstable_by_key(|b| (b.start, b.end));

    // Flatten overlapping clusters into strictly sorted disjoint blocks.
    let mut disjoint: Vec<RefBlock> = Vec::with_capacity(combined.len());
    let mut endpoints: Vec<u64> = Vec::new();
    let mut cluster: Vec<RefBlock> = Vec::new();
    let mut i = 0usize;
    while i < combined.len() {
        let mut cluster_end = combined[i].end;
        let mut j = i + 1;
        while j < combined.len() && combined[j].start <= cluster_end {
            cluster_end = cluster_end.max(combined[j].end);
            j += 1;
        }
        if j == i + 1 {
            push_coalesced_ref_block(&mut disjoint, combined[i]);
        } else {
            endpoints.clear();
            for blk in &combined[i..j] {
                endpoints.push(u64::from(blk.start));
                endpoints.push(u64::from(blk.end) + 1);
            }
            endpoints.sort_unstable();
            endpoints.dedup();
            for seg in endpoints.windows(2) {
                let s = seg[0] as u32;
                let e = (seg[1] - 1) as u32;
                if s > e {
                    continue;
                }
                cluster.clear();
                for blk in &combined[i..j] {
                    if blk.start <= e && blk.end >= s {
                        cluster.push(*blk);
                    }
                }
                if cluster.len() == 1 {
                    push_coalesced_ref_block(
                        &mut disjoint,
                        RefBlock {
                            start: s,
                            end: e,
                            ..cluster[0]
                        },
                    );
                } else if !cluster.is_empty()
                    && let Some(agg) = aggregate_ref_blocks(&cluster, s, e)
                {
                    push_coalesced_ref_block(&mut disjoint, agg);
                }
            }
        }
        i = j;
    }

    if final_variants.is_empty() {
        *ref_blocks = disjoint;
        return;
    }

    // Build sorted coalesced variant spans clamped to `[win_start, win_end]`.
    let mut var_spans: StackVec<(u32, u32), 16> = StackVec::new();
    for v in final_variants {
        let vs = v.pos.max(win_start);
        let ve = v.end_pos().min(win_end);
        if vs <= ve {
            var_spans.push((vs, ve));
        }
    }
    if var_spans.is_empty() {
        *ref_blocks = disjoint;
        return;
    }
    var_spans.as_mut_slice().sort_unstable();
    let mut coalesced_spans: StackVec<(u32, u32), 16> = StackVec::with_capacity(var_spans.len());
    for &(vs, ve) in var_spans.as_slice() {
        if let Some(last) = coalesced_spans.as_mut_slice().last_mut()
            && u64::from(vs) <= u64::from(last.1) + 1
        {
            last.1 = last.1.max(ve);
        } else {
            coalesced_spans.push((vs, ve));
        }
    }

    // Subtract variant spans from disjoint ref blocks in a single linear pass.
    let mut repaired: Vec<RefBlock> = Vec::with_capacity(disjoint.len() + coalesced_spans.len());
    let mut sp_idx = 0usize;
    for blk in disjoint {
        let mut cur_start = blk.start;
        while sp_idx < coalesced_spans.len() && coalesced_spans[sp_idx].1 < cur_start {
            sp_idx += 1;
        }
        let mut scan = sp_idx;
        while scan < coalesced_spans.len() && coalesced_spans[scan].0 <= blk.end {
            let (vs, ve) = coalesced_spans[scan];
            if vs > cur_start {
                repaired.push(RefBlock {
                    start: cur_start,
                    end: vs - 1,
                    ..blk
                });
            }
            if ve >= blk.end {
                cur_start = blk.end.saturating_add(1);
                break;
            }
            cur_start = ve + 1;
            scan += 1;
        }
        if cur_start <= blk.end && cur_start >= blk.start {
            repaired.push(RefBlock {
                start: cur_start,
                end: blk.end,
                ..blk
            });
        }
    }
    *ref_blocks = repaired;
}

/// Slot geometry descriptor for [`normalize_window_table_in_place`].
pub struct NormWindowSpec<'a> {
    pub contig_id: u16,
    pub contig_name: &'a str,
    pub win_start: u32,
    pub win_end: u32,
    pub ploidy_ctx: Option<&'a ContigPloidyContext>,
    /// True when the preceding window on this same contig was already emitted in an earlier batch.
    pub is_emitted_contig_continuation: bool,
    /// True when this slot was already normalized in an earlier batch (held back across a batch seam).
    pub already_normalized: bool,
    /// True when this window overlapped active fetch target intervals (`true` for all windows
    /// when no `-r`/`-R` filter is active). Unfetched placeholder slots are skipped and break runs.
    pub is_fetched: bool,
    /// Minimum 1-based coordinate floor from any earlier already-emitted/fetched window on this
    /// same contig before an unfetched `-r`/`-R` gap (`1` when none).
    pub prior_contig_floor: u32,
}

struct CrossWindowMigration {
    sample_idx: usize,
    record: VariantRecord,
}

/// Normalizes all `VariantRecord`s inside `table[0..slots.len()][0..num_samples]` in memory,
/// preserving `.glst` raw purity (caller must encode `--write-store` before calling this).
///
/// Handles:
/// - contiguous multi-contig batches (fetching one padded FASTA slice per contiguous contig run),
/// - multiallelic unblocking (`#35` Case 3) and divergent compound-het splitting,
/// - cross-window leftward migration and spanning-copy re-insertion across all slots in a run,
/// - intra-sample same-`pos` collision reconciliation and gap-free `RefBlock` repair.
///
/// Returns `(clamped_records, outbound_right_migrations)`, where `clamped_records` is the number
/// of variant records whose left-alignment hit the cross-batch `min_pos_floor` (`floor > 1`) and
/// `outbound_right_migrations` holds any records trimmed past the end of the final contig run for
/// delivery into the next contiguous batch.
pub fn normalize_window_table_in_place(
    specs: &[NormWindowSpec<'_>],
    slot_has_variants: &mut [bool],
    table: &mut [Vec<PackedWindowBuffer>],
    fasta: &IndexedFasta,
    inbound_from_prev_batch: Vec<(usize, VariantRecord)>,
) -> Result<(usize, Vec<(usize, VariantRecord)>)> {
    let num_slots = specs.len();
    if num_slots == 0 {
        return Ok((0, Vec::new()));
    }

    let mut total_clamped = 0usize;
    let mut pending_prev_batch = inbound_from_prev_batch;
    let mut outbound_to_next_batch: Vec<(usize, VariantRecord)> = Vec::new();
    let mut prev_run_end_on_contig: Option<(u16, u32)> = None;
    let mut run_start = 0usize;
    while run_start < num_slots {
        while run_start < num_slots && !specs[run_start].is_fetched {
            if run_start == 0 {
                pending_prev_batch.clear();
            }
            if slot_has_variants[run_start] {
                slot_has_variants[run_start] = false;
            }
            for buf in &mut table[run_start] {
                if !buf.is_empty() {
                    buf.clear();
                }
            }
            run_start += 1;
        }
        if run_start >= num_slots {
            break;
        }
        let cid = specs[run_start].contig_id;
        let cname = specs[run_start].contig_name;
        let mut run_end = run_start + 1;
        while run_end < num_slots
            && specs[run_end].is_fetched
            && specs[run_end].contig_id == cid
            && u64::from(specs[run_end - 1].win_end) + 1 == u64::from(specs[run_end].win_start)
        {
            run_end += 1;
        }

        let run_specs = &specs[run_start..run_end];
        let run_len = run_specs.len();
        let run_inbound_prev = if run_start == 0 {
            std::mem::take(&mut pending_prev_batch)
        } else {
            Vec::new()
        };
        let has_inbound_prev = !run_inbound_prev.is_empty();
        let unnorm_active_span = (0..run_len)
            .filter(|&rel| !run_specs[rel].already_normalized && slot_has_variants[run_start + rel])
            .fold(None, |acc: Option<(usize, usize)>, rel| match acc {
                None => Some((rel, rel)),
                Some((first, _)) => Some((first, rel)),
            });
        let has_held_with_downstream = (0..run_len).any(|rel| {
            run_specs[rel].already_normalized
                && slot_has_variants[run_start + rel]
                && run_specs[rel + 1..].iter().any(|dst| !dst.already_normalized)
        });
        if unnorm_active_span.is_some() || has_held_with_downstream || has_inbound_prev {
            let same_batch_floor = match prev_run_end_on_contig {
                Some((prev_cid, prev_end)) if prev_cid == cid => prev_end.saturating_add(1),
                _ => 1,
            };
            let min_pos_floor = if specs[run_start].is_emitted_contig_continuation {
                specs[run_start].win_start
            } else {
                specs[run_start]
                    .prior_contig_floor
                    .max(same_batch_floor)
                    .min(specs[run_start].win_start)
                    .max(1)
            };
            let pad_bp = run_specs
                .iter()
                .map(|s| s.win_end.saturating_sub(s.win_start).saturating_add(1))
                .max()
                .unwrap_or(1)
                .max(1);
            let fasta_bundle = if let Some((first_rel, last_rel)) = unnorm_active_span {
                let contig_len_u64 = fasta.contig_length(cname).ok_or_else(|| {
                    anyhow::anyhow!("contig '{cname}' missing from FASTA index")
                })?;
                let contig_len = u32::try_from(contig_len_u64)?;
                let fetch_start = if specs[run_start].is_emitted_contig_continuation
                    && specs[run_start].already_normalized
                {
                    min_pos_floor.max(1)
                } else {
                    let left_anchor = run_specs[first_rel]
                        .win_start
                        .min(specs[run_start].win_start);
                    left_anchor.saturating_sub(pad_bp).max(min_pos_floor.max(1))
                };
                let fetch_end = run_specs[last_rel]
                    .win_end
                    .saturating_add(pad_bp)
                    .min(contig_len);
                let seq = fasta.fetch_region_upper(cname, fetch_start, fetch_end)?;
                Some((seq, fetch_start, contig_len))
            } else {
                None
            };
            let fallback_chunk_bp = pad_bp.max(MIN_FASTA_FALLBACK_CHUNK_BP);
            let view_opt = fasta_bundle
                .as_ref()
                .map(|(seq, fetch_start, contig_len)| ContigFastaView {
                    contig_name: cname,
                    seq,
                    seq_start_1based: *fetch_start,
                    contig_len: *contig_len,
                    fasta_fallback: Some(fasta),
                    fallback_chunk_bp,
                    #[cfg(test)]
                    fallback_fetches: std::sync::atomic::AtomicUsize::new(0),
                    #[cfg(test)]
                    fallback_fetched_bp: std::sync::atomic::AtomicU64::new(0),
                });

            // Stage 1: normalize each (slot, sample) cell in parallel.
            let clamped_records = AtomicUsize::new(0);
            let stage1_migrations: Vec<Vec<CrossWindowMigration>> = table[run_start..run_end]
                .par_iter_mut()
                .enumerate()
                .map(|(rel_slot, sample_bufs)| -> Result<Vec<CrossWindowMigration>> {
                    if !slot_has_variants[run_start + rel_slot] {
                        return Ok(Vec::new());
                    }
                    let spec = &run_specs[rel_slot];
                    let win_start = spec.win_start;
                    let win_end = spec.win_end;
                    let is_run_start = rel_slot == 0;
                    let has_next_slot = rel_slot + 1 < run_len;
                    let mut migrations: Vec<CrossWindowMigration> = Vec::new();
                    if spec.already_normalized {
                        if has_next_slot {
                            for (sample_idx, buf) in sample_bufs.iter().enumerate() {
                                for v in &buf.variants {
                                    if v.end_pos() > win_end {
                                        migrations.push(CrossWindowMigration {
                                            sample_idx,
                                            record: v.clone(),
                                        });
                                    }
                                }
                            }
                        }
                        return Ok(migrations);
                    }
                    let view = view_opt
                        .as_ref()
                        .expect("FASTA view populated when unnormalized slot has variants");

                    for (sample_idx, buf) in sample_bufs.iter_mut().enumerate() {
                        if buf.variants.is_empty() {
                            continue;
                        }
                        let force_rewrite =
                            !is_run_start && buf.variants.iter().any(|v| v.pos < win_start);
                        let norm_one = |raw_v: &VariantRecord| -> Result<NormOutcome> {
                            let default_ploidy = if raw_v.is_haploid() {
                                EffectivePloidy::Haploid
                            } else {
                                EffectivePloidy::Diploid
                            };
                            let eff_ploidy = spec.ploidy_ctx.map_or(default_ploidy, |ctx| {
                                ctx.effective_ploidy_for_sample(
                                    sample_idx,
                                    raw_v.pos,
                                    raw_v.end_pos(),
                                    raw_v.is_haploid(),
                                )
                            });
                            let floor = if raw_v.pos < win_start { 1 } else { min_pos_floor };
                            let mut hit_floor = false;
                            let res = normalize_variant_record_inner(
                                raw_v,
                                eff_ploidy,
                                view,
                                floor,
                                Some(&mut hit_floor),
                            );
                            if hit_floor {
                                clamped_records.fetch_add(1, Ordering::Relaxed);
                            }
                            res
                        };

                        // Single-pass fast scan: stays allocation-free when no variant changes;
                        // lazily transitions to copy-on-write at the first modified record.
                        let mut first_change: Option<(usize, NormOutcome)> = None;
                        if !force_rewrite {
                            for (vi, raw_v) in buf.variants.iter().enumerate() {
                                let outcome = norm_one(raw_v)?;
                                if matches!(outcome, NormOutcome::Unchanged)
                                    && raw_v.end_pos() >= win_start
                                    && raw_v.pos <= win_end
                                {
                                    continue;
                                }
                                first_change = Some((vi, outcome));
                                break;
                            }
                            if first_change.is_none() {
                                if has_next_slot {
                                    for raw_v in &buf.variants {
                                        if (raw_v.pos >= win_start || is_run_start)
                                            && raw_v.end_pos() > win_end
                                        {
                                            migrations.push(CrossWindowMigration {
                                                sample_idx,
                                                record: raw_v.clone(),
                                            });
                                        }
                                    }
                                }
                                continue;
                            }
                        }

                        let old_variants = std::mem::take(&mut buf.variants);
                        let mut kept: Vec<VariantRecord> = Vec::with_capacity(old_variants.len());
                        let mut bridge_blocks: Vec<RefBlock> = Vec::new();
                        let mut old_iter = old_variants.into_iter();
                        let mut pending = first_change.map(|(vi, outcome)| {
                            kept.extend(old_iter.by_ref().take(vi));
                            outcome
                        });
                        let emit_one = |rec: VariantRecord,
                                        raw_was_upstream: bool,
                                        kept: &mut Vec<VariantRecord>,
                                        migrations: &mut Vec<CrossWindowMigration>| {
                            if rec.pos < win_start {
                                if raw_was_upstream {
                                    if rec.end_pos() >= win_start {
                                        kept.push(rec);
                                    }
                                } else {
                                    if rec.end_pos() >= win_start {
                                        kept.push(rec.clone());
                                    }
                                    if !is_run_start {
                                        migrations.push(CrossWindowMigration {
                                            sample_idx,
                                            record: rec,
                                        });
                                    }
                                }
                            } else if rec.pos <= win_end {
                                kept.push(rec);
                            } else {
                                // Left-trimming can advance `new_pos` past `win_end`, including past
                                // the end of the current batch.
                                migrations.push(CrossWindowMigration {
                                    sample_idx,
                                    record: rec,
                                });
                            }
                        };

                        for raw_v in old_iter {
                            if pending.is_none() && raw_v.pos < win_start && !is_run_start {
                                // Drop upstream raw spanning copy and bridge its span; Stage 2
                                // re-inserts the normalized copy if it still reaches `win_start`.
                                if let Some(rb) =
                                    variant_to_ref_block(&raw_v).clamp(win_start, win_end)
                                {
                                    bridge_blocks.push(rb);
                                }
                                continue;
                            }
                            let outcome = match pending.take() {
                                Some(o) => o,
                                None => norm_one(&raw_v)?,
                            };
                            if !matches!(outcome, NormOutcome::Unchanged)
                                && let Some(rb) =
                                    variant_to_ref_block(&raw_v).clamp(win_start, win_end)
                            {
                                bridge_blocks.push(rb);
                            }
                            let raw_was_upstream = raw_v.pos < win_start;
                            match outcome {
                                NormOutcome::Unchanged => {
                                    emit_one(raw_v, raw_was_upstream, &mut kept, &mut migrations);
                                }
                                NormOutcome::Single(rec) => {
                                    emit_one(rec, raw_was_upstream, &mut kept, &mut migrations);
                                }
                                NormOutcome::Split(pair) => {
                                    let [r0, r1] = *pair;
                                    emit_one(r0, raw_was_upstream, &mut kept, &mut migrations);
                                    emit_one(r1, raw_was_upstream, &mut kept, &mut migrations);
                                }
                            }
                        }

                        reconcile_same_pos_variants(
                            &mut kept,
                            &mut bridge_blocks,
                            spec.ploidy_ctx,
                            sample_idx,
                            win_start,
                            win_end,
                        );
                        repair_window_ref_blocks(
                            &mut buf.ref_blocks,
                            &bridge_blocks,
                            &kept,
                            win_start,
                            win_end,
                        );
                        if has_next_slot {
                            for v in &kept {
                                if (v.pos >= win_start || is_run_start) && v.end_pos() > win_end {
                                    migrations.push(CrossWindowMigration {
                                        sample_idx,
                                        record: v.clone(),
                                    });
                                }
                            }
                        }
                        buf.variants = kept;
                    }

                    Ok(migrations)
                })
                .collect::<Result<Vec<_>>>()?;

            // Stage 2: route cross-window migrations and spanning copies to target slots.
            let last_run_win_end = run_specs[run_len - 1].win_end;
            let is_final_batch_run = run_end == num_slots;
            let mut inbound: Vec<Vec<(usize, VariantRecord)>> = vec![Vec::new(); run_len];
            for (sample_idx, rec) in run_inbound_prev {
                let rec_start = rec.pos;
                let rec_end = rec.end_pos();
                if rec_start > last_run_win_end {
                    if is_final_batch_run {
                        outbound_to_next_batch.push((sample_idx, rec));
                    }
                    continue;
                }
                for (dst_rel, dst_spec) in run_specs.iter().enumerate() {
                    if (!dst_spec.already_normalized || rec_start >= dst_spec.win_start)
                        && rec_start <= dst_spec.win_end
                        && rec_end >= dst_spec.win_start
                    {
                        inbound[dst_rel].push((sample_idx, rec.clone()));
                    }
                }
            }
            for (src_rel, mut migs) in stage1_migrations.into_iter().enumerate() {
                let src_already_norm = run_specs[src_rel].already_normalized;
                for mig in migs.drain(..) {
                    let rec_start = mig.record.pos;
                    let rec_end = mig.record.end_pos();
                    if rec_start > last_run_win_end {
                        if is_final_batch_run {
                            outbound_to_next_batch.push((mig.sample_idx, mig.record));
                        }
                        continue;
                    }
                    for (dst_rel, dst_spec) in run_specs.iter().enumerate() {
                        if dst_rel == src_rel {
                            continue;
                        }
                        if src_already_norm && (dst_rel < src_rel || dst_spec.already_normalized) {
                            continue;
                        }
                        if rec_start <= dst_spec.win_end && rec_end >= dst_spec.win_start {
                            inbound[dst_rel].push((mig.sample_idx, mig.record.clone()));
                        }
                    }
                }
            }

            for dst_rel in 0..run_len {
                let mut arrivals = std::mem::take(&mut inbound[dst_rel]);
                if arrivals.is_empty() {
                    continue;
                }
                let spec = &run_specs[dst_rel];
                let dst_win_start = spec.win_start;
                let dst_win_end = spec.win_end;
                let dst_ploidy_ctx = spec.ploidy_ctx;
                arrivals.sort_by_key(|(s_idx, _)| *s_idx);
                let mut iter = arrivals.into_iter().peekable();
                while let Some((s_idx, first_rec)) = iter.next() {
                    let mut collided_owned_pos: StackVec<u32, 4> = StackVec::new();
                    {
                        let buf = &mut table[run_start + dst_rel][s_idx];
                        buf.variants.push(first_rec);
                        while iter.peek().is_some_and(|(next_s, _)| *next_s == s_idx) {
                            buf.variants.push(iter.next().unwrap().1);
                        }
                        if buf.variants.len() > 1 {
                            let mut seen_pos: StackVec<u32, 8> = StackVec::new();
                            for v in &buf.variants {
                                if v.pos >= dst_win_start && v.pos <= dst_win_end {
                                    if seen_pos.contains(&v.pos) {
                                        if !collided_owned_pos.contains(&v.pos) {
                                            collided_owned_pos.push(v.pos);
                                        }
                                    } else {
                                        seen_pos.push(v.pos);
                                    }
                                }
                            }
                        }
                        let mut bridge_blocks = Vec::new();
                        reconcile_same_pos_variants(
                            &mut buf.variants,
                            &mut bridge_blocks,
                            dst_ploidy_ctx,
                            s_idx,
                            dst_win_start,
                            dst_win_end,
                        );
                        repair_window_ref_blocks(
                            &mut buf.ref_blocks,
                            &bridge_blocks,
                            &buf.variants,
                            dst_win_start,
                            dst_win_end,
                        );
                    }
                    if !collided_owned_pos.is_empty() && dst_rel + 1 < run_len {
                        for &cpos in collided_owned_pos.iter() {
                            let reconciled_opt = table[run_start + dst_rel][s_idx]
                                .variants
                                .iter()
                                .find(|v| v.pos == cpos)
                                .cloned();
                            for (next_rel, next_spec) in
                                run_specs.iter().enumerate().skip(dst_rel + 1)
                            {
                                inbound[next_rel].retain(|(s, r)| !(*s == s_idx && r.pos == cpos));
                                let next_buf = &mut table[run_start + next_rel][s_idx];
                                let mut stale_bridges = Vec::new();
                                next_buf.variants.retain(|v| {
                                    if v.pos == cpos {
                                        if let Some(rb) = variant_to_ref_block(v)
                                            .clamp(next_spec.win_start, next_spec.win_end)
                                        {
                                            stale_bridges.push(rb);
                                        }
                                        false
                                    } else {
                                        true
                                    }
                                });
                                if !stale_bridges.is_empty() {
                                    repair_window_ref_blocks(
                                        &mut next_buf.ref_blocks,
                                        &stale_bridges,
                                        &next_buf.variants,
                                        next_spec.win_start,
                                        next_spec.win_end,
                                    );
                                }
                                if let Some(ref rv) = reconciled_opt
                                    && rv.end_pos() >= next_spec.win_start
                                {
                                    inbound[next_rel].push((s_idx, rv.clone()));
                                }
                            }
                        }
                    }
                }
            }

            for rel_slot in 0..run_len {
                let slot_idx = run_start + rel_slot;
                slot_has_variants[slot_idx] = table[slot_idx]
                    .iter()
                    .any(|b| !b.variants.is_empty());
            }
            total_clamped += clamped_records.into_inner();
        }

        prev_run_end_on_contig = Some((cid, run_specs[run_len - 1].win_end));
        run_start = run_end;
    }

    Ok((total_clamped, outbound_to_next_batch))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyper::{
        DefaultDeepVariantAggregator, ExtraInfoFlags, FilterConfig, genotype_window_with_config,
    };
    use crate::unifier::unify_window_sites_with_carriers;

    const HET: [GenotypeAllele; 2] = [GenotypeAllele::REF, GenotypeAllele::allele(1)];
    const HOM_REF: [GenotypeAllele; 2] = [GenotypeAllele::REF, GenotypeAllele::REF];
    const STD_PL: &[u16] = &[40, 0, 60, 200, 210, 900];

    #[allow(clippy::too_many_arguments)]
    fn make_var_ad_vaf(
        pos: u32,
        ref_s: &str,
        alts: &[&str],
        gt: [GenotypeAllele; 2],
        phased: bool,
        ad: &[u16],
        vaf: &[f32],
        pl: &[u16],
    ) -> VariantRecord {
        let mut alt_b: CompactVec<AlleleBytes, 1> = CompactVec::new();
        for a in alts {
            alt_b.push(AlleleBytes::from_slice(a.as_bytes()));
        }
        VariantRecord::from_parts(
            pos,
            30.0,
            FilterStatus::Pass,
            AlleleBytes::from_slice(ref_s.as_bytes()),
            alt_b.into_compact(),
            CompactSlice::from_slice(ad),
            CompactSlice::from_slice(vaf),
            CompactSlice::from_slice(pl),
            gt,
            phased,
            30,
            30,
            None,
            phased.then_some(100),
        )
    }

    fn make_var(
        pos: u32,
        ref_s: &str,
        alts: &[&str],
        gt: [GenotypeAllele; 2],
        phased: bool,
        pl: &[u16],
    ) -> VariantRecord {
        let mut ad = StackVec::<u16, 10>::new();
        ad.resize(alts.len() + 2, 10);
        ad[alts.len() + 1] = 0;
        let mut vaf = StackVec::<f32, 5>::new();
        vaf.resize(alts.len() + 1, 0.5);
        vaf[alts.len()] = 0.0;
        make_var_ad_vaf(pos, ref_s, alts, gt, phased, &ad, &vaf, pl)
    }

    fn make_ref_block(start: u32, end: u32) -> RefBlock {
        RefBlock::new(start, end, 30, 60, 600, 40, 0)
    }

    fn build_contig_seq(len: usize, overlays: &[(u32, &[u8])]) -> Vec<u8> {
        let motif = b"CGCGCTCG";
        let mut seq: Vec<u8> = (0..len).map(|i| motif[i % motif.len()]).collect();
        for &(pos_1based, bases) in overlays {
            let s = (pos_1based - 1) as usize;
            seq[s..s + bases.len()].copy_from_slice(bases);
        }
        seq
    }

    fn assert_aligned(
        view: &ContigFastaView<'_>,
        pos: u32,
        ref_s: &str,
        alt_s: &str,
        floor: u32,
        expected: Option<(u32, &str, &str)>,
    ) -> Result<()> {
        let alt = [AlleleBytes::from_slice(alt_s.as_bytes())];
        let got = left_align_and_trim_alleles_with_floor(view, pos, ref_s.as_bytes(), &alt, floor)?;
        match (got, expected) {
            (None, None) => Ok(()),
            (Some((p, r, a)), Some((ep, er, ea))) => {
                assert_eq!((p, r.as_slice(), a[0].as_slice()), (ep, er.as_bytes(), ea.as_bytes()));
                Ok(())
            }
            (g, e) => panic!("alignment mismatch at {pos}:{ref_s}>{alt_s}: got {g:?}, expected {e:?}"),
        }
    }

    #[test]
    fn test_issue35_four_regression_pairs() -> Result<()> {
        // Cases 1 (8 bp poly-T), 2 (10 bp poly-A), and 4 (9 bp repeat).
        let cases = [
            (b"ATTTTTTTTT".as_slice(), 20, "ATTTTTTTT", "A", 21, "TTTTTTTTT", "T"),
            (b"TAAAAAAAAAAA".as_slice(), 20, "TAAAAAAAAAA", "T", 21, "AAAAAAAAAAA", "A"),
            (b"ATTGTTTTTCT".as_slice(), 20, "ATTGTTTTTC", "A", 21, "TTGTTTTTCT", "T"),
        ];
        for (overlay, lpos, lref, lalt, rpos, rref, ralt) in cases {
            let seq = build_contig_seq(80, &[(20, overlay)]);
            let view = ContigFastaView::from_slice("chr1", &seq, 1);
            assert_aligned(&view, lpos, lref, lalt, 1, None)?;
            assert_aligned(&view, rpos, rref, ralt, 1, Some((lpos, lref, lalt)))?;
        }

        // Case 3a: multiallelic blocked by uncalled ALT prunes TTTTTCC and shifts to 20: ATTTT > A.
        let seq3 = build_contig_seq(80, &[(20, b"ATTTTTCT")]);
        let view3 = ContigFastaView::from_slice("chr1", &seq3, 1);
        let blocked = make_var(21, "TTTTTCT", &["TCT", "TTTTTCC"], HET, false, &[40, 0, 50, 90, 95, 120, 200, 210, 220, 900]);
        let NormOutcome::Single(unblocked) = normalize_variant_record(&blocked, EffectivePloidy::Diploid, &view3, 1)? else {
            panic!("expected Single unblocked record");
        };
        assert_eq!((unblocked.pos, unblocked.ref_bytes(), unblocked.alt_count()), (20, b"ATTTT".as_slice(), 1));
        assert_eq!((unblocked.alt_bytes(0), unblocked.gt), (b"A".as_slice(), HET));
        assert_eq!(unblocked.pl(), &[40, 0, 50, 200, 210, 900]);

        // Case 3b: 4-sample cohort unification across s_a/s_b/s_c (20: ATTTTTT) and shifted s_d (21: TTTTT>T).
        let seq3b = build_contig_seq(80, &[(20, b"ATTTTTT")]);
        let view3b = ContigFastaView::from_slice("chr1", &seq3b, 1);
        let base = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 19), make_ref_block(27, 80)],
            variants: vec![make_var(20, "ATTTTTT", &["ATTT", "ATTTTT", "A"], HET, false, &[40, 0, 80, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90])],
            is_pvcf_synthesized: false,
        };
        let mut s_b = base.clone();
        s_b.variants[0].gt = [GenotypeAllele::REF, GenotypeAllele::allele(2)];
        let mut s_c = base.clone();
        s_c.variants[0].gt = [GenotypeAllele::REF, GenotypeAllele::allele(3)];
        let s_d = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 20), make_ref_block(26, 80)],
            variants: vec![make_var(21, "TTTTT", &["T"], HET, false, STD_PL)],
            is_pvcf_synthesized: false,
        };
        let mut buf_vec = vec![base, s_b, s_c, s_d];
        for b in &mut buf_vec {
            let raw = b.variants[0].clone();
            if let NormOutcome::Single(n) = normalize_variant_record(&raw, EffectivePloidy::Diploid, &view3b, 1)? {
                let bridge: Vec<_> = variant_to_ref_block(&raw).clamp(1, 80).into_iter().collect();
                b.variants = vec![n];
                repair_window_ref_blocks(&mut b.ref_blocks, &bridge, &b.variants, 1, 80);
            }
        }
        let unified = unify_window_sites_with_carriers(&buf_vec, 1, 80, None, None, true);
        assert_eq!(unified.sites.len(), 1);
        assert_eq!((unified.sites[0].pos, unified.sites[0].ref_allele.as_slice()), (20, b"ATTTTTT".as_slice()));
        assert!(unified.sites[0].alt_alleles.iter().any(|a| a.as_slice() == b"ATT"));
        assert!(unified.sites[0].alt_alleles.iter().any(|a| a.as_slice() == b"A"));
        Ok(())
    }

    #[test]
    fn test_edge_cases_insert_long_tr_pos1_floor_mismatch_and_n() -> Result<()> {
        let seq = build_contig_seq(120, &[(20, b"ATTTTT")]);
        let view = ContigFastaView::from_slice("chr1", &seq, 1);
        assert_aligned(&view, 25, "T", "TT", 1, Some((20, "A", "AT")))?; // 3' homopolymer insert
        assert_aligned(&view, 25, "T", "TT", 22, Some((22, "T", "TT")))?; // min_pos_floor clamp
        assert!(left_align_and_trim_alleles(&view, 25, b"G", &[AlleleBytes::from_slice(b"GG")]).is_err());

        let mut at_rep = vec![b'G'];
        at_rep.extend(b"AT".repeat(20));
        let seq_di = build_contig_seq(120, &[(20, &at_rep)]);
        assert_aligned(&ContigFastaView::from_slice("chr1", &seq_di, 1), 58, "TAT", "T", 1, Some((20, "GAT", "G")))?;

        let seq_p1 = build_contig_seq(40, &[(1, b"AAT")]);
        assert_aligned(&ContigFastaView::from_slice("chr1", &seq_p1, 1), 1, "AAT", "AT", 1, Some((1, "AA", "A")))?;

        let seq_n = build_contig_seq(40, &[(20, b"ANTTT")]);
        assert_aligned(&ContigFastaView::from_slice("chr1", &seq_n, 1), 20, "ATTTT", "A", 1, None)?;
        Ok(())
    }

    fn write_test_fasta(dir: &Path, seq: &[u8]) -> Result<IndexedFasta> {
        use std::io::Write;
        let fa_path = dir.join("ref.fa");
        let mut f = std::fs::File::create(&fa_path)?;
        writeln!(f, ">chr1")?;
        f.write_all(seq)?;
        writeln!(f)?;
        writeln!(
            std::fs::File::create(dir.join("ref.fa.fai"))?,
            "chr1\t{}\t6\t{}\t{}",
            seq.len(),
            seq.len(),
            seq.len() + 1
        )?;
        open_and_validate_fasta(
            &fa_path,
            &[ContigInfo {
                id: 0,
                name: "chr1".into(),
                length: Some(seq.len() as u32),
            }],
            None,
        )
    }

    #[test]
    fn test_ref_block_vacated_tail_bridging_prevents_missing_call() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let seq = build_contig_seq(80, &[(20, b"ATTTTTTTTT")]);
        let fasta = write_test_fasta(dir.path(), &seq)?;
        let s0 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 20), make_ref_block(30, 80)],
            variants: vec![make_var(21, "TTTTTTTTT", &["T"], HET, false, STD_PL)],
            is_pvcf_synthesized: false,
        };
        let s1 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 28), make_ref_block(30, 80)],
            variants: vec![make_var(29, "T", &["C"], HET, false, STD_PL)],
            is_pvcf_synthesized: false,
        };
        let specs = [NormWindowSpec {
            contig_id: 0,
            contig_name: "chr1",
            win_start: 1,
            win_end: 80,
            ploidy_ctx: None,
            is_emitted_contig_continuation: false,
            already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
        }];
        let mut table = vec![vec![s0, s1]];
        normalize_window_table_in_place(&specs, &mut [true], &mut table, &fasta, Vec::new())?;

        let recs = genotype_window_with_config(&table[0], 1, 80, None, None, &FilterConfig::default(), &DefaultDeepVariantAggregator);
        let snp_rec = recs.iter().find(|r| r.site.pos == 29).expect("expected SNP at 29");
        assert_eq!(snp_rec.sample(0).gt, HOM_REF, "Sample 0 must remain 0/0 at vacated 3' repeat tail pos 29");
        Ok(())
    }

    #[test]
    fn test_divergent_compound_het_split_and_same_pos_collision() -> Result<()> {
        let seq = build_contig_seq(80, &[(20, b"ATTTTT")]);
        let view = ContigFastaView::from_slice("chr1", &seq, 1);
        let compound = make_var(
            21,
            "TTTTT",
            &["T", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            true,
            &[100, 60, 80, 50, 0, 70, 200, 190, 180, 900],
        );
        let NormOutcome::Split(pair) = normalize_variant_record(&compound, EffectivePloidy::Diploid, &view, 1)? else {
            panic!("expected Split outcome for divergent 1/2");
        };
        let [r0, r1] = *pair;
        assert_eq!((r0.pos, r0.ref_bytes(), r0.alt_bytes(0)), (20, b"ATTTT".as_slice(), b"A".as_slice()));
        assert_eq!((r0.gt, r0.phased(), r0.ps(), r0.pl()), ([GenotypeAllele::allele(1), GenotypeAllele::REF], true, Some(100), [50, 0, 80, 180, 190, 900].as_slice()));
        assert_eq!((r1.pos, r1.ref_bytes(), r1.alt_bytes(0)), (25, b"T".as_slice(), b"C".as_slice()));
        assert_eq!((r1.gt, r1.phased(), r1.ps(), r1.pl()), (HET, true, Some(100), [60, 0, 70, 190, 180, 900].as_slice()));

        // RefCall vs called indel keeps called indel.
        let mut refcall = make_var(20, "A", &["C"], HOM_REF, false, &[0, 30, 300, 30, 60, 600]);
        refcall.filter = FilterStatus::RefCall;
        let del = make_var(20, "ATTTT", &["A"], HET, false, STD_PL);
        let mut vars = vec![refcall, del.clone()];
        reconcile_same_pos_variants(&mut vars, &mut Vec::new(), None, 0, 1, 80);
        assert_eq!((vars.len(), vars[0].ref_bytes(), vars[0].alt_bytes(0)), (1, b"ATTTT".as_slice(), b"A".as_slice()));

        // Called SNP + called shifted indel -> 1/2 multiallelic.
        let mut vars2 = vec![make_var(20, "A", &["G"], HET, false, STD_PL), del.clone()];
        reconcile_same_pos_variants(&mut vars2, &mut Vec::new(), None, 0, 1, 80);
        assert_eq!((vars2.len(), vars2[0].ref_bytes(), vars2[0].alt_count()), (1, b"ATTTT".as_slice(), 2));
        assert!(vars2[0].iter_alts().any(|a| a == b"GTTTT"));
        assert!(vars2[0].iter_alts().any(|a| a == b"A"));
        assert_eq!(vars2[0].gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]);

        // Disjoint cis-phased collision (1|0 + 1|0, same PS) composes both edits onto hap 0
        // and prunes absorbed component alleles so they cannot leak into INFO/UNCALLED.
        let cis_snp = make_var(20, "A", &["G"], [GenotypeAllele::allele(1), GenotypeAllele::REF], true, STD_PL);
        let mut cis_del = del;
        cis_del.gt = [GenotypeAllele::allele(1), GenotypeAllele::REF];
        cis_del.set_phased(true);
        cis_del.set_ps(Some(100));
        let mut vars_cis = vec![cis_snp, cis_del];
        reconcile_same_pos_variants(&mut vars_cis, &mut Vec::new(), None, 0, 1, 80);
        let cis_rec = &vars_cis[0];
        assert_eq!(cis_rec.alt_count(), 1);
        assert_eq!(
            (cis_rec.ref_bytes(), cis_rec.alt_bytes(0), cis_rec.gt, cis_rec.phased(), cis_rec.ps()),
            (b"ATTTT".as_slice(), b"G".as_slice(), [GenotypeAllele::allele(1), GenotypeAllele::REF], true, Some(100))
        );

        // Partial cis failure (hap 0 disjoint, hap 1 overlapping) truncates orphaned composed allele.
        let part_a = make_var(20, "A", &["G", "C"], [GenotypeAllele::allele(1), GenotypeAllele::allele(2)], true, STD_PL);
        let part_b = make_var(20, "ATTTT", &["A", "TTTTT"], [GenotypeAllele::allele(1), GenotypeAllele::allele(2)], true, STD_PL);
        let mut vars_part = vec![part_a, part_b];
        reconcile_same_pos_variants(&mut vars_part, &mut Vec::new(), None, 0, 1, 80);
        let part_rec = &vars_part[0];
        assert!(!part_rec.phased());
        assert_eq!(part_rec.ps(), None);
        assert_eq!(part_rec.alt_count(), 4);
        assert!(!part_rec.iter_alts().any(|a| a == b"G"));

        // Overlapping cis-phased collision (1|0 + 1|0 at pos 20) falls back to unphased 1/2.
        let ov_a = make_var(20, "A", &["G"], [GenotypeAllele::allele(1), GenotypeAllele::REF], true, STD_PL);
        let ov_b = make_var(20, "A", &["C"], [GenotypeAllele::allele(1), GenotypeAllele::REF], true, STD_PL);
        let mut vars_ov = vec![ov_a, ov_b];
        reconcile_same_pos_variants(&mut vars_ov, &mut Vec::new(), None, 0, 1, 80);
        let ov_rec = &vars_ov[0];
        assert_eq!((ov_rec.gt, ov_rec.phased(), ov_rec.ps()), ([GenotypeAllele::allele(1), GenotypeAllele::allele(2)], false, None));
        assert!(ov_rec.iter_alts().any(|a| a == b"G"));
        assert!(ov_rec.iter_alts().any(|a| a == b"C"));
        Ok(())
    }

    #[test]
    fn test_divergent_split_folds_nontarget_alt_ad_and_ab() -> Result<()> {
        let seq = build_contig_seq(80, &[(20, b"ATTTTT")]);
        let view = ContigFastaView::from_slice("chr1", &seq, 1);

        // 1/2 compound het: DP=30, AD=[0, 15, 15, 0] -> AD=[15, 15, 0] and AB=0.5 at both sites.
        let compound = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            true,
            &[0, 15, 15, 0],
            &[0.5, 0.5, 0.0],
            &[100, 60, 80, 50, 0, 70, 200, 190, 180, 900],
        );
        let NormOutcome::Split(pair) =
            normalize_variant_record(&compound, EffectivePloidy::Diploid, &view, 1)?
        else {
            panic!("expected Split outcome for divergent 1/2");
        };
        let [r0, r1] = *pair;
        assert_eq!(r0.ad(), &[15, 15, 0]);
        assert_eq!(r0.vaf(), &[0.5, 0.0]);
        assert_eq!(r1.ad(), &[15, 15, 0]);
        assert_eq!(r1.vaf(), &[0.5, 0.0]);

        let win_buf = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 19), make_ref_block(26, 80)],
            variants: vec![r0, r1],
            is_pvcf_synthesized: false,
        };
        let cfg = FilterConfig {
            extra_info: ExtraInfoFlags::ALL,
            ..Default::default()
        };
        let recs = genotype_window_with_config(
            &[win_buf],
            1,
            80,
            None,
            None,
            &cfg,
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(recs.len(), 2);
        for rec in &recs {
            let ab = rec.rich_info.ab[0].expect("expected INFO/AB");
            assert!((ab - 0.5).abs() < 1e-6, "expected AB=0.5 at pos {}, got {ab}", rec.site.pos);
        }

        // 3-ALT compound het (1/3 with uncalled ALT_2="TTTA", which normalizes to 24: TT->A):
        // it is an overlapping indel against 20: ATTTT->A and deletes pos=25, so exclude it from
        // AD[0] at both split targets.
        let tri = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TTTA", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(3)],
            false,
            &[2, 14, 1, 13, 0],
            &[14.0 / 30.0, 1.0 / 30.0, 13.0 / 30.0, 0.0],
            &[],
        );
        let NormOutcome::Split(tri_pair) =
            normalize_variant_record(&tri, EffectivePloidy::Diploid, &view, 1)?
        else {
            panic!("expected Split outcome for divergent 1/3");
        };
        assert_eq!(tri_pair[0].ad(), &[15, 14, 0]);
        assert_eq!(tri_pair[1].ad(), &[16, 13, 0]);

        // Companion check with non-deleting uncalled ALT_2="TTTAT" (24: T->A, SNP at 24):
        // fold both non-target concrete ALTs into AD[0] at both pos=20 and pos=25.
        let tri_non_del = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TTTAT", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(3)],
            false,
            &[2, 14, 1, 13, 0],
            &[14.0 / 30.0, 1.0 / 30.0, 13.0 / 30.0, 0.0],
            &[],
        );
        let NormOutcome::Split(tri_non_del_pair) =
            normalize_variant_record(&tri_non_del, EffectivePloidy::Diploid, &view, 1)?
        else {
            panic!("expected Split outcome for non-deleting divergent 1/3");
        };
        assert_eq!(tri_non_del_pair[0].ad(), &[16, 14, 0]);
        assert_eq!(tri_non_del_pair[1].ad(), &[17, 13, 0]);

        // Same-pos uncalled SNP (ALT_2="TTTTA" -> 25: T->A): folds at 20, excluded at 25.
        let same_pos_snp = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TTTTA", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(3)],
            false,
            &[2, 14, 5, 13, 0],
            &[14.0 / 34.0, 5.0 / 34.0, 13.0 / 34.0, 0.0],
            &[],
        );
        let NormOutcome::Split(same_pos_snp_pair) =
            normalize_variant_record(&same_pos_snp, EffectivePloidy::Diploid, &view, 1)?
        else {
            panic!("expected Split outcome for same-pos uncalled SNP");
        };
        assert_eq!(same_pos_snp_pair[0].ad(), &[20, 14, 0]);
        assert_eq!(same_pos_snp_pair[1].ad(), &[16, 13, 0]);

        // Same-pos uncalled stutter deletion (ALT_2="TT" -> 20: ATTT->A): excluded at 20, folds at 25.
        let stutter_del = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TT", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(3)],
            false,
            &[2, 14, 5, 13, 0],
            &[14.0 / 34.0, 5.0 / 34.0, 13.0 / 34.0, 0.0],
            &[],
        );
        let NormOutcome::Split(stutter_del_pair) =
            normalize_variant_record(&stutter_del, EffectivePloidy::Diploid, &view, 1)?
        else {
            panic!("expected Split outcome for same-pos uncalled stutter deletion");
        };
        assert_eq!(stutter_del_pair[0].ad(), &[15, 14, 0]);
        assert_eq!(stutter_del_pair[1].ad(), &[21, 13, 0]);

        // Upstream MNV covering pos=25 (ALT_2="TTTAA" -> 24: TT->AA): folds at 20, excluded at 25.
        let upstream_mnv = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TTTAA", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(3)],
            false,
            &[2, 14, 5, 13, 0],
            &[14.0 / 34.0, 5.0 / 34.0, 13.0 / 34.0, 0.0],
            &[],
        );
        let NormOutcome::Split(upstream_mnv_pair) =
            normalize_variant_record(&upstream_mnv, EffectivePloidy::Diploid, &view, 1)?
        else {
            panic!("expected Split outcome for upstream MNV covering pos=25");
        };
        assert_eq!(upstream_mnv_pair[0].ad(), &[20, 14, 0]);
        assert_eq!(upstream_mnv_pair[1].ad(), &[16, 13, 0]);

        // Saturating u16::MAX overflow protection.
        let sat = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            true,
            &[40_000, 30_000, 30_000, 5],
            &[0.5, 0.5, 0.0],
            &[100, 60, 80, 50, 0, 70, 200, 190, 180, 900],
        );
        let NormOutcome::Split(sat_pair) =
            normalize_variant_record(&sat, EffectivePloidy::Diploid, &view, 1)?
        else {
            panic!("expected Split outcome for saturating AD");
        };
        assert_eq!(sat_pair[0].ad(), &[u16::MAX, 30_000, 5]);
        assert_eq!(sat_pair[1].ad(), &[u16::MAX, 30_000, 5]);
        Ok(())
    }

    #[test]
    fn test_held_already_normalized_slot_preserves_collisions_and_forwards_spanning() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let seq = build_contig_seq(128, &[(20, b"ATTTT"), (58, b"ATTTTTTTTTTTTTT")]);
        let fasta = write_test_fasta(dir.path(), &seq)?;

        // Slot 0 (held, already_normalized=true) carries:
        // - a same-pos 1/2 record at pos 20 that would split to 20 & 24 if re-normalized,
        // - a spanning deletion 50..=80 that must still forward into Slot 1.
        let collision = make_var(
            20,
            "ATTTT",
            &["ATTTG", "A"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            false,
            &[100, 60, 80, 50, 0, 70, 200, 190, 180, 900],
        );
        let span_ref = std::str::from_utf8(&seq[49..80])?;
        let span_alt = std::str::from_utf8(&seq[49..50])?;
        let span_del = make_var(50, span_ref, &[span_alt], HET, false, STD_PL);

        let s0_w0 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 19), make_ref_block(25, 49)],
            variants: vec![collision, span_del.clone()],
            is_pvcf_synthesized: false,
        };
        let s1_w0 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 64)],
            variants: Vec::new(),
            is_pvcf_synthesized: false,
        };
        // Slot 1 (newly ingested, already_normalized=false) holds a raw spanning copy for S0 and
        // a right-anchored repeat deletion at pos 66 for S1 that shifts left to pos 58 in Slot 0.
        let s0_w1 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(81, 128)],
            variants: vec![span_del],
            is_pvcf_synthesized: false,
        };
        let s1_w1 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(65, 65), make_ref_block(71, 128)],
            variants: vec![make_var(66, "TTTTT", &["T"], HET, false, STD_PL)],
            is_pvcf_synthesized: false,
        };

        let specs = [
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 1,
                win_end: 64,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: true,
            is_fetched: true,
            prior_contig_floor: 1,
            },
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 65,
                win_end: 128,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
            },
        ];
        let mut table = vec![vec![s0_w0, s1_w0], vec![s0_w1, s1_w1]];
        normalize_window_table_in_place(&specs, &mut [true, true], &mut table, &fasta, Vec::new())?;

        // Collision at pos 20 stays unsplit.
        let s0_pos20 = table[0][0]
            .variants
            .iter()
            .find(|v| v.pos == 20)
            .expect("expected collision record at pos 20");
        assert_eq!(s0_pos20.alt_count(), 2);
        assert!(table[0][0].variants.iter().all(|v| v.pos != 24));

        // Spanning deletion 50..=80 forwarded into Slot 1.
        assert!(table[1][0].variants.iter().any(|v| v.pos == 50 && v.end_pos() == 80));

        // S1 deletion shifted left from 66 -> 58 into Slot 0 and removed from Slot 1.
        assert!(
            table[0][1]
                .variants
                .iter()
                .any(|v| v.pos == 58 && v.ref_bytes() == b"ATTTT" && v.alt_bytes(0) == b"A")
        );
        assert!(table[1][1].variants.is_empty());
        Ok(())
    }

    #[test]
    fn test_left_shifted_spanning_deletion_retained_in_origin_window() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let mut poly_t = vec![b'A'];
        poly_t.extend(std::iter::repeat_n(b'T', 50)); // 58=A, 59..=108=T
        let seq = build_contig_seq(160, &[(58, &poly_t)]);
        let fasta = write_test_fasta(dir.path(), &seq)?;

        let del_ref = std::str::from_utf8(&seq[65..100])?; // 66..=100 (35 bp)
        let s0_w0 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 64)],
            variants: Vec::new(),
            is_pvcf_synthesized: false,
        };
        let s1_w0 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 64)],
            variants: Vec::new(),
            is_pvcf_synthesized: false,
        };
        let s0_w1 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(65, 65), make_ref_block(101, 128)],
            variants: vec![make_var(66, del_ref, &["T"], HET, false, STD_PL)],
            is_pvcf_synthesized: false,
        };
        let s1_w1 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(65, 74), make_ref_block(76, 128)],
            variants: vec![make_var(75, "T", &["C"], HET, false, STD_PL)],
            is_pvcf_synthesized: false,
        };
        let specs = [
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 1,
                win_end: 64,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
            },
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 65,
                win_end: 128,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
            },
        ];
        let mut table = vec![vec![s0_w0, s1_w0], vec![s0_w1, s1_w1]];
        normalize_window_table_in_place(&specs, &mut [false, true], &mut table, &fasta, Vec::new())?;

        assert_eq!(table[0][0].variants.len(), 1);
        assert_eq!((table[0][0].variants[0].pos, table[0][0].variants[0].end_pos()), (58, 92));
        assert_eq!(table[1][0].variants.len(), 1);
        assert_eq!((table[1][0].variants[0].pos, table[1][0].variants[0].end_pos()), (58, 92));

        let recs = genotype_window_with_config(
            &table[1],
            65,
            128,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        let snp_rec = recs.iter().find(|r| r.site.pos == 75).expect("expected SNP at 75");
        assert!(
            snp_rec.site.alt_alleles.iter().any(|a| a.as_slice() == b"*"),
            "expected spanning '*' allele at pos 75"
        );
        assert_eq!(
            snp_rec.sample(0).gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(2)],
            "Sample 0 must be genotyped as 0/* across retained spanning deletion"
        );
        Ok(())
    }

    #[test]
    fn test_window_scaled_fasta_prefetch_covers_large_held_window_and_fallback() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let mut seq = vec![b'T'; 350_000];
        seq[49_999] = b'A'; // pos 50_000 = A (just left of floor 50_001)
        let fasta = write_test_fasta(dir.path(), &seq)?;

        // 1. Continuation held window wider than 100 kb (50_001..=200_000): fetch_start clamps to
        //    min_pos_floor = 50_001 and a 150 kb repeat shift stops at 50_001 with clamped == 1.
        let cont_specs = [
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 50_001,
                win_end: 200_000,
                ploidy_ctx: None,
                is_emitted_contig_continuation: true,
                already_normalized: true,
            is_fetched: true,
            prior_contig_floor: 1,
            },
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 200_001,
                win_end: 350_000,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
            },
        ];
        let mut cont_table = vec![
            vec![PackedWindowBuffer {
                ref_blocks: vec![make_ref_block(50_001, 200_000)],
                variants: Vec::new(),
                is_pvcf_synthesized: false,
            }],
            vec![PackedWindowBuffer {
                ref_blocks: vec![make_ref_block(200_001, 200_004), make_ref_block(200_010, 350_000)],
                variants: vec![make_var(200_005, "TTTTT", &["T"], HET, false, STD_PL)],
                is_pvcf_synthesized: false,
            }],
        ];
        let (clamped, _) = normalize_window_table_in_place(&cont_specs, &mut [false, true], &mut cont_table, &fasta, Vec::new())?;
        assert_eq!(clamped, 1);
        assert_eq!(cont_table[0][0].variants.len(), 1);
        assert_eq!(cont_table[0][0].variants[0].pos, 50_001);
        assert_eq!(cont_table[0][0].variants[0].ref_bytes(), b"TTTTT");
        assert_eq!(cont_table[0][0].variants[0].alt_bytes(0), b"T");
        assert!(cont_table[1][0].variants.is_empty());

        // 2. Non-continuation held window wider than 100 kb (1..=150_000): window-scaled pad_bp
        //    covers the full held window so 150_005 shifts all the way to pos 10 (ATTTT -> A).
        let open_dir = tempfile::tempdir()?;
        seq[49_999] = b'T';
        seq[9] = b'A'; // pos 10 = A (non-continuation anchor)
        let open_fasta = write_test_fasta(open_dir.path(), &seq)?;
        let open_specs = [
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 1,
                win_end: 150_000,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: true,
            is_fetched: true,
            prior_contig_floor: 1,
            },
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 150_001,
                win_end: 300_000,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
            },
        ];
        let mut open_table = vec![
            vec![PackedWindowBuffer {
                ref_blocks: vec![make_ref_block(1, 150_000)],
                variants: Vec::new(),
                is_pvcf_synthesized: false,
            }],
            vec![PackedWindowBuffer {
                ref_blocks: vec![make_ref_block(150_001, 150_004), make_ref_block(150_010, 300_000)],
                variants: vec![make_var(150_005, "TTTTT", &["T"], HET, false, STD_PL)],
                is_pvcf_synthesized: false,
            }],
        ];
        let (open_clamped, _) =
            normalize_window_table_in_place(&open_specs, &mut [false, true], &mut open_table, &open_fasta, Vec::new())?;
        assert_eq!(open_clamped, 0);
        assert_eq!(open_table[0][0].variants.len(), 1);
        assert_eq!(open_table[0][0].variants[0].pos, 10);
        assert_eq!(open_table[0][0].variants[0].ref_bytes(), b"ATTTT");
        assert_eq!(open_table[0][0].variants[0].alt_bytes(0), b"A");
        assert!(open_table[1][0].variants.is_empty());
        Ok(())
    }

    #[test]
    fn test_leftward_fasta_fallback_is_linear_and_large_ref_does_not_thrash() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let mut seq = vec![b'T'; 60_000];
        seq[0] = b'A'; // pos 1 = A anchor
        let fasta = write_test_fasta(dir.path(), &seq)?;

        // 1. 1 bp deletion at pos 55_010 shifting ~55 kb left through a tail-only view (55_001..=60_000).
        let view = ContigFastaView {
            contig_name: "chr1",
            seq: &seq[55_000..],
            seq_start_1based: 55_001,
            contig_len: 60_000,
            fasta_fallback: Some(&fasta),
            fallback_chunk_bp: MIN_FASTA_FALLBACK_CHUNK_BP,
            fallback_fetches: std::sync::atomic::AtomicUsize::new(0),
            fallback_fetched_bp: std::sync::atomic::AtomicU64::new(0),
        };
        assert_aligned(&view, 55_010, "TT", "T", 1, Some((1, "AT", "A")))?;
        let fetched_bp = view.fallback_fetched_bp.load(Ordering::Relaxed);
        assert!(
            fetched_bp <= 100_000,
            "expected linear leftward fallback reads <= 100_000 bp, got {fetched_bp}"
        );

        // 2. Large deletion (|REF| = 6_001 > fallback_chunk_bp = 4_096) shifting 12_000 bp left.
        let mut seq2 = vec![b'T'; 65_000];
        seq2[42_999] = b'A'; // pos 43_000 = A anchor (12_001 bp left of 55_001)
        let fasta2 = write_test_fasta(dir.path(), &seq2)?;
        let view2 = ContigFastaView {
            contig_name: "chr1",
            seq: &seq2[55_000..],
            seq_start_1based: 55_001,
            contig_len: 65_000,
            fasta_fallback: Some(&fasta2),
            fallback_chunk_bp: MIN_FASTA_FALLBACK_CHUNK_BP,
            fallback_fetches: std::sync::atomic::AtomicUsize::new(0),
            fallback_fetched_bp: std::sync::atomic::AtomicU64::new(0),
        };
        let big_ref = "T".repeat(6_001);
        let expected_ref = format!("A{}", "T".repeat(6_000));
        assert_aligned(&view2, 55_001, &big_ref, "T", 1, Some((43_000, &expected_ref, "A")))?;
        let fetches = view2.fallback_fetches.load(Ordering::Relaxed);
        assert!(
            fetches <= 5,
            "expected zero thrashing (<= 5 fetches) for |REF| > fallback_chunk_bp, got {fetches}"
        );
        Ok(())
    }

    #[test]
    fn test_haploid_and_unphased_hom_same_pos_collisions() -> Result<()> {
        // 1. Disjoint haploid calls compose on the sole chromosome with valid haploid PL (len=3).
        let hap_snp = make_var(
            20,
            "A",
            &["G"],
            [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            false,
            &[40, 0, 400],
        );
        let hap_del = make_var(
            20,
            "ATTTT",
            &["A"],
            [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            false,
            &[40, 0, 400],
        );
        let mut hap_vars = vec![hap_snp, hap_del];
        reconcile_same_pos_variants(&mut hap_vars, &mut Vec::new(), None, 0, 1, 80);
        assert_eq!(hap_vars.len(), 1);
        let h = &hap_vars[0];
        assert_eq!(
            (h.ref_bytes(), h.alt_count(), h.alt_bytes(0), h.gt, h.pl().len()),
            (
                b"ATTTT".as_slice(),
                1,
                b"G".as_slice(),
                [GenotypeAllele::allele(1), GenotypeAllele::NONE],
                3
            )
        );

        // 2. Overlapping incompatible haploid calls pick deterministically by (gq, qual, ref_len).
        let mut low = make_var(
            20,
            "A",
            &["G"],
            [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            false,
            &[20, 0, 200],
        );
        low.gq = 20;
        low.qual = 20.0;
        let mut high = make_var(
            20,
            "A",
            &["C"],
            [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            false,
            &[50, 0, 500],
        );
        high.gq = 50;
        high.qual = 50.0;
        let mut fwd = vec![low.clone(), high.clone()];
        let mut rev = vec![high, low];
        reconcile_same_pos_variants(&mut fwd, &mut Vec::new(), None, 0, 1, 80);
        reconcile_same_pos_variants(&mut rev, &mut Vec::new(), None, 0, 1, 80);
        let fwd_called = fwd[0].alt_bytes(fwd[0].gt[0].index().unwrap() - 1);
        let rev_called = rev[0].alt_bytes(rev[0].gt[0].index().unwrap() - 1);
        assert_eq!(fwd_called, b"C");
        assert_eq!(rev_called, b"C");
        assert_eq!(fwd[0].gt[1], GenotypeAllele::NONE);
        assert_eq!(rev[0].gt[1], GenotypeAllele::NONE);

        // 3. Sex-aware homozygous diploid 1/1 calls under EffectivePloidy::Haploid never emit 1/2.
        let mut pcfg = crate::ploidy::PloidyConfig::new();
        pcfg.add_haploid_contigs_str("chrM");
        let pctx = ContigPloidyContext::new("chrM", &[String::from("S1")], &pcfg);
        let sex_snp = make_var(
            20,
            "A",
            &["G"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            false,
            STD_PL,
        );
        let sex_del = make_var(
            20,
            "ATTTT",
            &["A"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            false,
            STD_PL,
        );
        let mut sex_disjoint = vec![sex_snp.clone(), sex_del];
        reconcile_same_pos_variants(&mut sex_disjoint, &mut Vec::new(), Some(&pctx), 0, 1, 80);
        assert_eq!(
            (
                sex_disjoint[0].ref_bytes(),
                sex_disjoint[0].alt_count(),
                sex_disjoint[0].alt_bytes(0),
                sex_disjoint[0].gt
            ),
            (
                b"ATTTT".as_slice(),
                1,
                b"G".as_slice(),
                [GenotypeAllele::allele(1), GenotypeAllele::allele(1)]
            )
        );
        let mut sex_ov_low = sex_snp;
        sex_ov_low.gq = 25;
        let mut sex_ov_high = make_var(
            20,
            "A",
            &["C"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            false,
            STD_PL,
        );
        sex_ov_high.gq = 55;
        let mut sex_ov = vec![sex_ov_low, sex_ov_high];
        reconcile_same_pos_variants(&mut sex_ov, &mut Vec::new(), Some(&pctx), 0, 1, 80);
        assert_eq!(sex_ov[0].gt[0], sex_ov[0].gt[1]);
        assert_eq!(sex_ov[0].alt_bytes(sex_ov[0].gt[0].index().unwrap() - 1), b"C");

        // 4. Unphased homozygous diploid 1/1 + 1/1 -> composed 1/1; 1/1 + 0/1 -> [GTTTT, G] 1/2.
        let hom_snp = make_var(
            20,
            "A",
            &["G"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            false,
            STD_PL,
        );
        let hom_del = make_var(
            20,
            "ATTTT",
            &["A"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            false,
            STD_PL,
        );
        let mut hom_hom = vec![hom_snp.clone(), hom_del];
        reconcile_same_pos_variants(&mut hom_hom, &mut Vec::new(), None, 0, 1, 80);
        assert_eq!(
            (
                hom_hom[0].ref_bytes(),
                hom_hom[0].alt_count(),
                hom_hom[0].alt_bytes(0),
                hom_hom[0].gt,
                hom_hom[0].phased(),
                hom_hom[0].ps()
            ),
            (
                b"ATTTT".as_slice(),
                1,
                b"G".as_slice(),
                [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                false,
                None
            )
        );

        let het_del = make_var(20, "ATTTT", &["A"], HET, false, STD_PL);
        let mut hom_het = vec![hom_snp, het_del];
        reconcile_same_pos_variants(&mut hom_het, &mut Vec::new(), None, 0, 1, 80);
        let hh = &hom_het[0];
        assert_eq!((hh.ref_bytes(), hh.phased(), hh.ps()), (b"ATTTT".as_slice(), false, None));
        assert_eq!(hh.gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]);
        assert!(hh.iter_alts().any(|a| a == b"GTTTT"));
        assert!(hh.iter_alts().any(|a| a == b"G"));
        assert!(!hh.iter_alts().any(|a| a == b"A"));
        Ok(())
    }

    #[test]
    fn test_cross_batch_right_migration_and_cross_window_spanning_collision() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let seq = build_contig_seq(128, &[(60, b"ATTTTTTTTTTT"), (64, b"AT")]);
        let fasta = write_test_fasta(dir.path(), &seq)?;

        // 1. Cross-batch rightward prefix trim: Batch 1 (1..=64) trims 64: AT>AC -> 65: T>C.
        let b1_specs = [NormWindowSpec {
            contig_id: 0,
            contig_name: "chr1",
            win_start: 1,
            win_end: 64,
            ploidy_ctx: None,
            is_emitted_contig_continuation: false,
            already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
        }];
        let mut b1_table = vec![vec![PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 63)],
            variants: vec![make_var(64, "AT", &["AC"], HET, false, STD_PL)],
            is_pvcf_synthesized: false,
        }]];
        let mut b1_has = [true];
        let (clamped1, outbound1) =
            normalize_window_table_in_place(&b1_specs, &mut b1_has, &mut b1_table, &fasta, Vec::new())?;
        assert_eq!(clamped1, 0);
        assert!(!b1_has[0]);
        assert!(b1_table[0][0].variants.is_empty());
        assert!(b1_table[0][0].ref_blocks.iter().any(|rb| rb.start <= 64 && rb.end >= 64));
        assert_eq!(outbound1.len(), 1);
        assert_eq!(
            (outbound1[0].0, outbound1[0].1.pos, outbound1[0].1.ref_bytes(), outbound1[0].1.alt_bytes(0)),
            (0, 65, b"T".as_slice(), b"C".as_slice())
        );

        let b2_specs = [NormWindowSpec {
            contig_id: 0,
            contig_name: "chr1",
            win_start: 65,
            win_end: 128,
            ploidy_ctx: None,
            is_emitted_contig_continuation: true,
            already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
        }];
        let mut b2_table = vec![vec![PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(65, 128)],
            variants: Vec::new(),
            is_pvcf_synthesized: false,
        }]];
        let mut b2_has = [false];
        let (clamped2, outbound2) =
            normalize_window_table_in_place(&b2_specs, &mut b2_has, &mut b2_table, &fasta, outbound1)?;
        assert_eq!(clamped2, 0);
        assert!(outbound2.is_empty());
        assert!(b2_has[0]);
        assert_eq!(b2_table[0][0].variants.len(), 1);
        assert_eq!(b2_table[0][0].variants[0].pos, 65);
        assert!(b2_table[0][0].ref_blocks.iter().all(|rb| !(rb.start <= 65 && rb.end >= 65)));

        // 2. Cross-window spanning collision propagation: 65: TTTTTTT>T (65..=71) shifts left to
        //    60: ATTTTTT>A (60..=66) and collides with 60: A>G (1/1) in 1..=64; both windows must
        //    carry the reconciled spanning record 60: ATTTTTT>G (60..=66).
        let seq_col = build_contig_seq(128, &[(60, b"ATTTTTTTTTTTT")]);
        let fasta_col = write_test_fasta(dir.path(), &seq_col)?;
        let col_specs = [
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 1,
                win_end: 64,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
            },
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 65,
                win_end: 128,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
            is_fetched: true,
            prior_contig_floor: 1,
            },
        ];
        let mut col_table = vec![
            vec![PackedWindowBuffer {
                ref_blocks: vec![make_ref_block(1, 59), make_ref_block(61, 64)],
                variants: vec![make_var(
                    60,
                    "A",
                    &["G"],
                    [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                    false,
                    STD_PL,
                )],
                is_pvcf_synthesized: false,
            }],
            vec![PackedWindowBuffer {
                ref_blocks: vec![make_ref_block(72, 128)],
                variants: vec![make_var(65, "TTTTTTT", &["T"], HET, false, STD_PL)],
                is_pvcf_synthesized: false,
            }],
        ];
        let mut col_has = [true, true];
        normalize_window_table_in_place(&col_specs, &mut col_has, &mut col_table, &fasta_col, Vec::new())?;
        for (slot_idx, slot_label) in [(0, "1..=64"), (1, "65..=128")] {
            assert_eq!(col_table[slot_idx][0].variants.len(), 1, "slot {slot_label}");
            let v = &col_table[slot_idx][0].variants[0];
            assert_eq!(
                (v.pos, v.ref_bytes(), v.end_pos(), v.gt),
                (
                    60,
                    b"ATTTTTT".as_slice(),
                    66,
                    [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]
                ),
                "slot {slot_label} must carry reconciled spanning record"
            );
            assert!(v.iter_alts().any(|a| a == b"GTTTTTT"));
            assert!(v.iter_alts().any(|a| a == b"G"));
        }
        Ok(())
    }

    #[test]
    fn test_pichuan_review_and_context_regressions() -> Result<()> {
        let dir = tempfile::tempdir()?;

        // 1. Degenerate REF == ALT (len >= 2) exits immediately without leftward scan or fallback I/O.
        let mut seq_deg = vec![b'T'; 60_000];
        seq_deg[49_999] = b'G';
        let fasta_deg = write_test_fasta(dir.path(), &seq_deg)?;
        let view_deg = ContigFastaView {
            contig_name: "chr1",
            seq: &seq_deg[49_999..],
            seq_start_1based: 50_000,
            contig_len: 60_000,
            fasta_fallback: Some(&fasta_deg),
            fallback_chunk_bp: MIN_FASTA_FALLBACK_CHUNK_BP,
            fallback_fetches: std::sync::atomic::AtomicUsize::new(0),
            fallback_fetched_bp: std::sync::atomic::AtomicU64::new(0),
        };
        let mut deg_clamped = false;
        let deg_out = left_align_and_trim_alleles_inner(
            &view_deg,
            50_000,
            b"GT",
            &[b"GT".as_slice()],
            10,
            Some(&mut deg_clamped),
        )?;
        assert!(deg_out.is_none());
        assert!(!deg_clamped);
        assert_eq!(view_deg.fallback_fetches.load(Ordering::Relaxed), 0);

        // Mixed multiallelic records containing a degenerate ALT == REF never split into REF == ALT
        // and fold dropped ALT == REF read depth / PL into REF upfront.
        let seq_ov = build_contig_seq(80, &[(20, b"ATTTTT")]);
        let view_ov = ContigFastaView::from_slice("chr1", &seq_ov, 1);
        let mix1 = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TTTTT"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            false,
            &[0, 15, 15, 0],
            &[0.5, 0.5, 0.0],
            &[100, 60, 80, 50, 0, 70, 200, 190, 180, 900],
        );
        let NormOutcome::Single(m1) =
            normalize_variant_record(&mix1, EffectivePloidy::Diploid, &view_ov, 1)?
        else {
            panic!("expected Single outcome for mixed ALT == REF record");
        };
        assert_eq!(
            (m1.pos, m1.ref_bytes(), m1.alt_count(), m1.alt_bytes(0), m1.gt),
            (
                20,
                b"ATTTT".as_slice(),
                1,
                b"A".as_slice(),
                [GenotypeAllele::allele(1), GenotypeAllele::REF]
            )
        );
        assert_eq!(m1.ad(), &[15, 15, 0]);
        assert_eq!(m1.pl(), &[50, 0, 80, 180, 190, 900]);
        let mix1_buf = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 19), make_ref_block(25, 80)],
            variants: vec![m1],
            is_pvcf_synthesized: false,
        };
        let mix1_recs = genotype_window_with_config(
            &[mix1_buf],
            1,
            80,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(mix1_recs.len(), 1);
        assert_eq!(
            mix1_recs[0].sample(0).gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        );
        assert_eq!(mix1_recs[0].sample(0).ad.as_slice(), &[15, 15]);

        let mut mix2_pl = vec![100u16; diploid_pl_count(5)];
        mix2_pl[diploid_pl_index(1, 2)] = 0;
        let mix2 = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TTTTT", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            false,
            &[0, 15, 15, 0, 0],
            &[0.5, 0.5, 0.0, 0.0],
            &mix2_pl,
        );
        let NormOutcome::Single(m2) =
            normalize_variant_record(&mix2, EffectivePloidy::Diploid, &view_ov, 1)?
        else {
            panic!("expected Single outcome for blocked mixed ALT == REF record");
        };
        assert_eq!(
            (m2.pos, m2.ref_bytes(), m2.alt_count(), m2.alt_bytes(0), m2.gt),
            (
                20,
                b"ATTTT".as_slice(),
                1,
                b"A".as_slice(),
                [GenotypeAllele::allele(1), GenotypeAllele::REF]
            )
        );
        assert_eq!(m2.ad(), &[15, 15, 0]);
        assert_eq!(m2.pl()[diploid_pl_index(0, 1)], 0);

        let mix3 = make_var_ad_vaf(
            20,
            "A",
            &["C", "A"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            false,
            &[0, 15, 15, 0],
            &[0.5, 0.5, 0.0],
            &[],
        );
        let NormOutcome::Single(m3) =
            normalize_variant_record(&mix3, EffectivePloidy::Diploid, &view_ov, 1)?
        else {
            panic!("expected Single outcome for non-shifting ALT == REF record");
        };
        assert_eq!(
            (m3.pos, m3.ref_bytes(), m3.alt_count(), m3.alt_bytes(0), m3.gt),
            (
                20,
                b"A".as_slice(),
                1,
                b"C".as_slice(),
                [GenotypeAllele::allele(1), GenotypeAllele::REF]
            )
        );
        assert_eq!(m3.ad(), &[15, 15, 0]);

        // 2. Saturated PL = u16::MAX (65535) is preserved on divergent 1/2 splits and spanning projection.
        let mut all_sat = [u16::MAX, u16::MAX];
        subtract_min_pl(&mut all_sat);
        assert_eq!(all_sat, [0, 0]);
        let sat_pl_var = make_var(
            21,
            "TTTTT",
            &["T", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            true,
            &[500, 500, u16::MAX, 500, 0, 500, 900, 900, 900, 900],
        );
        let NormOutcome::Split(sat_pair) =
            normalize_variant_record(&sat_pl_var, EffectivePloidy::Diploid, &view_ov, 1)?
        else {
            panic!("expected Split outcome for saturated PL 1/2");
        };
        assert_eq!(sat_pair[0].pl(), &[500, 0, u16::MAX, 900, 900, 900]);
        let span_sat = make_var(
            20,
            "ATTTT",
            &["A", "GTTTT"],
            HET,
            false,
            &[500, 0, u16::MAX, 500, 500, 500, 900, 900, 900, 900],
        );
        let mut re_pl = vec![40, 0, 60, 200, 210, 900];
        crate::pl::reproject_compound_het_spanning_pl(&span_sat, 23, 3, 2, &mut re_pl);
        assert_eq!(re_pl[diploid_pl_index(2, 2)], i16::MAX as u16);

        // 3. Overlapping divergent 1/2 split skips folding deleting sibling reads into AD[0],
        //    including when overlap exists only after left-alignment; same-pos merges conserve DP.
        let ov_split = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "TTCTT"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            false,
            &[0, 15, 15, 0],
            &[0.5, 0.5, 0.0],
            &[100, 60, 80, 50, 0, 70, 200, 190, 180, 900],
        );
        let NormOutcome::Split(ov_pair) =
            normalize_variant_record(&ov_split, EffectivePloidy::Diploid, &view_ov, 1)?
        else {
            panic!("expected Split outcome for overlapping 1/2");
        };
        assert_eq!((ov_pair[0].pos, ov_pair[0].ad()), (20, [15, 15, 0].as_slice()));
        assert_eq!((ov_pair[1].pos, ov_pair[1].ad()), (23, [0, 15, 0].as_slice()));
        let ov_buf = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 19), make_ref_block(26, 80)],
            variants: vec![ov_pair[0].clone(), ov_pair[1].clone()],
            is_pvcf_synthesized: false,
        };
        let ov_recs = genotype_window_with_config(
            &[ov_buf],
            1,
            80,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        let site23 = ov_recs.iter().find(|r| r.site.pos == 23).expect("expected site at 23");
        assert_eq!(site23.sample(0).ad.as_slice(), &[0, 15, 15]);

        let post_ov = make_var_ad_vaf(
            21,
            "TTTTT",
            &["T", "CTTTT"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            false,
            &[0, 15, 15, 0],
            &[0.5, 0.5, 0.0],
            &[100, 60, 80, 50, 0, 70, 200, 190, 180, 900],
        );
        let NormOutcome::Split(post_pair) =
            normalize_variant_record(&post_ov, EffectivePloidy::Diploid, &view_ov, 1)?
        else {
            panic!("expected Split outcome for post-alignment overlapping 1/2");
        };
        assert_eq!((post_pair[1].pos, post_pair[1].ad()), (21, [0, 15, 0].as_slice()));

        let trans_a = make_var_ad_vaf(
            20,
            "A",
            &["G"],
            [GenotypeAllele::allele(1), GenotypeAllele::REF],
            true,
            &[15, 15, 0],
            &[0.5, 0.0],
            STD_PL,
        );
        let trans_b = make_var_ad_vaf(
            20,
            "ATTTT",
            &["A"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            true,
            &[15, 15, 0],
            &[0.5, 0.0],
            STD_PL,
        );
        let mut trans = vec![trans_a, trans_b];
        reconcile_same_pos_variants(&mut trans, &mut Vec::new(), None, 0, 1, 80);
        assert_eq!(trans[0].ad(), &[0, 15, 15, 0]);

        let hom_a = make_var_ad_vaf(
            20,
            "A",
            &["G"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            false,
            &[0, 30, 0],
            &[1.0, 0.0],
            STD_PL,
        );
        let het_b = make_var_ad_vaf(
            20,
            "ATTTT",
            &["A"],
            HET,
            false,
            &[15, 15, 0],
            &[0.5, 0.0],
            STD_PL,
        );
        let mut hom_het = vec![hom_a, het_b];
        reconcile_same_pos_variants(&mut hom_het, &mut Vec::new(), None, 0, 1, 80);
        assert_eq!(hom_het[0].ad(), &[0, 15, 15, 0]);

        // 4. Unfetched leading slot breaks run so upstream spanning deletion into Slot 1 is preserved.
        let uf_dir = tempfile::tempdir()?;
        let seq_uf = build_contig_seq(220, &[]);
        let fasta_uf = write_test_fasta(uf_dir.path(), &seq_uf)?;
        let del_ref_u = std::str::from_utf8(&seq_uf[94..105])?;
        let del_alt_u = std::str::from_utf8(&seq_uf[94..95])?;
        let ref_103 = std::str::from_utf8(&seq_uf[102..103])?;
        let alt_103 = if seq_uf[102] == b'A' { "C" } else { "A" };
        let uf_specs = [
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 1,
                win_end: 100,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
                is_fetched: false,
                prior_contig_floor: 1,
            },
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 101,
                win_end: 200,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
                is_fetched: true,
                prior_contig_floor: 1,
            },
        ];
        let mut uf_table = vec![
            vec![
                PackedWindowBuffer {
                    ref_blocks: vec![make_ref_block(1, 94)],
                    variants: vec![make_var(
                        95,
                        del_ref_u,
                        &[del_alt_u],
                        [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                        false,
                        STD_PL,
                    )],
                    is_pvcf_synthesized: false,
                },
                PackedWindowBuffer {
                    ref_blocks: vec![make_ref_block(1, 100)],
                    variants: Vec::new(),
                    is_pvcf_synthesized: false,
                },
            ],
            vec![
                PackedWindowBuffer {
                    ref_blocks: vec![make_ref_block(106, 200)],
                    variants: vec![make_var(
                        95,
                        del_ref_u,
                        &[del_alt_u],
                        [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                        false,
                        STD_PL,
                    )],
                    is_pvcf_synthesized: false,
                },
                PackedWindowBuffer {
                    ref_blocks: vec![make_ref_block(101, 102), make_ref_block(104, 200)],
                    variants: vec![make_var(103, ref_103, &[alt_103], HET, false, STD_PL)],
                    is_pvcf_synthesized: false,
                },
            ],
        ];
        let mut uf_has = [true, true];
        normalize_window_table_in_place(&uf_specs, &mut uf_has, &mut uf_table, &fasta_uf, Vec::new())?;
        assert!(!uf_has[0]);
        assert!(uf_table[0][0].is_empty());
        let uf_recs = genotype_window_with_config(
            &uf_table[1],
            101,
            200,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        let site103 = uf_recs.iter().find(|r| r.site.pos == 103).expect("expected site at 103");
        assert_eq!(site103.sample(0).gt, [GenotypeAllele::allele(2), GenotypeAllele::allele(2)]);

        // 5a. Post-reconciliation Stage 1 spanning migration propagates merged 1/2 (not stale 1/1).
        let p3_dir = tempfile::tempdir()?;
        let mut poly30 = vec![b'A'];
        poly30.extend(std::iter::repeat_n(b'T', 30)); // 50=A, 51..=80=T
        let seq30 = build_contig_seq(128, &[(50, &poly30)]);
        let fasta30 = write_test_fasta(p3_dir.path(), &seq30)?;
        let del_long_ref = std::str::from_utf8(&seq30[49..80])?;
        let p3_specs = [
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 1,
                win_end: 64,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
                is_fetched: true,
                prior_contig_floor: 1,
            },
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 65,
                win_end: 128,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
                is_fetched: true,
                prior_contig_floor: 1,
            },
        ];
        let mut p3_table = vec![
            vec![
                PackedWindowBuffer {
                    ref_blocks: vec![make_ref_block(1, 49)],
                    variants: vec![
                        make_var(
                            50,
                            del_long_ref,
                            &["A"],
                            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                            false,
                            STD_PL,
                        ),
                        make_var(55, "TTTTT", &["T"], HET, false, STD_PL),
                    ],
                    is_pvcf_synthesized: false,
                },
                PackedWindowBuffer {
                    ref_blocks: vec![make_ref_block(1, 64)],
                    variants: Vec::new(),
                    is_pvcf_synthesized: false,
                },
            ],
            vec![
                PackedWindowBuffer {
                    ref_blocks: vec![make_ref_block(81, 128)],
                    variants: vec![make_var(
                        50,
                        del_long_ref,
                        &["A"],
                        [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                        false,
                        STD_PL,
                    )],
                    is_pvcf_synthesized: false,
                },
                PackedWindowBuffer {
                    ref_blocks: vec![make_ref_block(65, 67), make_ref_block(69, 128)],
                    variants: vec![make_var(68, "T", &["C"], HET, false, STD_PL)],
                    is_pvcf_synthesized: false,
                },
            ],
        ];
        let mut p3_has = [true, true];
        normalize_window_table_in_place(&p3_specs, &mut p3_has, &mut p3_table, &fasta30, Vec::new())?;
        let p3_recs = genotype_window_with_config(
            &p3_table[1],
            65,
            128,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        let site68 = p3_recs.iter().find(|r| r.site.pos == 68).expect("expected site at 68");
        assert_eq!(site68.sample(0).gt, [GenotypeAllele::REF, GenotypeAllele::allele(2)]);

        // 5b. is_run_start spanning shift left of run start migrates downstream once (no self-collision).
        let cb_dir = tempfile::tempdir()?;
        let mut poly_b = vec![b'A'];
        poly_b.extend(std::iter::repeat_n(b'T', 85)); // 60=A, 61..=145=T
        let seq_b = build_contig_seq(200, &[(60, &poly_b)]);
        let fasta_b = write_test_fasta(cb_dir.path(), &seq_b)?;
        let shift_ref = std::str::from_utf8(&seq_b[65..140])?; // 66..=140 -> shifts to 60..=134
        let cb_specs = [
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 65,
                win_end: 128,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
                is_fetched: true,
                prior_contig_floor: 1,
            },
            NormWindowSpec {
                contig_id: 0,
                contig_name: "chr1",
                win_start: 129,
                win_end: 192,
                ploidy_ctx: None,
                is_emitted_contig_continuation: false,
                already_normalized: false,
                is_fetched: true,
                prior_contig_floor: 1,
            },
        ];
        let mut cb_table = vec![
            vec![PackedWindowBuffer {
                ref_blocks: vec![make_ref_block(65, 65)],
                variants: vec![make_var(66, shift_ref, &["T"], HET, false, STD_PL)],
                is_pvcf_synthesized: false,
            }],
            vec![PackedWindowBuffer {
                ref_blocks: vec![make_ref_block(141, 192)],
                variants: vec![make_var(66, shift_ref, &["T"], HET, false, STD_PL)],
                is_pvcf_synthesized: false,
            }],
        ];
        let mut cb_has = [true, true];
        normalize_window_table_in_place(&cb_specs, &mut cb_has, &mut cb_table, &fasta_b, Vec::new())?;
        assert_eq!(cb_table[1][0].variants.len(), 1);
        assert_eq!(cb_table[1][0].variants[0].pos, 60);
        assert_eq!(cb_table[1][0].variants[0].pl(), STD_PL);
        Ok(())
    }
}
