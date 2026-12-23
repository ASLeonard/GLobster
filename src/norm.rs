use std::path::Path;

use anyhow::{Result, bail};
use rayon::prelude::*;
use smallvec::SmallVec;

use crate::export::IndexedFasta;
use crate::index::{ContigInfo, TargetInterval};
use crate::pl::{
    aggregate_ref_blocks, diploid_pl_count, diploid_pl_index, haploid_pl_count,
    variant_to_ref_block,
};
use crate::ploidy::{ContigPloidyContext, EffectivePloidy};
use crate::schema::{
    AlleleBytes, FilterStatus, GenotypeAllele, PackedWindowBuffer, RefBlock, VariantRecord,
};
use crate::unifier::is_local_allele_called;

/// Pre-fetch padding (in bp) added around each contiguous batch span on a contig.
const FASTA_BATCH_PAD_BP: u32 = 100_000;
/// Fallback chunk size (in bp) when an extreme repeat shifts past the pre-fetched padding.
const FASTA_FALLBACK_CHUNK_BP: u32 = 100_000;
/// Minimum rightward padding (in bp) when widening dirty intervals for `--pVCF` + `--fasta`.
const DIRTY_RIGHT_PAD_MIN_BP: u32 = 512;
/// Maximum repeat unit period scanned when extending dirty intervals across tandem repeats.
const DIRTY_REPEAT_MAX_PERIOD: usize = 16;

/// Opens an indexed FASTA file and validates every active contig exists with matching length.
pub fn open_and_validate_fasta(
    fasta_path: &Path,
    active_contigs: &[ContigInfo],
) -> Result<IndexedFasta> {
    let fasta = IndexedFasta::open(fasta_path)?;
    for contig in active_contigs {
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
        }
    }

    #[inline]
    fn base_at(
        &self,
        pos_1based: u32,
        min_pos_floor: u32,
        fallback_buf: &mut Option<(u32, Vec<u8>)>,
    ) -> Result<u8> {
        if pos_1based >= self.seq_start_1based {
            let off = (pos_1based - self.seq_start_1based) as usize;
            if off < self.seq.len() {
                return Ok(self.seq[off]);
            }
        }
        if let Some((fb_start, fb_seq)) = fallback_buf.as_ref()
            && pos_1based >= *fb_start
        {
            let off = (pos_1based - *fb_start) as usize;
            if off < fb_seq.len() {
                return Ok(fb_seq[off]);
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
        let fetch_start = if pos_1based < self.seq_start_1based {
            pos_1based
                .saturating_sub(FASTA_FALLBACK_CHUNK_BP)
                .max(min_pos_floor.max(1))
        } else {
            pos_1based
        };
        let fetch_end = if pos_1based < self.seq_start_1based {
            self.seq_start_1based.saturating_sub(1).max(pos_1based)
        } else {
            pos_1based
                .saturating_add(FASTA_FALLBACK_CHUNK_BP)
                .min(self.contig_len)
        };
        let fetched = fa.fetch_region_upper(self.contig_name, fetch_start, fetch_end)?;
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
fn allele_byte_at(
    view: &ContigFastaView<'_>,
    cur_pos: u32,
    prepended: usize,
    allele: &[u8],
    offset: usize,
    min_pos_floor: u32,
    fallback_buf: &mut Option<(u32, Vec<u8>)>,
) -> Result<u8> {
    if offset < prepended {
        view.base_at(cur_pos + offset as u32, min_pos_floor, fallback_buf)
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
pub type NormalizedAlleles = (u32, AlleleBytes, SmallVec<[AlleleBytes; 1]>);

/// Left-aligns and parsimony-trims `(pos, ref_allele, alt_alleles)` using the Tan et al. (2015)
/// algorithm (`bcftools norm -f`), with `min_pos_floor = 1`.
///
/// Returns `Ok(None)` when the record is unchanged or safely skipped (pure SNV, symbolic/breakend
/// allele, or ambiguous `N`/IUPAC mismatch). Returns `Err` on a concrete `A/C/G/T` mismatch against
/// the reference FASTA.
pub fn left_align_and_trim_alleles(
    fasta_view: &ContigFastaView<'_>,
    pos: u32,
    ref_allele: &[u8],
    alt_alleles: &[AlleleBytes],
) -> Result<Option<NormalizedAlleles>> {
    left_align_and_trim_alleles_with_floor(fasta_view, pos, ref_allele, alt_alleles, 1)
}

/// Left-aligns and parsimony-trims `(pos, ref_allele, alt_alleles)` without shifting left past
/// `min_pos_floor` (1-based inclusive).
pub fn left_align_and_trim_alleles_with_floor(
    fasta_view: &ContigFastaView<'_>,
    pos: u32,
    ref_allele: &[u8],
    alt_alleles: &[AlleleBytes],
    min_pos_floor: u32,
) -> Result<Option<NormalizedAlleles>> {
    if pos == 0 || ref_allele.is_empty() || alt_alleles.is_empty() {
        return Ok(None);
    }
    if ref_allele.len() == 1 && alt_alleles.iter().all(|a| a.len() == 1) {
        return Ok(None);
    }
    if alt_alleles.iter().any(|a| is_symbolic_or_breakend(a)) {
        return Ok(None);
    }
    let Some(ref_end) = pos.checked_add((ref_allele.len() - 1) as u32) else {
        return Ok(None);
    };
    if ref_end > fasta_view.contig_len {
        return Ok(None);
    }

    let floor = min_pos_floor.max(1);
    let mut fallback_buf: Option<(u32, Vec<u8>)> = None;

    // Validate REF bases against FASTA.
    let mut has_mismatch = false;
    let mut concrete_mismatch = false;
    for (i, &raw_r) in ref_allele.iter().enumerate() {
        let r = raw_r.to_ascii_uppercase();
        let f = fasta_view.base_at(pos + i as u32, floor, &mut fallback_buf)?;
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
            fa_ref.push(
                fasta_view.base_at(pos + i as u32, floor, &mut fallback_buf)? as char,
            );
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

    let mut cur_pos = pos;
    let mut prepended = 0usize;
    let mut right_trimmed = 0usize;
    let mut min_len = ref_allele.len();
    for alt in alt_alleles {
        min_len = min_len.min(alt.len());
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
            &mut fallback_buf,
        )?;
        let mut all_match = true;
        for alt in alt_alleles {
            let alt_len = prepended + alt.len() - right_trimmed;
            let last_alt = allele_byte_at(
                fasta_view,
                cur_pos,
                prepended,
                alt,
                alt_len - 1,
                floor,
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
            &mut fallback_buf,
        )?;
        let mut all_match = true;
        for alt in alt_alleles {
            let first_alt = allele_byte_at(
                fasta_view,
                cur_pos,
                prepended,
                alt,
                left_trim,
                floor,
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
        let mut out = AlleleBytes::with_capacity(out_len);
        for k in left_trim..total_len {
            out.push(allele_byte_at(
                fasta_view, cur_pos, prepended, allele, k, floor, fb,
            )?);
        }
        Ok(out)
    };

    let new_ref = materialize(ref_allele, &mut fallback_buf)?;
    let mut new_alts = SmallVec::with_capacity(alt_alleles.len());
    for alt in alt_alleles {
        new_alts.push(materialize(alt, &mut fallback_buf)?);
    }
    Ok(Some((final_pos, new_ref, new_alts)))
}

/// Subsets a `VariantRecord`'s concrete `alt_alleles` using `keep_mask`, remapping `gt`, `ad`,
/// `vaf`, and exact `Number=G` `pl` submatrix over `[REF, kept_ALTs..., <*>]`.
fn subset_variant_record_alts(raw_var: &VariantRecord, keep_mask: &[bool]) -> VariantRecord {
    let m = raw_var.alt_alleles.len();
    debug_assert_eq!(keep_mask.len(), m);
    let mut out = raw_var.clone();
    out.alt_alleles.clear();

    let mut old_to_new: SmallVec<[u16; 8]> = SmallVec::with_capacity(m + 2);
    old_to_new.push(0); // REF -> 0
    let mut kept_old_indices: SmallVec<[usize; 8]> = SmallVec::with_capacity(m + 2);
    kept_old_indices.push(0);

    let mut next_new = 1u16;
    for (j, &keep) in keep_mask.iter().enumerate() {
        if keep {
            out.alt_alleles.push(raw_var.alt_alleles[j].clone());
            old_to_new.push(next_new);
            kept_old_indices.push(j + 1);
            next_new += 1;
        } else {
            old_to_new.push(u16::MAX);
        }
    }
    let old_star = m + 1;
    let new_star = next_new;
    old_to_new.push(new_star);
    kept_old_indices.push(old_star);

    // Remap GT.
    for slot in &mut out.gt {
        if let Some(idx) = slot.index() {
            if idx < old_to_new.len() && old_to_new[idx] != u16::MAX {
                *slot = GenotypeAllele::allele(old_to_new[idx]);
            } else {
                *slot = GenotypeAllele::MISSING;
            }
        }
    }

    // Subset AD: `[ref, alt_0..alt_{m-1}, optional_<*>]`.
    out.ad.clear();
    if raw_var.ad.len() > m {
        out.ad.push(raw_var.ad[0]);
        for (j, &keep) in keep_mask.iter().enumerate() {
            if keep {
                out.ad.push(raw_var.ad[j + 1]);
            }
        }
        if raw_var.ad.len() >= m + 2 {
            out.ad.push(raw_var.ad[m + 1]);
        }
    }

    // Subset VAF: `[alt_0..alt_{m-1}, optional_<*>]`.
    out.vaf.clear();
    if raw_var.vaf.len() >= m {
        for (j, &keep) in keep_mask.iter().enumerate() {
            if keep {
                out.vaf.push(raw_var.vaf[j]);
            }
        }
        if raw_var.vaf.len() > m {
            out.vaf.push(raw_var.vaf[m]);
        }
    }

    // Subset PL to `[REF, kept_ALTs..., <*>]`.
    out.pl.clear();
    let old_total = raw_var.total_gvcf_alleles();
    if raw_var.is_haploid() {
        if raw_var.pl.len() >= haploid_pl_count(old_total) {
            let mut min_pl = u16::MAX;
            for &oi in &kept_old_indices {
                let p = raw_var.pl[oi];
                min_pl = min_pl.min(p);
                out.pl.push(p);
            }
            if min_pl > 0 && min_pl != u16::MAX {
                for p in &mut out.pl {
                    *p -= min_pl;
                }
            }
        }
    } else if raw_var.pl.len() >= diploid_pl_count(old_total) {
        let k_all = kept_old_indices.len();
        out.pl.reserve(diploid_pl_count(k_all));
        let mut min_pl = u16::MAX;
        for nb in 0..k_all {
            let ob = kept_old_indices[nb];
            for &oa in &kept_old_indices[..=nb] {
                let p = raw_var.pl[diploid_pl_index(oa, ob)];
                min_pl = min_pl.min(p);
                out.pl.push(p);
            }
        }
        if min_pl > 0 && min_pl != u16::MAX {
            for p in &mut out.pl {
                *p -= min_pl;
            }
        }
    }

    out
}

/// Builds a biallelic `[REF, ALT_k, <*>]` diploid `VariantRecord` from a compound-het multiallelic
/// record by min-marginalizing `PL` over all non-`k` concrete alleles into `REF`.
fn build_split_biallelic_record(
    raw_var: &VariantRecord,
    alt_idx: usize,
    new_pos: u32,
    new_ref: AlleleBytes,
    new_alt: AlleleBytes,
    gt: [GenotypeAllele; 2],
) -> VariantRecord {
    let m = raw_var.alt_alleles.len();
    let old_star = m + 1;
    let target_local = alt_idx + 1;
    let old_total = raw_var.total_gvcf_alleles();

    let mut out_alts = SmallVec::with_capacity(1);
    out_alts.push(new_alt);

    let mut ad = SmallVec::new();
    if raw_var.ad.len() > m {
        ad.push(raw_var.ad[0]);
        ad.push(raw_var.ad[target_local]);
        if raw_var.ad.len() >= m + 2 {
            ad.push(raw_var.ad[old_star]);
        }
    }

    let mut vaf = SmallVec::new();
    if raw_var.vaf.len() >= m {
        vaf.push(raw_var.vaf[alt_idx]);
        if raw_var.vaf.len() > m {
            vaf.push(raw_var.vaf[m]);
        }
    }

    let mut pl = SmallVec::new();
    if raw_var.pl.len() >= diploid_pl_count(old_total) {
        let mut marg = [u16::MAX; 6];
        let map_allele = |a: usize| -> usize {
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
                let ma = map_allele(oa);
                let dst = diploid_pl_index(ma, mb);
                marg[dst] = marg[dst].min(raw_var.pl[diploid_pl_index(oa, ob)]);
            }
        }
        let min_pl = marg.into_iter().min().unwrap_or(0);
        for p in marg {
            pl.push(if p == u16::MAX {
                0
            } else {
                p.saturating_sub(min_pl)
            });
        }
    }

    VariantRecord {
        pos: new_pos,
        qual: raw_var.qual,
        filter: raw_var.filter,
        ref_allele: new_ref,
        alt_alleles: out_alts,
        gt,
        phased: raw_var.phased,
        gq: raw_var.gq,
        dp: raw_var.dp,
        min_dp: raw_var.min_dp,
        ad,
        vaf,
        pl,
        ps: raw_var.ps,
    }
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
    let m = raw_var.alt_alleles.len();
    if m == 0 {
        return Ok(NormOutcome::Unchanged);
    }

    if m == 1 {
        return match left_align_and_trim_alleles_with_floor(
            fasta_view,
            raw_var.pos,
            &raw_var.ref_allele,
            &raw_var.alt_alleles,
            min_pos_floor,
        )? {
            None => Ok(NormOutcome::Unchanged),
            Some((new_pos, new_ref, new_alts)) => {
                let mut out = raw_var.clone();
                out.pos = new_pos;
                out.ref_allele = new_ref;
                out.alt_alleles = new_alts;
                Ok(NormOutcome::Single(out))
            }
        };
    }

    let mut called_indices: SmallVec<[usize; 2]> = SmallVec::new();
    for j in 0..m {
        if is_local_allele_called(raw_var, j + 1, eff_ploidy) {
            called_indices.push(j);
        }
    }

    if called_indices.is_empty() {
        return match left_align_and_trim_alleles_with_floor(
            fasta_view,
            raw_var.pos,
            &raw_var.ref_allele,
            &raw_var.alt_alleles,
            min_pos_floor,
        )? {
            None => Ok(NormOutcome::Unchanged),
            Some((new_pos, new_ref, new_alts)) => {
                let mut out = raw_var.clone();
                out.pos = new_pos;
                out.ref_allele = new_ref;
                out.alt_alleles = new_alts;
                Ok(NormOutcome::Single(out))
            }
        };
    }

    // Compute individual normalized positions for every concrete ALT.
    let mut indiv_results: SmallVec<[Option<NormalizedAlleles>; 4]> =
        SmallVec::with_capacity(m);
    for j in 0..m {
        let single_slice = std::slice::from_ref(&raw_var.alt_alleles[j]);
        indiv_results.push(left_align_and_trim_alleles_with_floor(
            fasta_view,
            raw_var.pos,
            &raw_var.ref_allele,
            single_slice,
            min_pos_floor,
        )?);
    }
    let indiv_pos = |j: usize| -> u32 {
        indiv_results[j]
            .as_ref()
            .map_or(raw_var.pos, |(p, _, _)| *p)
    };

    let target_pos = indiv_pos(called_indices[0]);
    let all_called_same_pos = called_indices.iter().all(|&j| indiv_pos(j) == target_pos);

    if all_called_same_pos {
        let holistic = left_align_and_trim_alleles_with_floor(
            fasta_view,
            raw_var.pos,
            &raw_var.ref_allele,
            &raw_var.alt_alleles,
            min_pos_floor,
        )?;
        let holistic_pos = holistic.as_ref().map_or(raw_var.pos, |(p, _, _)| *p);
        if holistic_pos == target_pos {
            return match holistic {
                None => Ok(NormOutcome::Unchanged),
                Some((new_pos, new_ref, new_alts)) => {
                    let mut out = raw_var.clone();
                    out.pos = new_pos;
                    out.ref_allele = new_ref;
                    out.alt_alleles = new_alts;
                    Ok(NormOutcome::Single(out))
                }
            };
        }

        // Uncalled concrete ALT(s) blocked left-alignment of called ALT(s): prune blocking ALTs
        // while keeping every uncalled ALT that co-normalizes to `target_pos`.
        let mut keep_mask: SmallVec<[bool; 4]> = SmallVec::with_capacity(m);
        let mut any_dropped = false;
        for j in 0..m {
            let keep = called_indices.contains(&j) || indiv_pos(j) == target_pos;
            if !keep {
                any_dropped = true;
            }
            keep_mask.push(keep);
        }
        if any_dropped {
            let mut subset = subset_variant_record_alts(raw_var, &keep_mask);
            if let Some((new_pos, new_ref, new_alts)) = left_align_and_trim_alleles_with_floor(
                fasta_view,
                subset.pos,
                &subset.ref_allele,
                &subset.alt_alleles,
                min_pos_floor,
            )? {
                subset.pos = new_pos;
                subset.ref_allele = new_ref;
                subset.alt_alleles = new_alts;
            }
            return Ok(NormOutcome::Single(subset));
        }

        return match holistic {
            None => Ok(NormOutcome::Unchanged),
            Some((new_pos, new_ref, new_alts)) => {
                let mut out = raw_var.clone();
                out.pos = new_pos;
                out.ref_allele = new_ref;
                out.alt_alleles = new_alts;
                Ok(NormOutcome::Single(out))
            }
        };
    }

    // Divergent compound-het (`GT=a1/a2` with `indiv_pos(a1 - 1) != indiv_pos(a2 - 1)`): split
    // into two biallelic records preserving phasing and min-marginalized `Number=G` PLs.
    let (alt0_idx, alt1_idx, gt0, gt1) = if !raw_var.is_haploid()
        && let (Some(h0), Some(h1)) = (raw_var.gt[0].index(), raw_var.gt[1].index())
        && h0 >= 1
        && h1 >= 1
        && h0 != h1
    {
        if raw_var.phased {
            (
                h0 - 1,
                h1 - 1,
                [GenotypeAllele::allele(1), GenotypeAllele::REF],
                [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            )
        } else {
            (
                h0 - 1,
                h1 - 1,
                [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            )
        }
    } else {
        (
            called_indices[0],
            called_indices[1],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
        )
    };

    let mut build_one = |idx: usize, gt: [GenotypeAllele; 2]| -> VariantRecord {
        let (np, nr, na) = match indiv_results[idx].take() {
            Some((p, r, mut alts)) => (p, r, alts.pop().unwrap()),
            None => (
                raw_var.pos,
                raw_var.ref_allele.clone(),
                raw_var.alt_alleles[idx].clone(),
            ),
        };
        build_split_biallelic_record(raw_var, idx, np, nr, na, gt)
    };
    let rec0 = build_one(alt0_idx, gt0);
    let rec1 = build_one(alt1_idx, gt1);
    Ok(NormOutcome::Split(Box::new([rec0, rec1])))
}

#[inline]
fn record_has_called_alt(var: &VariantRecord, eff_ploidy: EffectivePloidy) -> bool {
    (0..var.alt_alleles.len()).any(|j| is_local_allele_called(var, j + 1, eff_ploidy))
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
    let suffix = &common_ref[orig_ref_len..];
    let mut out = AlleleBytes::with_capacity(allele.len() + suffix.len());
    out.extend_from_slice(allele);
    out.extend_from_slice(suffix);
    out
}

/// Merges two called `VariantRecord`s at the exact same `pos` into a single compound record.
fn merge_two_called_same_pos(
    a: &VariantRecord,
    b: &VariantRecord,
    eff_ploidy: EffectivePloidy,
) -> VariantRecord {
    let common_ref = if a.ref_allele.len() >= b.ref_allele.len() {
        a.ref_allele.clone()
    } else {
        b.ref_allele.clone()
    };

    let mut merged_alts: SmallVec<[AlleleBytes; 1]> = SmallVec::new();
    let mut push_alt = |orig_ref_len: usize, alt: &[u8]| -> Option<u16> {
        let padded = right_pad_allele(orig_ref_len, alt, &common_ref);
        if padded.as_slice() == common_ref.as_slice() {
            return Some(0);
        }
        if let Some(pos) = merged_alts.iter().position(|x| x == &padded) {
            return Some((pos + 1) as u16);
        }
        if merged_alts.len() >= (u16::MAX as usize - 2) {
            return None;
        }
        merged_alts.push(padded);
        Some(merged_alts.len() as u16)
    };

    let mut a_map: SmallVec<[u16; 4]> = SmallVec::with_capacity(a.alt_alleles.len() + 1);
    a_map.push(0);
    for alt in &a.alt_alleles {
        a_map.push(push_alt(a.ref_allele.len(), alt).unwrap_or(u16::MAX));
    }
    let mut b_map: SmallVec<[u16; 4]> = SmallVec::with_capacity(b.alt_alleles.len() + 1);
    b_map.push(0);
    for alt in &b.alt_alleles {
        b_map.push(push_alt(b.ref_allele.len(), alt).unwrap_or(u16::MAX));
    }

    let collect_called_mapped = |v: &VariantRecord, map: &[u16]| -> SmallVec<[u16; 2]> {
        let mut out = SmallVec::new();
        for (j, _) in v.alt_alleles.iter().enumerate() {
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

    let same_ps = a.phased && b.phased && a.ps.is_some() && a.ps == b.ps;
    let is_haploid = a.is_haploid() && b.is_haploid();
    let (gt, phased, ps) = if is_haploid {
        let first = a_called
            .first()
            .or_else(|| b_called.first())
            .copied()
            .unwrap_or(0);
        ([GenotypeAllele::allele(first), GenotypeAllele::NONE], false, None)
    } else if same_ps {
        let hap_of = |v: &VariantRecord, map: &[u16]| -> (Option<u16>, Option<u16>) {
            let h0 = v
                .gt[0]
                .index()
                .filter(|&i| i >= 1 && i < map.len() && map[i] >= 1 && map[i] != u16::MAX)
                .map(|i| map[i]);
            let h1 = v
                .gt[1]
                .index()
                .filter(|&i| i >= 1 && i < map.len() && map[i] >= 1 && map[i] != u16::MAX)
                .map(|i| map[i]);
            (h0, h1)
        };
        let (a0, a1) = hap_of(a, &a_map);
        let (b0, b1) = hap_of(b, &b_map);
        let h0 = a0.or(b0).unwrap_or(0);
        let h1 = a1.or(b1).unwrap_or(0);
        (
            [GenotypeAllele::allele(h0), GenotypeAllele::allele(h1)],
            true,
            a.ps,
        )
    } else {
        let mut combined: SmallVec<[u16; 2]> = SmallVec::new();
        for x in a_called.into_iter().chain(b_called) {
            if !combined.contains(&x) && combined.len() < 2 {
                combined.push(x);
            }
        }
        let g = match combined.as_slice() {
            [x, y] => {
                let (lo, hi) = if x <= y { (*x, *y) } else { (*y, *x) };
                [GenotypeAllele::allele(lo), GenotypeAllele::allele(hi)]
            }
            [x] => [GenotypeAllele::REF, GenotypeAllele::allele(*x)],
            _ => [GenotypeAllele::REF, GenotypeAllele::REF],
        };
        (g, false, None)
    };

    let m_new = merged_alts.len();
    let total_new = m_new + 2; // REF + concrete ALTs + <*>
    let dp = a.dp.min(b.dp);
    let gq = a.gq.min(b.gq);
    let qual = a.qual.max(b.qual);
    let min_dp = match (a.min_dp, b.min_dp) {
        (Some(x), Some(y)) => Some(x.min(y)),
        (x, y) => x.or(y),
    };
    let filter = if a.filter == FilterStatus::Pass || b.filter == FilterStatus::Pass {
        FilterStatus::Pass
    } else {
        a.filter
    };

    // Combine AD / VAF conservatively when present.
    let mut ad: SmallVec<[u16; 3]> = SmallVec::new();
    let mut vaf: SmallVec<[f32; 2]> = SmallVec::new();
    if a.ad.len() > a.alt_alleles.len() && b.ad.len() > b.alt_alleles.len() {
        ad.resize(total_new, 0);
        ad[0] = a.ad[0].min(b.ad[0]);
        for (j, &mj) in a_map[1..].iter().enumerate() {
            if mj >= 1 && (mj as usize) <= m_new {
                ad[mj as usize] = ad[mj as usize].max(a.ad[j + 1]);
            }
        }
        for (j, &mj) in b_map[1..].iter().enumerate() {
            if mj >= 1 && (mj as usize) <= m_new {
                ad[mj as usize] = ad[mj as usize].max(b.ad[j + 1]);
            }
        }
        let a_star = a.ad.get(a.alt_alleles.len() + 1).copied().unwrap_or(0);
        let b_star = b.ad.get(b.alt_alleles.len() + 1).copied().unwrap_or(0);
        ad[m_new + 1] = a_star.max(b_star);
    }
    if a.vaf.len() >= a.alt_alleles.len() && b.vaf.len() >= b.alt_alleles.len() {
        vaf.resize(m_new + 1, 0.0);
        for (j, &mj) in a_map[1..].iter().enumerate() {
            if mj >= 1 && (mj as usize) <= m_new {
                vaf[mj as usize - 1] = vaf[mj as usize - 1].max(a.vaf[j]);
            }
        }
        for (j, &mj) in b_map[1..].iter().enumerate() {
            if mj >= 1 && (mj as usize) <= m_new {
                vaf[mj as usize - 1] = vaf[mj as usize - 1].max(b.vaf[j]);
            }
        }
        let a_star = a.vaf.get(a.alt_alleles.len()).copied().unwrap_or(0.0);
        let b_star = b.vaf.get(b.alt_alleles.len()).copied().unwrap_or(0.0);
        vaf[m_new] = a_star.max(b_star);
    }

    // Synthesize a valid Number=G PL vector with 0 at the called genotype and conservative penalties.
    let gq_penalty = u16::from(gq).max(1);
    let non_ref_penalty = gq_penalty.saturating_mul(10);
    let mut pl: SmallVec<[u16; 6]> = SmallVec::new();
    if is_haploid {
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

    VariantRecord {
        pos: a.pos,
        qual,
        filter,
        ref_allele: common_ref,
        alt_alleles: merged_alts,
        gt,
        phased,
        gq,
        dp,
        min_dp,
        ad,
        vaf,
        pl,
        ps,
    }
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
                let eff_ploidy = ploidy_ctx.map_or(EffectivePloidy::Diploid, |ctx| {
                    ctx.effective_ploidy_for_sample(sample_idx, pos, span_end, acc.is_haploid() && cand.is_haploid())
                });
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
                                if cand.ref_allele.len() > acc.ref_allele.len()
                                    || (cand.ref_allele.len() == acc.ref_allele.len()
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
    let mut var_spans: SmallVec<[(u32, u32); 16]> = SmallVec::new();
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
    var_spans.sort_unstable();
    let mut coalesced_spans: SmallVec<[(u32, u32); 16]> = SmallVec::with_capacity(var_spans.len());
    for (vs, ve) in var_spans {
        if let Some(last) = coalesced_spans.last_mut()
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
pub fn normalize_window_table_in_place(
    specs: &[NormWindowSpec<'_>],
    slot_has_variants: &mut [bool],
    table: &mut [Vec<PackedWindowBuffer>],
    fasta: &IndexedFasta,
) -> Result<()> {
    let num_slots = specs.len();
    if num_slots == 0 {
        return Ok(());
    }

    let mut run_start = 0usize;
    while run_start < num_slots {
        let cid = specs[run_start].contig_id;
        let cname = specs[run_start].contig_name;
        let mut run_end = run_start + 1;
        while run_end < num_slots
            && specs[run_end].contig_id == cid
            && u64::from(specs[run_end - 1].win_end) + 1 == u64::from(specs[run_end].win_start)
        {
            run_end += 1;
        }

        let any_variant = slot_has_variants[run_start..run_end].iter().any(|&v| v);
        if any_variant {
            let contig_len_u64 = fasta.contig_length(cname).ok_or_else(|| {
                anyhow::anyhow!("contig '{cname}' missing from FASTA index")
            })?;
            let contig_len = u32::try_from(contig_len_u64)?;
            let min_pos_floor = if specs[run_start].is_emitted_contig_continuation {
                specs[run_start].win_start
            } else {
                1
            };
            let fetch_start = specs[run_start]
                .win_start
                .saturating_sub(FASTA_BATCH_PAD_BP)
                .max(1);
            let fetch_end = specs[run_end - 1]
                .win_end
                .saturating_add(FASTA_BATCH_PAD_BP)
                .min(contig_len);
            let seq = fasta.fetch_region_upper(cname, fetch_start, fetch_end)?;
            let view = ContigFastaView {
                contig_name: cname,
                seq: &seq,
                seq_start_1based: fetch_start,
                contig_len,
                fasta_fallback: Some(fasta),
            };

            let run_specs = &specs[run_start..run_end];
            let run_len = run_specs.len();

            // Stage 1: normalize each (slot, sample) cell in parallel.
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

                    for (sample_idx, buf) in sample_bufs.iter_mut().enumerate() {
                        if buf.variants.is_empty() {
                            continue;
                        }
                        let mut needs_rewrite = false;
                        let mut has_upstream_span = false;
                        let mut has_downstream_span = false;
                        for v in &buf.variants {
                            if v.pos < win_start {
                                has_upstream_span = true;
                            }
                            if has_next_slot
                                && (v.pos >= win_start || is_run_start)
                                && v.end_pos() > win_end
                            {
                                has_downstream_span = true;
                            }
                        }

                        // Always rewrite non-first slots when upstream raw spanning copies exist so
                        // Stage 2 delivers exact normalized spanning copies from upstream slots.
                        if has_upstream_span && !is_run_start {
                            needs_rewrite = true;
                        }

                        // First pass: check whether any variant changes.
                        let mut outcomes: Vec<Option<NormOutcome>> = Vec::new();
                        if !needs_rewrite {
                            for (vi, raw_v) in buf.variants.iter().enumerate() {
                                let eff_ploidy =
                                    spec.ploidy_ctx.map_or(EffectivePloidy::Diploid, |ctx| {
                                        ctx.effective_ploidy_for_sample(
                                            sample_idx,
                                            raw_v.pos,
                                            raw_v.end_pos(),
                                            raw_v.is_haploid(),
                                        )
                                    });
                                let floor = if raw_v.pos < win_start { 1 } else { min_pos_floor };
                                let outcome =
                                    normalize_variant_record(raw_v, eff_ploidy, &view, floor)?;
                                if !matches!(outcome, NormOutcome::Unchanged) {
                                    needs_rewrite = true;
                                    outcomes.reserve(buf.variants.len());
                                    for _ in 0..vi {
                                        outcomes.push(None);
                                    }
                                    outcomes.push(Some(outcome));
                                    break;
                                }
                            }
                        }

                        if !needs_rewrite {
                            if has_downstream_span {
                                for raw_v in &buf.variants {
                                    if (raw_v.pos >= win_start || is_run_start)
                                        && raw_v.pos <= win_end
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

                        let old_variants = std::mem::take(&mut buf.variants);
                        let mut kept: Vec<VariantRecord> = Vec::with_capacity(old_variants.len());
                        let mut bridge_blocks: Vec<RefBlock> = Vec::new();
                        let already_checked = outcomes.len();

                        for (vi, raw_v) in old_variants.into_iter().enumerate() {
                            if raw_v.pos < win_start && !is_run_start {
                                // Drop upstream raw spanning copy and bridge its span; Stage 2
                                // re-inserts the normalized copy if it still reaches `win_start`.
                                if let Some(rb) =
                                    variant_to_ref_block(&raw_v).clamp(win_start, win_end)
                                {
                                    bridge_blocks.push(rb);
                                }
                                continue;
                            }

                            let eff_ploidy =
                                spec.ploidy_ctx.map_or(EffectivePloidy::Diploid, |ctx| {
                                    ctx.effective_ploidy_for_sample(
                                        sample_idx,
                                        raw_v.pos,
                                        raw_v.end_pos(),
                                        raw_v.is_haploid(),
                                    )
                                });
                            let floor = if raw_v.pos < win_start { 1 } else { min_pos_floor };
                            let outcome = if vi < already_checked {
                                outcomes[vi].take().unwrap_or(NormOutcome::Unchanged)
                            } else {
                                normalize_variant_record(&raw_v, eff_ploidy, &view, floor)?
                            };

                            let raw_was_upstream = raw_v.pos < win_start;
                            let emit_one = |rec: VariantRecord,
                                            kept: &mut Vec<VariantRecord>,
                                            migrations: &mut Vec<CrossWindowMigration>| {
                                if rec.pos < win_start {
                                    if raw_was_upstream {
                                        if rec.end_pos() >= win_start {
                                            if has_next_slot && rec.end_pos() > win_end {
                                                migrations.push(CrossWindowMigration {
                                                    sample_idx,
                                                    record: rec.clone(),
                                                });
                                            }
                                            kept.push(rec);
                                        }
                                    } else {
                                        migrations.push(CrossWindowMigration {
                                            sample_idx,
                                            record: rec,
                                        });
                                    }
                                } else if rec.pos <= win_end {
                                    if has_next_slot && rec.end_pos() > win_end {
                                        migrations.push(CrossWindowMigration {
                                            sample_idx,
                                            record: rec.clone(),
                                        });
                                    }
                                    kept.push(rec);
                                } else if has_next_slot {
                                    // Left-trimming can advance `new_pos` past `win_end`.
                                    migrations.push(CrossWindowMigration {
                                        sample_idx,
                                        record: rec,
                                    });
                                }
                            };

                            match outcome {
                                NormOutcome::Unchanged => {
                                    emit_one(raw_v, &mut kept, &mut migrations);
                                }
                                NormOutcome::Single(rec) => {
                                    if let Some(rb) =
                                        variant_to_ref_block(&raw_v).clamp(win_start, win_end)
                                    {
                                        bridge_blocks.push(rb);
                                    }
                                    emit_one(rec, &mut kept, &mut migrations);
                                }
                                NormOutcome::Split(pair) => {
                                    if let Some(rb) =
                                        variant_to_ref_block(&raw_v).clamp(win_start, win_end)
                                    {
                                        bridge_blocks.push(rb);
                                    }
                                    let [r0, r1] = *pair;
                                    emit_one(r0, &mut kept, &mut migrations);
                                    emit_one(r1, &mut kept, &mut migrations);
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
                        buf.variants = kept;
                    }

                    Ok(migrations)
                })
                .collect::<Result<Vec<_>>>()?;

            // Stage 2: route cross-window migrations and spanning copies to target slots.
            let mut inbound: Vec<Vec<(usize, VariantRecord)>> = vec![Vec::new(); run_len];
            for (src_rel, mut migs) in stage1_migrations.into_iter().enumerate() {
                for mig in migs.drain(..) {
                    let rec_start = mig.record.pos;
                    let rec_end = mig.record.end_pos();
                    for (dst_rel, dst_spec) in run_specs.iter().enumerate() {
                        if dst_rel == src_rel {
                            continue;
                        }
                        if rec_start <= dst_spec.win_end && rec_end >= dst_spec.win_start {
                            inbound[dst_rel].push((mig.sample_idx, mig.record.clone()));
                        }
                    }
                }
            }

            for (dst_rel, mut arrivals) in inbound.into_iter().enumerate() {
                if arrivals.is_empty() {
                    continue;
                }
                let spec = &run_specs[dst_rel];
                let sample_bufs = &mut table[run_start + dst_rel];
                arrivals.sort_by_key(|(s_idx, _)| *s_idx);
                let mut iter = arrivals.into_iter().peekable();
                while let Some((s_idx, first_rec)) = iter.next() {
                    let buf = &mut sample_bufs[s_idx];
                    buf.variants.push(first_rec);
                    while iter.peek().is_some_and(|(next_s, _)| *next_s == s_idx) {
                        buf.variants.push(iter.next().unwrap().1);
                    }
                    let mut bridge_blocks = Vec::new();
                    reconcile_same_pos_variants(
                        &mut buf.variants,
                        &mut bridge_blocks,
                        spec.ploidy_ctx,
                        s_idx,
                        spec.win_start,
                        spec.win_end,
                    );
                    repair_window_ref_blocks(
                        &mut buf.ref_blocks,
                        &bridge_blocks,
                        &buf.variants,
                        spec.win_start,
                        spec.win_end,
                    );
                }
            }

            for rel_slot in 0..run_len {
                let slot_idx = run_start + rel_slot;
                slot_has_variants[slot_idx] = table[slot_idx]
                    .iter()
                    .any(|b| !b.variants.is_empty());
            }
        }

        run_start = run_end;
    }

    Ok(())
}

/// Expands a dirty interval `[dirty_start, dirty_end]` rightward across `DIRTY_RIGHT_PAD_MIN_BP`
/// plus any contiguous short-period tandem repeat (`1 <= p <= 16`) in `contig_seq`, clamped to
/// `max_end`. Used by `--pVCF` + `--fasta` to fetch right-anchored raw TR carriers from `.glst`.
pub fn expand_dirty_interval_right_for_fasta(
    dirty_start: u32,
    dirty_end: u32,
    contig_seq: &[u8],
    seq_start_1based: u32,
    max_end: u32,
) -> TargetInterval {
    let clamped_max = max_end.min(
        seq_start_1based
            .saturating_sub(1)
            .saturating_add(contig_seq.len() as u32),
    );
    let mut expanded_end = dirty_end
        .saturating_add(DIRTY_RIGHT_PAD_MIN_BP)
        .min(clamped_max);

    while expanded_end < clamped_max {
        let next_pos = expanded_end + 1;
        if next_pos < seq_start_1based {
            break;
        }
        let idx = (next_pos - seq_start_1based) as usize;
        if idx >= contig_seq.len() {
            break;
        }
        let base = contig_seq[idx];
        let max_p = DIRTY_REPEAT_MAX_PERIOD.min(idx);
        let is_repeat = (1..=max_p).any(|p| contig_seq[idx - p] == base);
        if !is_repeat {
            break;
        }
        expanded_end = next_pos;
    }

    TargetInterval::new(dirty_start, expanded_end.max(dirty_end))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyper::{DefaultDeepVariantAggregator, FilterConfig, genotype_window_with_config};
    use crate::unifier::unify_window_sites_with_carriers;

    fn make_var(
        pos: u32,
        ref_s: &str,
        alts: &[&str],
        gt: [GenotypeAllele; 2],
        phased: bool,
        pl: &[u16],
    ) -> VariantRecord {
        let mut alt_alleles = SmallVec::new();
        for &a in alts {
            alt_alleles.push(AlleleBytes::from_slice(a.as_bytes()));
        }
        let mut ad = SmallVec::new();
        ad.resize(alts.len() + 2, 10);
        ad[alts.len() + 1] = 0;
        let mut vaf = SmallVec::new();
        vaf.resize(alts.len() + 1, 0.5);
        vaf[alts.len()] = 0.0;
        VariantRecord {
            pos,
            qual: 30.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(ref_s.as_bytes()),
            alt_alleles,
            gt,
            phased,
            gq: 30,
            dp: 30,
            min_dp: None,
            ad,
            vaf,
            pl: SmallVec::from_slice(pl),
            ps: if phased { Some(100) } else { None },
        }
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

    #[test]
    fn test_issue35_four_regression_pairs() -> Result<()> {
        // Case 1 (8 bp poly-T): pos: ATTTTTTTT > A vs pos+1: TTTTTTTTT > T
        let seq1 = build_contig_seq(80, &[(20, b"ATTTTTTTTT")]);
        let view1 = ContigFastaView::from_slice("chr1", &seq1, 1);
        let alt_t = [AlleleBytes::from_slice(b"T")];
        let alt_a = [AlleleBytes::from_slice(b"A")];
        assert!(left_align_and_trim_alleles(&view1, 20, b"ATTTTTTTT", &alt_a)?.is_none());
        let res1 = left_align_and_trim_alleles(&view1, 21, b"TTTTTTTTT", &alt_t)?.unwrap();
        assert_eq!(res1.0, 20);
        assert_eq!(res1.1.as_slice(), b"ATTTTTTTT");
        assert_eq!(res1.2[0].as_slice(), b"A");

        // Case 2 (10 bp poly-A): pos: TAAAAAAAAAA > T vs pos+1: AAAAAAAAAAA > A
        let seq2 = build_contig_seq(80, &[(20, b"TAAAAAAAAAAA")]);
        let view2 = ContigFastaView::from_slice("chr1", &seq2, 1);
        let alt_t2 = [AlleleBytes::from_slice(b"T")];
        let alt_a2 = [AlleleBytes::from_slice(b"A")];
        assert!(left_align_and_trim_alleles(&view2, 20, b"TAAAAAAAAAA", &alt_t2)?.is_none());
        let res2 = left_align_and_trim_alleles(&view2, 21, b"AAAAAAAAAAA", &alt_a2)?.unwrap();
        assert_eq!(res2.0, 20);
        assert_eq!(res2.1.as_slice(), b"TAAAAAAAAAA");
        assert_eq!(res2.2[0].as_slice(), b"T");

        // Case 3a (4 bp poly-T, single-sample multiallelic blocked by uncalled ALT):
        // pos+1: TTTTTCT > TCT, TTTTTCC with GT=0/1 prunes TTTTTCC and shifts to pos: ATTTT > A.
        let seq3 = build_contig_seq(80, &[(20, b"ATTTTTCT")]);
        let view3 = ContigFastaView::from_slice("chr1", &seq3, 1);
        // Alleles: 0=REF, 1=TCT (called), 2=TTTTTCC (uncalled), 3=<*>
        // PL count for 4 diploid alleles = 10: (0,0),(0,1),(1,1),(0,2),(1,2),(2,2),(0,3),(1,3),(2,3),(3,3)
        let blocked = make_var(
            21,
            "TTTTTCT",
            &["TCT", "TTTTTCC"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            false,
            &[40, 0, 50, 90, 95, 120, 200, 210, 220, 900],
        );
        let NormOutcome::Single(unblocked) =
            normalize_variant_record(&blocked, EffectivePloidy::Diploid, &view3, 1)?
        else {
            panic!("expected Single unblocked record");
        };
        assert_eq!(unblocked.pos, 20);
        assert_eq!(unblocked.ref_allele.as_slice(), b"ATTTT");
        assert_eq!(unblocked.alt_alleles.len(), 1);
        assert_eq!(unblocked.alt_alleles[0].as_slice(), b"A");
        assert_eq!(
            unblocked.gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        );
        // Submatrix over [0, 1, 3] = (0,0),(0,1),(1,1),(0,3),(1,3),(3,3)
        assert_eq!(unblocked.pl.as_slice(), &[40, 0, 50, 200, 210, 900]);

        // Case 3b (4 bp poly-T, 4-sample cohort unification):
        let seq3b = build_contig_seq(80, &[(20, b"ATTTTTT")]);
        let view3b = ContigFastaView::from_slice("chr1", &seq3b, 1);
        let s_a = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 19), make_ref_block(27, 80)],
            variants: vec![make_var(
                20,
                "ATTTTTT",
                &["ATTT", "ATTTTT", "A"],
                [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                false,
                &[40, 0, 80, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90],
            )],
            is_pvcf_synthesized: false,
        };
        let mut s_b = s_a.clone();
        s_b.variants[0].gt = [GenotypeAllele::REF, GenotypeAllele::allele(2)];
        let mut s_c = s_a.clone();
        s_c.variants[0].gt = [GenotypeAllele::REF, GenotypeAllele::allele(3)];
        let s_d = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 20), make_ref_block(26, 80)],
            variants: vec![make_var(
                21,
                "TTTTT",
                &["T"],
                [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                false,
                &[40, 0, 60, 200, 210, 900],
            )],
            is_pvcf_synthesized: false,
        };
        let mut buf_vec = vec![s_a, s_b, s_c, s_d];
        for (idx, b) in buf_vec.iter_mut().enumerate() {
            let raw = b.variants[0].clone();
            if let NormOutcome::Single(n) =
                normalize_variant_record(&raw, EffectivePloidy::Diploid, &view3b, 1)?
            {
                let mut bridge = Vec::new();
                if let Some(rb) = variant_to_ref_block(&raw).clamp(1, 80) {
                    bridge.push(rb);
                }
                b.variants = vec![n];
                repair_window_ref_blocks(&mut b.ref_blocks, &bridge, &b.variants, 1, 80);
            }
            let _ = idx;
        }
        let unified = unify_window_sites_with_carriers(&buf_vec, 1, 80, None, None, true);
        assert_eq!(unified.sites.len(), 1);
        assert_eq!(unified.sites[0].pos, 20);
        // s_c calls `ATTTTTT > A` (del 6 T's), so cohort REF is `ATTTTTT`, while s_d's
        // shifted `20: ATTTT > A` right-pads cleanly to `ATT` inside the single site at pos 20.
        assert_eq!(unified.sites[0].ref_allele.as_slice(), b"ATTTTTT");
        assert!(
            unified.sites[0]
                .alt_alleles
                .iter()
                .any(|a| a.as_slice() == b"ATT")
        );
        assert!(
            unified.sites[0]
                .alt_alleles
                .iter()
                .any(|a| a.as_slice() == b"A")
        );

        // Case 4 (9 bp repeat): pos: ATTGTTTTTC > A vs pos+1: TTGTTTTTCT > T
        let seq4 = build_contig_seq(80, &[(20, b"ATTGTTTTTCT")]);
        let view4 = ContigFastaView::from_slice("chr1", &seq4, 1);
        let alt_t4 = [AlleleBytes::from_slice(b"T")];
        let alt_a4 = [AlleleBytes::from_slice(b"A")];
        assert!(left_align_and_trim_alleles(&view4, 20, b"ATTGTTTTTC", &alt_a4)?.is_none());
        let res4 = left_align_and_trim_alleles(&view4, 21, b"TTGTTTTTCT", &alt_t4)?.unwrap();
        assert_eq!(res4.0, 20);
        assert_eq!(res4.1.as_slice(), b"ATTGTTTTTC");
        assert_eq!(res4.2[0].as_slice(), b"A");

        Ok(())
    }

    #[test]
    fn test_edge_cases_insert_long_tr_pos1_floor_mismatch_and_n() -> Result<()> {
        // 3' homopolymer insertion: pos+5: T > TT -> pos: A > AT
        let seq = build_contig_seq(120, &[(20, b"ATTTTT")]);
        let view = ContigFastaView::from_slice("chr1", &seq, 1);
        let res = left_align_and_trim_alleles(
            &view,
            25,
            b"T",
            &[AlleleBytes::from_slice(b"TT")],
        )?
        .unwrap();
        assert_eq!(res.0, 20);
        assert_eq!(res.1.as_slice(), b"A");
        assert_eq!(res.2[0].as_slice(), b"AT");

        // Long dinucleotide (AT)20 repeat shift (40 bp; tests right_trimmed > |ALT|)
        let mut at_rep = Vec::with_capacity(42);
        at_rep.push(b'G');
        for _ in 0..20 {
            at_rep.extend_from_slice(b"AT");
        }
        let seq_di = build_contig_seq(120, &[(20, &at_rep)]);
        let view_di = ContigFastaView::from_slice("chr1", &seq_di, 1);
        let res_di = left_align_and_trim_alleles(
            &view_di,
            58,
            b"TAT",
            &[AlleleBytes::from_slice(b"T")],
        )?
        .unwrap();
        assert_eq!(res_di.0, 20);
        assert_eq!(res_di.1.as_slice(), b"GAT");
        assert_eq!(res_di.2[0].as_slice(), b"G");

        // pos == 1 boundary: 1: AAT > AT -> 1: AA > A
        let seq_p1 = build_contig_seq(40, &[(1, b"AAT")]);
        let view_p1 = ContigFastaView::from_slice("chr1", &seq_p1, 1);
        let res_p1 = left_align_and_trim_alleles(
            &view_p1,
            1,
            b"AAT",
            &[AlleleBytes::from_slice(b"AT")],
        )?
        .unwrap();
        assert_eq!(res_p1.0, 1);
        assert_eq!(res_p1.1.as_slice(), b"AA");
        assert_eq!(res_p1.2[0].as_slice(), b"A");

        // min_pos_floor clamping prevents shifting left past floor
        let res_floor = left_align_and_trim_alleles_with_floor(
            &view,
            25,
            b"T",
            &[AlleleBytes::from_slice(b"TT")],
            22,
        )?
        .unwrap();
        assert_eq!(res_floor.0, 22);
        assert_eq!(res_floor.1.as_slice(), b"T");
        assert_eq!(res_floor.2[0].as_slice(), b"TT");

        // Concrete A/C/G/T mismatch fails fast
        assert!(
            left_align_and_trim_alleles(&view, 25, b"G", &[AlleleBytes::from_slice(b"GG")])
                .is_err()
        );

        // N ambiguity safely skips without error
        let seq_n = build_contig_seq(40, &[(20, b"ANTTT")]);
        let view_n = ContigFastaView::from_slice("chr1", &seq_n, 1);
        assert!(
            left_align_and_trim_alleles(&view_n, 20, b"ATTTT", &[AlleleBytes::from_slice(b"A")])?
                .is_none()
        );

        Ok(())
    }

    #[test]
    fn test_ref_block_vacated_tail_bridging_prevents_missing_call() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let fa_path = dir.path().join("ref.fa");
        let seq = build_contig_seq(80, &[(20, b"ATTTTTTTTT")]);
        {
            use std::io::Write;
            let mut f = std::fs::File::create(&fa_path)?;
            writeln!(f, ">chr1")?;
            f.write_all(&seq)?;
            writeln!(f)?;
            let mut fai = std::fs::File::create(dir.path().join("ref.fa.fai"))?;
            writeln!(fai, "chr1\t{}\t6\t{}\t{}", seq.len(), seq.len(), seq.len() + 1)?;
        }
        let fasta = open_and_validate_fasta(
            &fa_path,
            &[ContigInfo {
                id: 0,
                name: "chr1".to_string(),
                length: Some(seq.len() as u32),
            }],
        )?;

        // Sample 0 has right-anchored deletion pos+1..=pos+9 (21..=29) TTTTTTTTT > T;
        // once shifted left to 20..=28 ATTTTTTTT > A, pos 29 MUST stay 0/0 (not ./. or 0/*).
        let s0 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 20), make_ref_block(30, 80)],
            variants: vec![make_var(
                21,
                "TTTTTTTTT",
                &["T"],
                [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                false,
                &[40, 0, 60, 200, 210, 900],
            )],
            is_pvcf_synthesized: false,
        };
        // Sample 1 has SNP at pos 29: T > C.
        let s1 = PackedWindowBuffer {
            ref_blocks: vec![make_ref_block(1, 28), make_ref_block(30, 80)],
            variants: vec![make_var(
                29,
                "T",
                &["C"],
                [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                false,
                &[40, 0, 60, 200, 210, 900],
            )],
            is_pvcf_synthesized: false,
        };
        let specs = [NormWindowSpec {
            contig_id: 0,
            contig_name: "chr1",
            win_start: 1,
            win_end: 80,
            ploidy_ctx: None,
            is_emitted_contig_continuation: false,
        }];
        let mut has_vars = [true];
        let mut table = vec![vec![s0, s1]];
        normalize_window_table_in_place(&specs, &mut has_vars, &mut table, &fasta)?;

        let recs = genotype_window_with_config(
            &table[0],
            1,
            80,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        let snp_rec = recs.iter().find(|r| r.site.pos == 29).expect("expected SNP at 29");
        assert_eq!(
            snp_rec.sample(0).gt,
            [GenotypeAllele::REF, GenotypeAllele::REF],
            "Sample 0 must remain 0/0 at vacated 3' repeat tail pos 29"
        );
        Ok(())
    }

    #[test]
    fn test_divergent_compound_het_split_and_same_pos_collision() -> Result<()> {
        // Divergent 1/2: 21: TTTTT > T (shifts to 20: ATTTT > A), TTTTC (left-trims to 25: T > C)
        let seq = build_contig_seq(80, &[(20, b"ATTTTT")]);
        let view = ContigFastaView::from_slice("chr1", &seq, 1);
        let compound = make_var(
            21,
            "TTTTT",
            &["T", "TTTTC"],
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            true,
            // 0=REF, 1=T, 2=TTTTC, 3=<*> -> 10 PL entries:
            // (0,0),(0,1),(1,1),(0,2),(1,2),(2,2),(0,3),(1,3),(2,3),(3,3)
            &[100, 60, 80, 50, 0, 70, 200, 190, 180, 900],
        );
        let NormOutcome::Split(pair) =
            normalize_variant_record(&compound, EffectivePloidy::Diploid, &view, 1)?
        else {
            panic!("expected Split outcome for divergent 1/2");
        };
        let [r0, r1] = *pair;
        assert_eq!(r0.pos, 20);
        assert_eq!(r0.ref_allele.as_slice(), b"ATTTT");
        assert_eq!(r0.alt_alleles[0].as_slice(), b"A");
        assert_eq!(r0.gt, [GenotypeAllele::allele(1), GenotypeAllele::REF]);
        assert!(r0.phased);
        assert_eq!(r0.ps, Some(100));
        // Marginalized PL for alt 1: (0,0)=min(100,50,70)=50, (0,1)=min(60,0)=0, (1,1)=80, (0,*)=min(200,180)=180, (1,*)=190, (*,*)=900
        assert_eq!(r0.pl.as_slice(), &[50, 0, 80, 180, 190, 900]);

        assert_eq!(r1.pos, 25);
        assert_eq!(r1.ref_allele.as_slice(), b"T");
        assert_eq!(r1.alt_alleles[0].as_slice(), b"C");
        assert_eq!(r1.gt, [GenotypeAllele::REF, GenotypeAllele::allele(1)]);
        assert!(r1.phased);
        assert_eq!(r1.ps, Some(100));
        // Marginalized PL for alt 2: (0,0)=min(100,60,80)=60, (0,1)=min(50,0)=0, (1,1)=70, (0,*)=min(200,190)=190, (1,*)=180, (*,*)=900
        assert_eq!(r1.pl.as_slice(), &[60, 0, 70, 190, 180, 900]);

        // Intra-sample same-pos collision: RefCall vs called indel keeps called indel.
        let mut refcall = make_var(
            20,
            "A",
            &["C"],
            [GenotypeAllele::REF, GenotypeAllele::REF],
            false,
            &[0, 30, 300, 30, 60, 600],
        );
        refcall.filter = FilterStatus::RefCall;
        let del = make_var(
            20,
            "ATTTT",
            &["A"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            false,
            &[40, 0, 60, 200, 210, 900],
        );
        let mut vars = vec![refcall, del.clone()];
        let mut bridge = Vec::new();
        reconcile_same_pos_variants(&mut vars, &mut bridge, None, 0, 1, 80);
        assert_eq!(vars.len(), 1);
        assert_eq!(vars[0].ref_allele.as_slice(), b"ATTTT");
        assert_eq!(vars[0].alt_alleles[0].as_slice(), b"A");

        // Intra-sample same-pos collision: called SNP + called shifted indel -> 1/2 multiallelic.
        let snp = make_var(
            20,
            "A",
            &["G"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            false,
            &[40, 0, 60, 200, 210, 900],
        );
        let mut vars2 = vec![snp, del];
        let mut bridge2 = Vec::new();
        reconcile_same_pos_variants(&mut vars2, &mut bridge2, None, 0, 1, 80);
        assert_eq!(vars2.len(), 1);
        assert_eq!(vars2[0].ref_allele.as_slice(), b"ATTTT");
        assert_eq!(vars2[0].alt_alleles.len(), 2);
        assert!(
            vars2[0]
                .alt_alleles
                .iter()
                .any(|a| a.as_slice() == b"GTTTT")
        );
        assert!(vars2[0].alt_alleles.iter().any(|a| a.as_slice() == b"A"));
        assert_eq!(
            vars2[0].gt,
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]
        );

        Ok(())
    }
}
