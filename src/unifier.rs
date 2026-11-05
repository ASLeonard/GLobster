use crate::index::TargetInterval;
use crate::pl::normalize_allele;
use crate::ploidy::{EffectivePloidy, PloidyConfig};
use crate::schema::{AlleleBytes, FilterStatus, PackedWindowBuffer, VariantRecord};
use smallvec::SmallVec;
use std::collections::BTreeMap;

/// A unified cohort variant site discovered within a Micro-Window.
#[derive(Debug, Clone, PartialEq)]
pub struct UnifiedSite {
    /// 1-based genomic coordinate on the contig.
    pub pos: u32,
    /// Longest reference allele across all qualifying variant records at `pos`.
    pub ref_allele: AlleleBytes,
    /// Deduplicated concrete alternate alleles, right-padded to match `ref_allele.len()`.
    pub alt_alleles: SmallVec<[AlleleBytes; 2]>,
    /// Cohort-level `QUAL` (maximum `QUAL` observed across qualifying sample variant records at `pos`).
    pub qual: f32,
}

impl UnifiedSite {
    /// Inclusive 1-based end coordinate of this unified site's reference allele.
    #[inline]
    pub fn end_pos(&self) -> u32 {
        self.pos + (self.ref_allele.len() as u32).saturating_sub(1)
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

/// Discovers and unifies all cohort variant sites within `[window_start, window_end]`
/// across `sample_windows`.
///
/// - Only positions with at least one qualifying `VariantRecord` (`PASS` or non-`0/0` call)
///   become `UnifiedSite`s; positions where all samples have `RefBlock`s or `0/0` `RefCall`s
///   are skipped.
/// - At positions where SNPs and indels co-occur, `ref_allele` is set to the longest local `REF`
///   and shorter alternate alleles are right-padded with the trailing reference bases.
pub fn unify_window_sites(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
) -> Vec<UnifiedSite> {
    unify_window_sites_filtered(sample_windows, window_start, window_end, None)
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
    unify_window_sites_with_ploidy(sample_windows, window_start, window_end, target_intervals, None)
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
    if let Some(ivs) = target_intervals {
        if ivs.is_empty() {
            return Vec::new();
        }
    }

    // Map from `pos` -> list of references to qualifying `VariantRecord`s at `pos`
    let mut site_records: BTreeMap<u32, SmallVec<[&VariantRecord; 4]>> = BTreeMap::new();

    for (s_idx, sample_buf) in sample_windows.iter().enumerate() {
        for var in &sample_buf.variants {
            if var.pos < window_start || var.pos > window_end {
                continue;
            }
            if let Some((contig_name, sample_names, ploidy_cfg)) = ploidy_context {
                let s_name = sample_names.get(s_idx).map_or("", String::as_str);
                if ploidy_cfg.effective_ploidy(
                    contig_name,
                    var.pos,
                    var.end_pos(),
                    s_name,
                    var.is_haploid(),
                ) == EffectivePloidy::Zero
                {
                    continue;
                }
            }
            if is_qualifying_variant(var) {
                site_records.entry(var.pos).or_default().push(var);
            }
        }
    }

    let mut unified_sites = Vec::with_capacity(site_records.len());

    for (pos, records) in site_records {
        // 1. Find the longest REF allele at `pos` and max QUAL
        let mut longest_ref: &[u8] = &records[0].ref_allele;
        let mut max_qual: f32 = 0.0;
        for r in &records {
            if r.ref_allele.len() > longest_ref.len() {
                longest_ref = &r.ref_allele;
            }
            if r.qual > max_qual {
                max_qual = r.qual;
            }
        }
        let site_end = pos + (longest_ref.len() as u32).saturating_sub(1);
        if let Some(ivs) = target_intervals {
            if !ivs.iter().any(|iv| iv.overlaps(pos, site_end)) {
                continue;
            }
        }

        let cohort_ref = AlleleBytes::from_slice(longest_ref);

        // 2. Normalize (right-pad) and deduplicate concrete ALT alleles
        let mut cohort_alts: SmallVec<[AlleleBytes; 2]> = SmallVec::new();
        for r in &records {
            for alt in &r.alt_alleles {
                let norm_alt = normalize_allele(&r.ref_allele, alt, &cohort_ref);
                if norm_alt.as_slice() == cohort_ref.as_slice() {
                    continue;
                }
                if !cohort_alts.contains(&norm_alt) {
                    cohort_alts.push(norm_alt);
                }
            }
        }

        if !cohort_alts.is_empty() {
            unified_sites.push(UnifiedSite {
                pos,
                ref_allele: cohort_ref,
                alt_alleles: cohort_alts,
                qual: max_qual,
            });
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
}
