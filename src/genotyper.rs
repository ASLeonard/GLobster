use crate::index::TargetInterval;
use crate::pl::{
    aggregate_ref_blocks, allele_matches_padded, diploid_pl_count, haploid_pl_count,
    project_ref_block_pl_with_ploidy, project_variant_record_pl_with_ploidy,
};
use crate::ploidy::{EffectivePloidy, PloidyConfig};
use crate::schema::{GenotypeAllele, PackedWindowBuffer, RefBlock, VariantRecord};
use crate::unifier::{UnifiedSite, unify_window_sites_with_ploidy};
use smallvec::SmallVec;

/// Squared-off genotype and FORMAT fields for a single sample at a [`UnifiedSite`].
#[derive(Debug, Clone, PartialEq)]
pub struct SampleGenotypeCall {
    /// Diploid genotype indices in the cohort allele space (`0` = REF, `1..=K` = cohort ALT, `MISSING` = `.`).
    pub gt: [GenotypeAllele; 2],
    /// Whether the genotype is phased (`|`).
    pub phased: bool,
    /// Genotype quality (`FORMAT/GQ`), `None` if missing (`.`).
    pub gq: Option<u8>,
    /// Read depth (`FORMAT/DP`), `None` if missing (`.`).
    pub dp: Option<u16>,
    /// Allelic depths (`FORMAT/AD`) for `[REF, ALT_1, ..., ALT_K]`; empty if missing (`.`).
    pub ad: SmallVec<[u16; 3]>,
    /// Variant allele frequencies (`FORMAT/VAF`) for `[ALT_1, ..., ALT_K]`; empty if missing (`.`).
    pub vaf: SmallVec<[f32; 2]>,
    /// Projected Phred-scaled genotype likelihoods (`FORMAT/PL`) of length `(K+1)(K+2)/2`.
    pub pl: SmallVec<[u16; 6]>,
}

impl SampleGenotypeCall {
    /// Returns true if this genotype call is haploid (`gt[1] == GenotypeAllele::NONE`).
    #[inline]
    pub const fn is_haploid(&self) -> bool {
        self.gt[1].is_none()
    }
}

/// A fully merged, squared-off population VCF record for a single [`UnifiedSite`].
#[derive(Debug, Clone, PartialEq)]
pub struct MergedSiteRecord {
    pub site: UnifiedSite,
    /// Total number of called alleles across all samples (`INFO/AN`).
    pub info_an: u32,
    /// Alternate allele counts for each cohort ALT allele (`INFO/AC`).
    pub info_ac: SmallVec<[u32; 2]>,
    /// Total read depth across all samples (`INFO/DP`).
    pub info_dp: u32,
    /// Per-sample genotype calls (`len == num_samples`).
    pub samples: Vec<SampleGenotypeCall>,
}

/// Pluggable trait controlling how sample `FORMAT` tags (`GT`, `GQ`, `DP`, `AD`, `VAF`, `PL`)
/// are constructed from a `VariantRecord`, an interpolated `RefBlock`, or a missing interval.
///
/// Isolating this logic makes it straightforward to refine `DP`/`MIN_DP`/`AD` aggregation
/// policies without touching the storage, indexing, or `PL` projection layers.
pub trait FormatAggregator: Sync {
    fn from_variant_record(&self, site: &UnifiedSite, var: &VariantRecord) -> SampleGenotypeCall {
        let ploidy = if var.is_haploid() {
            EffectivePloidy::Haploid
        } else {
            EffectivePloidy::Diploid
        };
        self.from_variant_record_with_ploidy(site, var, ploidy)
    }

    fn from_ref_block(&self, site: &UnifiedSite, block: &RefBlock) -> SampleGenotypeCall {
        let ploidy = if block.is_haploid() {
            EffectivePloidy::Haploid
        } else {
            EffectivePloidy::Diploid
        };
        self.from_ref_block_with_ploidy(site, block, ploidy)
    }

    fn from_missing(&self, site: &UnifiedSite) -> SampleGenotypeCall {
        self.from_missing_with_ploidy(site, EffectivePloidy::Diploid)
    }

    fn from_variant_record_with_ploidy(
        &self,
        site: &UnifiedSite,
        var: &VariantRecord,
        ploidy: EffectivePloidy,
    ) -> SampleGenotypeCall;

    fn from_ref_block_with_ploidy(
        &self,
        site: &UnifiedSite,
        block: &RefBlock,
        ploidy: EffectivePloidy,
    ) -> SampleGenotypeCall;

    fn from_missing_with_ploidy(
        &self,
        site: &UnifiedSite,
        ploidy: EffectivePloidy,
    ) -> SampleGenotypeCall;
}

/// Default DeepVariant `FORMAT` tag aggregator focused on exact `PL` projection
/// and faithful pass-through of sample-level calls across haploid, diploid, and PAR regions.
#[derive(Debug, Default, Clone, Copy)]
pub struct DefaultDeepVariantAggregator;

impl FormatAggregator for DefaultDeepVariantAggregator {
    fn from_variant_record_with_ploidy(
        &self,
        site: &UnifiedSite,
        var: &VariantRecord,
        ploidy: EffectivePloidy,
    ) -> SampleGenotypeCall {
        if ploidy == EffectivePloidy::Zero {
            return self.from_missing_with_ploidy(site, EffectivePloidy::Zero);
        }

        let mut pl = SmallVec::new();
        let gt = project_variant_record_pl_with_ploidy(
            var,
            &site.ref_allele,
            &site.alt_alleles,
            ploidy.as_u8(),
            &mut pl,
        );

        let k_cohort = site.alt_alleles.len();
        let mut ad: SmallVec<[u16; 3]> = SmallVec::new();
        let mut vaf: SmallVec<[f32; 2]> = SmallVec::new();

        if !var.ad.is_empty() {
            ad.reserve(1 + k_cohort);
            // REF AD is always at index 0
            ad.push(var.ad[0]);
            for c_alt in &site.alt_alleles {
                let mut matched_ad = 0u16;
                for (s_idx, s_alt) in var.alt_alleles.iter().enumerate() {
                    if allele_matches_padded(&var.ref_allele, s_alt, &site.ref_allele, c_alt) {
                        matched_ad = var.ad.get(s_idx + 1).copied().unwrap_or(0);
                        break;
                    }
                }
                ad.push(matched_ad);
            }
        }

        if !var.vaf.is_empty() {
            vaf.reserve(k_cohort);
            for c_alt in &site.alt_alleles {
                let mut matched_vaf = 0.0f32;
                for (s_idx, s_alt) in var.alt_alleles.iter().enumerate() {
                    if allele_matches_padded(&var.ref_allele, s_alt, &site.ref_allele, c_alt) {
                        matched_vaf = var.vaf.get(s_idx).copied().unwrap_or(0.0);
                        break;
                    }
                }
                vaf.push(matched_vaf);
            }
        }

        SampleGenotypeCall {
            gt,
            phased: var.phased && ploidy == EffectivePloidy::Diploid,
            gq: Some(var.gq),
            dp: Some(var.dp),
            ad,
            vaf,
            pl,
        }
    }

    fn from_ref_block_with_ploidy(
        &self,
        site: &UnifiedSite,
        block: &RefBlock,
        ploidy: EffectivePloidy,
    ) -> SampleGenotypeCall {
        if ploidy == EffectivePloidy::Zero {
            return self.from_missing_with_ploidy(site, EffectivePloidy::Zero);
        }

        let mut pl = SmallVec::new();
        project_ref_block_pl_with_ploidy(block, site.alt_alleles.len(), ploidy.as_u8(), &mut pl);

        let is_haploid = ploidy == EffectivePloidy::Haploid;
        if block.is_missing() {
            SampleGenotypeCall {
                gt: if is_haploid {
                    [GenotypeAllele::MISSING, GenotypeAllele::NONE]
                } else {
                    [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
                },
                phased: block.is_phased() && !is_haploid,
                gq: None,
                dp: Some(block.min_dp),
                ad: SmallVec::new(),
                vaf: SmallVec::new(),
                pl,
            }
        } else {
            SampleGenotypeCall {
                gt: if is_haploid {
                    [GenotypeAllele::REF, GenotypeAllele::NONE]
                } else {
                    [GenotypeAllele::REF, GenotypeAllele::REF]
                },
                phased: block.is_phased() && !is_haploid,
                gq: Some(block.gq),
                dp: Some(block.min_dp),
                ad: SmallVec::new(),
                vaf: SmallVec::new(),
                pl,
            }
        }
    }

    fn from_missing_with_ploidy(
        &self,
        site: &UnifiedSite,
        ploidy: EffectivePloidy,
    ) -> SampleGenotypeCall {
        let total_alleles = 1 + site.alt_alleles.len();
        let mut pl = SmallVec::new();
        let gt = match ploidy {
            EffectivePloidy::Zero => [GenotypeAllele::MISSING, GenotypeAllele::NONE],
            EffectivePloidy::Haploid => {
                pl.resize(haploid_pl_count(total_alleles), 0);
                [GenotypeAllele::MISSING, GenotypeAllele::NONE]
            }
            EffectivePloidy::Diploid => {
                pl.resize(diploid_pl_count(total_alleles), 0);
                [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
            }
        };
        SampleGenotypeCall {
            gt,
            phased: false,
            gq: None,
            dp: None,
            ad: SmallVec::new(),
            vaf: SmallVec::new(),
            pl,
        }
    }
}

/// Performs a two-pointer forward sweep over all samples in a Micro-Window `[window_start, window_end]`,
/// unifying variant sites, interpolating reference-confidence blocks, and projecting `PL`s.
pub fn genotype_window<A: FormatAggregator>(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    aggregator: &A,
) -> Vec<MergedSiteRecord> {
    genotype_window_filtered(sample_windows, window_start, window_end, None, aggregator)
}

/// Performs a two-pointer forward sweep over all samples in a Micro-Window `[window_start, window_end]`,
/// optionally restricting emitted cohort sites to those overlapping `target_intervals`.
pub fn genotype_window_filtered<A: FormatAggregator>(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
    aggregator: &A,
) -> Vec<MergedSiteRecord> {
    genotype_window_with_ploidy(
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        None,
        aggregator,
    )
}

/// Performs a two-pointer forward sweep over all samples in a Micro-Window `[window_start, window_end]`,
/// applying optional target region filtering and sex/PAR/haploid ploidy rules (`ploidy_context`).
pub fn genotype_window_with_ploidy<A: FormatAggregator>(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
    ploidy_context: Option<(&str, &[String], &PloidyConfig)>,
    aggregator: &A,
) -> Vec<MergedSiteRecord> {
    let unified_sites = unify_window_sites_with_ploidy(
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        ploidy_context,
    );
    if unified_sites.is_empty() {
        return Vec::new();
    }

    let num_samples = sample_windows.len();
    let num_sites = unified_sites.len();

    // Initialize output records
    let mut merged_records: Vec<MergedSiteRecord> = unified_sites
        .into_iter()
        .map(|site| {
            let k = site.alt_alleles.len();
            MergedSiteRecord {
                site,
                info_an: 0,
                info_ac: smallvec::smallvec![0; k],
                info_dp: 0,
                samples: Vec::with_capacity(num_samples),
            }
        })
        .collect();

    // Sweep each sample forward across the sorted `merged_records` using two pointers
    // (`var_cursor` and `ref_cursor`), keeping Sample s's records in L1 cache.
    for (s_idx, sample_buf) in sample_windows.iter().enumerate() {
        let variants = &sample_buf.variants;
        let ref_blocks = &sample_buf.ref_blocks;
        let mut var_cursor = 0usize;
        let mut ref_cursor = 0usize;

        for merged in &mut merged_records {
            let site_pos = merged.site.pos;
            let site_end = merged.site.end_pos();

            // Advance variant cursor to `>= site_pos`
            while var_cursor < variants.len() && variants[var_cursor].pos < site_pos {
                var_cursor += 1;
            }

            // Advance ref_block cursor so `ref_blocks[ref_cursor].end >= site_pos`
            while ref_cursor < ref_blocks.len() && ref_blocks[ref_cursor].end < site_pos {
                ref_cursor += 1;
            }

            let resolve_ploidy = |record_is_haploid: bool| -> EffectivePloidy {
                match ploidy_context {
                    Some((contig_name, sample_names, ploidy_cfg)) => {
                        let s_name = sample_names.get(s_idx).map_or("", String::as_str);
                        ploidy_cfg.effective_ploidy(
                            contig_name,
                            site_pos,
                            site_end,
                            s_name,
                            record_is_haploid,
                        )
                    }
                    None => {
                        if record_is_haploid {
                            EffectivePloidy::Haploid
                        } else {
                            EffectivePloidy::Diploid
                        }
                    }
                }
            };

            let call = if var_cursor < variants.len() && variants[var_cursor].pos == site_pos {
                let var = &variants[var_cursor];
                let ploidy = resolve_ploidy(var.is_haploid());
                aggregator.from_variant_record_with_ploidy(&merged.site, var, ploidy)
            } else if let Some(agg_block) =
                aggregate_ref_blocks(&ref_blocks[ref_cursor..], site_pos, site_end)
            {
                let ploidy = resolve_ploidy(agg_block.is_haploid());
                aggregator.from_ref_block_with_ploidy(&merged.site, &agg_block, ploidy)
            } else {
                let ploidy = resolve_ploidy(false);
                aggregator.from_missing_with_ploidy(&merged.site, ploidy)
            };

            // Update cohort INFO counters (`AN`, `AC`, `DP`)
            if let Some(dp) = call.dp {
                merged.info_dp = merged.info_dp.saturating_add(dp as u32);
            }
            for g in call.gt {
                if let Some(idx) = g.index() {
                    merged.info_an += 1;
                    if idx >= 1 && (idx - 1) < merged.info_ac.len() {
                        merged.info_ac[idx - 1] += 1;
                    }
                }
            }

            merged.samples.push(call);
        }
    }

    let _ = num_sites;
    merged_records
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schema::{AlleleBytes, FilterStatus};
    use smallvec::smallvec;

    #[test]
    fn test_two_pointer_window_genotyping() {
        // Sample 0: Variant at pos=1000 (C -> T, 0/1, DP=30, PL=[350, 0, 320, 400, 380, 900])
        //           RefBlock covering 1001..=2000 (MIN_DP=28, GQ=50, PL=[0, 50, 500])
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 1000,
            qual: 35.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 35,
            dp: 30,
            ad: smallvec![15, 15, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![350, 0, 320, 400, 380, 900],
        });
        s0.ref_blocks
            .push(RefBlock::new(1001, 2000, 28, 50, 500, 50, 0));

        // Sample 1: RefBlock covering 900..=1499 (MIN_DP=24, GQ=40, PL=[0, 40, 400])
        //           Variant at pos=1500 (A -> G, 1/1, DP=22, PL=[600, 60, 0, 620, 80, 900])
        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks
            .push(RefBlock::new(900, 1499, 24, 40, 400, 40, 0));
        s1.variants.push(VariantRecord {
            pos: 1500,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            gq: 60,
            dp: 22,
            ad: smallvec![0, 22, 0],
            vaf: smallvec![1.0, 0.0],
            pl: smallvec![600, 60, 0, 620, 80, 900],
        });

        let merged = genotype_window(&[s0, s1], 1, 2000, &DefaultDeepVariantAggregator);
        assert_eq!(merged.len(), 2);

        // Site 0: pos=1000 (C -> T)
        let m0 = &merged[0];
        assert_eq!(m0.site.pos, 1000);
        assert_eq!(m0.info_an, 4);
        assert_eq!(m0.info_ac.as_slice(), &[1]);
        assert_eq!(m0.info_dp, 54); // 30 + 24
        // Sample 0 is 0/1 with PL [350, 0, 320]
        assert_eq!(
            m0.samples[0].gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        );
        assert_eq!(m0.samples[0].pl.as_slice(), &[350, 0, 320]);
        assert_eq!(m0.samples[0].ad.as_slice(), &[15, 15]);
        // Sample 1 is interpolated from RefBlock 900..=1499: 0/0 with PL [0, 40, 400]
        assert_eq!(m0.samples[1].gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m0.samples[1].pl.as_slice(), &[0, 40, 400]);
        assert_eq!(m0.samples[1].dp, Some(24));

        // Site 1: pos=1500 (A -> G)
        let m1 = &merged[1];
        assert_eq!(m1.site.pos, 1500);
        assert_eq!(m1.info_an, 4);
        assert_eq!(m1.info_ac.as_slice(), &[2]);
        assert_eq!(m1.info_dp, 50); // 28 + 22
        // Sample 0 is interpolated from RefBlock 1001..=2000: 0/0 with PL [0, 50, 500]
        assert_eq!(m1.samples[0].gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m1.samples[0].pl.as_slice(), &[0, 50, 500]);
        // Sample 1 is 1/1 with PL [600, 60, 0]
        assert_eq!(
            m1.samples[1].gt,
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)]
        );
        assert_eq!(m1.samples[1].pl.as_slice(), &[600, 60, 0]);
    }
}
