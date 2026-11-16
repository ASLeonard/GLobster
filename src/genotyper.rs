use crate::index::TargetInterval;
use crate::pl::{
    aggregate_ref_blocks_with_variants, allele_matches_padded, diploid_pl_count, haploid_pl_count,
    project_ref_block_pl_with_ploidy, project_spanning_variant_pl_with_ploidy,
    project_variant_record_pl_with_ploidy,
};
use crate::ploidy::{EffectivePloidy, PloidyConfig};
use crate::schema::{FilterStatus, GenotypeAllele, PackedWindowBuffer, RefBlock, VariantRecord};
use crate::unifier::{
    UnifiedSite, has_called_spanning_deletion, is_local_allele_called,
    unify_window_sites_with_ploidy,
};
use smallvec::SmallVec;

/// Site-level `FILTER` status for a merged population VCF/BCF record.
///
/// Encodes `PASS` (`0`) or a bitmask of one or more failing filter reasons
/// (`RefCall`, `LowQual`, `LowDP`, `LowCallRate`), all of which are defined in the output VCF/BCF header.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct SiteFilter(u8);

impl SiteFilter {
    /// Site passed all variant and cohort quality filters (`PASS`).
    pub const PASS: Self = Self(0);
    /// Site has no called alternate alleles (`AC=0`) or all sample variant records were `RefCall`.
    pub const REF_CALL: Self = Self(1 << 0);
    /// Site quality (`QUAL`) is below `min_qual` or no sample variant record had `FILTER=PASS`.
    pub const LOW_QUAL: Self = Self(1 << 1);
    /// Combined cohort read depth (`INFO/DP`) is below `min_dp`.
    pub const LOW_DP: Self = Self(1 << 2);
    /// Fraction of eligible samples with called genotypes (`INFO/NS`) is below `min_call_rate`.
    pub const LOW_CALL_RATE: Self = Self(1 << 3);
    /// Site has single-base homopolymer indel alleles (across `ALT` + `INFO/UNCALLED`) at or above `max_homopolymer_alleles`.
    pub const HOMOPOLYMER: Self = Self(1 << 4);

    /// Returns true if the site passed all filters (`PASS`).
    #[inline]
    pub const fn is_pass(self) -> bool {
        self.0 == 0
    }

    /// Returns true if `self` includes all filter flags in `other`.
    #[inline]
    pub const fn contains(self, other: Self) -> bool {
        (self.0 & other.0) == other.0 && other.0 != 0
    }

    /// Adds a failing filter reason to `self`.
    #[inline]
    pub fn insert(&mut self, other: Self) {
        self.0 |= other.0;
    }

    /// Returns a new `SiteFilter` combining `self` and `other`.
    #[inline]
    pub const fn with(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }
}

/// Cohort-level quality control filter thresholds applied when populating the site `FILTER` column.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FilterConfig {
    /// Minimum site `QUAL` score required for `PASS` (sites below this are marked `LowQual`).
    pub min_qual: f32,
    /// Minimum combined cohort read depth (`INFO/DP`) required for `PASS` (sites below this are marked `LowDP`).
    pub min_dp: u32,
    /// Minimum fraction (`0.0..=1.0`) of eligible samples with a called genotype (`INFO/NS`)
    /// required for `PASS` (sites below this are marked `LowCallRate`).
    pub min_call_rate: f32,
    /// Minimum number of single-base homopolymer indel alleles (across called `ALT` and pruned
    /// `INFO/UNCALLED`) of the same 1-bp motif that triggers `FILTER=Homopolymer` (`0` = disabled, default `2`).
    pub max_homopolymer_alleles: usize,
}

impl Default for FilterConfig {
    fn default() -> Self {
        Self {
            min_qual: 0.0,
            min_dp: 0,
            min_call_rate: 0.0,
            max_homopolymer_alleles: 2,
        }
    }
}

/// Computes the cohort allele frequency (`INFO/AF`) for an alternate allele with count `ac`
/// out of `an` total called alleles, rounded cleanly for deterministic VCF/BCF serialization.
#[inline]
pub fn compute_af(ac: u32, an: u32) -> f32 {
    if an == 0 || ac == 0 {
        return 0.0;
    }
    let raw = ac as f64 / an as f64;
    let scale = if raw < 0.001 { 1_000_000.0 } else { 10_000.0 };
    ((raw * scale).round() / scale) as f32
}

/// Squared-off genotype and FORMAT fields for a single sample at a [`UnifiedSite`].
#[derive(Debug, Clone, PartialEq)]
pub struct SampleGenotypeCall {
    /// Diploid or haploid genotype indices in the cohort allele space (`0` = REF, `1..=K` = cohort ALT, `MISSING` = `.`).
    pub gt: [GenotypeAllele; 2],
    /// Whether the genotype is phased (`|`).
    pub phased: bool,
    /// Per-sample genotype filter (`FORMAT/FT`: `PASS`, `RefCall`, `LowQual`), `None` if missing (`.`).
    pub ft: Option<FilterStatus>,
    /// Genotype quality (`FORMAT/GQ`), `None` if missing (`.`).
    pub gq: Option<u8>,
    /// Read depth (`FORMAT/DP`), `None` if missing (`.`).
    pub dp: Option<u16>,
    /// Minimum read depth across a reference block (`FORMAT/MIN_DP`), `None` if not applicable/missing (`.`).
    pub min_dp: Option<u16>,
    /// Allelic depths (`FORMAT/AD`) for `[REF, ALT_1, ..., ALT_K]`; empty if missing (`.`).
    pub ad: SmallVec<[u16; 3]>,
    /// Variant allele frequencies (`FORMAT/VAF`) for `[ALT_1, ..., ALT_K]`; empty if missing (`.`).
    pub vaf: SmallVec<[f32; 2]>,
    /// Projected Phred-scaled genotype likelihoods (`FORMAT/PL`) of length `G`.
    pub pl: SmallVec<[u16; 6]>,
    /// Phase set identifier (`FORMAT/PS`), `None` if unphased or not present (`.`).
    pub ps: Option<u32>,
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
    /// Site-level filter status (`PASS` or one or more `<REASON>` codes).
    pub filter: SiteFilter,
    /// Number of samples with called genotype data at this site (`INFO/NS`).
    pub info_ns: u32,
    /// Total number of called alleles across all samples (`INFO/AN`).
    pub info_an: u32,
    /// Alternate allele counts for each cohort ALT allele (`INFO/AC`).
    pub info_ac: SmallVec<[u32; 2]>,
    /// Alternate allele frequencies (`AC / AN`) for each cohort ALT allele (`INFO/AF`).
    pub info_af: SmallVec<[f32; 2]>,
    /// Combined read depth across all samples (`INFO/DP`).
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

    fn from_spanning_variant_with_ploidy(
        &self,
        site: &UnifiedSite,
        span_var: &VariantRecord,
        ploidy: EffectivePloidy,
    ) -> SampleGenotypeCall {
        self.from_variant_record_with_ploidy(site, span_var, ploidy)
    }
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

        let is_called = !gt[0].is_missing() && (gt[1].is_none() || !gt[1].is_missing());
        let ft = if is_called || var.filter != FilterStatus::Pass {
            Some(var.filter)
        } else {
            None
        };

        SampleGenotypeCall {
            gt,
            phased: var.phased && ploidy == EffectivePloidy::Diploid && is_called,
            ft,
            gq: Some(var.gq),
            dp: Some(var.dp),
            min_dp: var.min_dp,
            ad,
            vaf,
            pl,
            ps: if ploidy == EffectivePloidy::Diploid {
                var.ps
            } else {
                None
            },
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
                phased: false,
                ft: None,
                gq: None,
                dp: Some(block.dp),
                min_dp: Some(block.min_dp),
                ad: SmallVec::new(),
                vaf: SmallVec::new(),
                pl,
                ps: None,
            }
        } else {
            SampleGenotypeCall {
                gt: if is_haploid {
                    [GenotypeAllele::REF, GenotypeAllele::NONE]
                } else {
                    [GenotypeAllele::REF, GenotypeAllele::REF]
                },
                phased: block.is_phased() && !is_haploid,
                ft: Some(block.filter_status()),
                gq: Some(block.gq),
                dp: Some(block.dp),
                min_dp: Some(block.min_dp),
                ad: SmallVec::new(),
                vaf: SmallVec::new(),
                pl,
                ps: if !is_haploid { block.phase_set() } else { None },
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
            ft: None,
            gq: None,
            dp: None,
            min_dp: None,
            ad: SmallVec::new(),
            vaf: SmallVec::new(),
            pl,
            ps: None,
        }
    }

    fn from_spanning_variant_with_ploidy(
        &self,
        site: &UnifiedSite,
        span_var: &VariantRecord,
        ploidy: EffectivePloidy,
    ) -> SampleGenotypeCall {
        if ploidy == EffectivePloidy::Zero {
            return self.from_missing_with_ploidy(site, EffectivePloidy::Zero);
        }

        let mut pl = SmallVec::new();
        let (gt, del_local_idx) = project_spanning_variant_pl_with_ploidy(
            span_var,
            site.pos,
            &site.alt_alleles,
            ploidy.as_u8(),
            &mut pl,
        );

        let k_cohort = site.alt_alleles.len();
        let mut ad: SmallVec<[u16; 3]> = SmallVec::new();
        let mut vaf: SmallVec<[f32; 2]> = SmallVec::new();

        if !span_var.ad.is_empty() {
            ad.reserve(1 + k_cohort);
            ad.push(span_var.ad[0]);
            for c_alt in &site.alt_alleles {
                if c_alt.as_slice() == b"*" {
                    let del_ad = del_local_idx
                        .and_then(|idx| span_var.ad.get(idx).copied())
                        .unwrap_or(0);
                    ad.push(del_ad);
                } else {
                    ad.push(0);
                }
            }
        }

        if !span_var.vaf.is_empty() {
            vaf.reserve(k_cohort);
            for c_alt in &site.alt_alleles {
                if c_alt.as_slice() == b"*" {
                    let del_vaf = del_local_idx
                        .and_then(|idx| span_var.vaf.get(idx - 1).copied())
                        .unwrap_or(0.0);
                    vaf.push(del_vaf);
                } else {
                    vaf.push(0.0);
                }
            }
        }

        let is_called = !gt[0].is_missing() && (gt[1].is_none() || !gt[1].is_missing());
        let ft = if is_called || span_var.filter != FilterStatus::Pass {
            Some(span_var.filter)
        } else {
            None
        };

        SampleGenotypeCall {
            gt,
            phased: span_var.phased && ploidy == EffectivePloidy::Diploid && is_called,
            ft,
            gq: Some(span_var.gq),
            dp: Some(span_var.dp),
            min_dp: span_var.min_dp,
            ad,
            vaf,
            pl,
            ps: if ploidy == EffectivePloidy::Diploid {
                span_var.ps
            } else {
                None
            },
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
    genotype_window_with_config(
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        ploidy_context,
        &FilterConfig::default(),
        aggregator,
    )
}

/// Performs a two-pointer forward sweep over all samples in a Micro-Window `[window_start, window_end]`,
/// applying optional target region filtering, sex/PAR/haploid ploidy rules (`ploidy_context`),
/// and site-level `FILTER` / `INFO` aggregation (`filter_config`).
pub fn genotype_window_with_config<A: FormatAggregator>(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
    ploidy_context: Option<(&str, &[String], &PloidyConfig)>,
    filter_config: &FilterConfig,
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

    // Initialize output records and per-site filter tracking
    let mut merged_records: Vec<MergedSiteRecord> = unified_sites
        .into_iter()
        .map(|site| {
            let k = site.alt_alleles.len();
            MergedSiteRecord {
                site,
                filter: SiteFilter::PASS,
                info_ns: 0,
                info_an: 0,
                info_ac: smallvec::smallvec![0; k],
                info_af: smallvec::smallvec![0.0; k],
                info_dp: 0,
                samples: Vec::with_capacity(num_samples),
            }
        })
        .collect();

    // Per-site filter evidence: (saw_pass_variant, saw_low_qual_variant, eligible_samples)
    let mut site_evidence: Vec<(bool, bool, u32)> = vec![(false, false, 0); num_sites];

    // Sweep each sample forward across the sorted `merged_records` using cursors
    // (`var_cursor`, `var_overlap_cursor`, and `ref_cursor`), keeping Sample s's records in L1 cache.
    for (s_idx, sample_buf) in sample_windows.iter().enumerate() {
        let variants = &sample_buf.variants;
        let ref_blocks = &sample_buf.ref_blocks;
        let mut var_cursor = 0usize;
        let mut var_overlap_cursor = 0usize;
        let mut ref_cursor = 0usize;

        for (site_idx, merged) in merged_records.iter_mut().enumerate() {
            let site_pos = merged.site.pos;
            let site_end = merged.site.end_pos();

            // Advance variant cursor to `>= site_pos`
            while var_cursor < variants.len() && variants[var_cursor].pos < site_pos {
                var_cursor += 1;
            }

            // Advance overlap cursor past variants whose reference span ended before `site_pos`
            while var_overlap_cursor < var_cursor
                && variants[var_overlap_cursor].end_pos() < site_pos
            {
                var_overlap_cursor += 1;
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

            // Check if any upstream variant (`pos < site_pos && end_pos >= site_pos`) has a called
            // deletion overlapping `site_pos`.
            let mut active_span_del: Option<(&VariantRecord, EffectivePloidy)> = None;
            for v in &variants[var_overlap_cursor..var_cursor] {
                if v.end_pos() >= site_pos {
                    let v_ploidy = resolve_ploidy(v.is_haploid());
                    if has_called_spanning_deletion(v, site_pos, v_ploidy) {
                        active_span_del = Some((v, v_ploidy));
                    }
                }
            }

            let (call, ploidy) =
                if var_cursor < variants.len() && variants[var_cursor].pos == site_pos {
                    let var = &variants[var_cursor];
                    let ploidy = resolve_ploidy(var.is_haploid());
                    let var_has_called_alt = (0..var.alt_alleles.len())
                        .any(|alt_idx| is_local_allele_called(var, alt_idx + 1, ploidy));

                    if !var_has_called_alt && let Some((span_var, span_ploidy)) = active_span_del {
                        if span_ploidy != EffectivePloidy::Zero {
                            match span_var.filter {
                                FilterStatus::Pass => site_evidence[site_idx].0 = true,
                                FilterStatus::LowQual | FilterStatus::Other => {
                                    site_evidence[site_idx].1 = true
                                }
                                FilterStatus::RefCall => {}
                            }
                        }
                        (
                            aggregator.from_spanning_variant_with_ploidy(
                                &merged.site,
                                span_var,
                                span_ploidy,
                            ),
                            span_ploidy,
                        )
                    } else {
                        if ploidy != EffectivePloidy::Zero {
                            match var.filter {
                                FilterStatus::Pass => site_evidence[site_idx].0 = true,
                                FilterStatus::LowQual | FilterStatus::Other => {
                                    site_evidence[site_idx].1 = true
                                }
                                FilterStatus::RefCall => {}
                            }
                        }
                        let mut call =
                            aggregator.from_variant_record_with_ploidy(&merged.site, var, ploidy);
                        // Compound heterozygote: sample has both a called variant at `site_pos`
                        // and an upstream heterozygous deletion spanning `site_pos` on the other haplotype.
                        if active_span_del.is_some()
                            && ploidy == EffectivePloidy::Diploid
                            && let Some(star_idx) = merged
                                .site
                                .alt_alleles
                                .iter()
                                .position(|a| a.as_slice() == b"*")
                                .map(|i| i + 1)
                            && star_idx < GenotypeAllele::NONE.0 as usize
                        {
                            let star_allele = GenotypeAllele::allele(star_idx as u8);
                            if call.gt[0] == GenotypeAllele::REF {
                                call.gt[0] = star_allele;
                            } else if call.gt[1] == GenotypeAllele::REF {
                                call.gt[1] = star_allele;
                            }
                        }
                        (call, ploidy)
                    }
                } else if let Some((span_var, span_ploidy)) = active_span_del {
                    if span_ploidy != EffectivePloidy::Zero {
                        match span_var.filter {
                            FilterStatus::Pass => site_evidence[site_idx].0 = true,
                            FilterStatus::LowQual | FilterStatus::Other => {
                                site_evidence[site_idx].1 = true
                            }
                            FilterStatus::RefCall => {}
                        }
                    }
                    (
                        aggregator.from_spanning_variant_with_ploidy(
                            &merged.site,
                            span_var,
                            span_ploidy,
                        ),
                        span_ploidy,
                    )
                } else if let Some(agg_block) = aggregate_ref_blocks_with_variants(
                    &ref_blocks[ref_cursor..],
                    &variants[var_overlap_cursor..],
                    site_pos,
                    site_end.min(window_end),
                ) {
                    let ploidy = resolve_ploidy(agg_block.is_haploid());
                    (
                        aggregator.from_ref_block_with_ploidy(&merged.site, &agg_block, ploidy),
                        ploidy,
                    )
                } else {
                    let ploidy = resolve_ploidy(false);
                    (aggregator.from_missing_with_ploidy(&merged.site, ploidy), ploidy)
                };

            if ploidy != EffectivePloidy::Zero {
                site_evidence[site_idx].2 += 1;
            }

            // Update cohort INFO counters (`DP`, `NS`, `AN`, `AC`)
            if let Some(dp) = call.dp {
                merged.info_dp = merged.info_dp.saturating_add(dp as u32);
            }
            let mut sample_has_called_allele = false;
            for g in call.gt {
                if let Some(idx) = g.index() {
                    sample_has_called_allele = true;
                    merged.info_an += 1;
                    if idx >= 1 && (idx - 1) < merged.info_ac.len() {
                        merged.info_ac[idx - 1] += 1;
                    }
                }
            }
            if sample_has_called_allele {
                merged.info_ns += 1;
            }

            merged.samples.push(call);
        }
    }

    // Finalize per-variant `INFO/AF` and site-level `FILTER` (`PASS` or `<REASON>`)
    for (site_idx, merged) in merged_records.iter_mut().enumerate() {
        for (af_slot, &ac) in merged.info_af.iter_mut().zip(merged.info_ac.iter()) {
            *af_slot = compute_af(ac, merged.info_an);
        }

        let (saw_pass, saw_low_qual, eligible_samples) = site_evidence[site_idx];
        let mut filter = SiteFilter::PASS;

        // 1. RefCall: no alternate alleles called across the cohort (`AC=0`), or only `RefCall` records present
        if merged.info_ac.iter().all(|&ac| ac == 0) || (!saw_pass && !saw_low_qual) {
            filter.insert(SiteFilter::REF_CALL);
        }

        // 2. LowQual: triggered only by `LowQual`/`Other` sample records (no `PASS`), or `QUAL < min_qual`
        if (!saw_pass && saw_low_qual)
            || (filter_config.min_qual > 0.0 && merged.site.qual < filter_config.min_qual)
        {
            filter.insert(SiteFilter::LOW_QUAL);
        }

        // 3. LowDP: combined cohort read depth below `min_dp`
        if filter_config.min_dp > 0 && merged.info_dp < filter_config.min_dp {
            filter.insert(SiteFilter::LOW_DP);
        }

        // 4. LowCallRate: fraction of eligible samples with called genotypes below `min_call_rate`
        if filter_config.min_call_rate > 0.0 {
            let call_rate = if eligible_samples > 0 {
                merged.info_ns as f32 / eligible_samples as f32
            } else {
                0.0
            };
            if call_rate + 1e-6 < filter_config.min_call_rate {
                filter.insert(SiteFilter::LOW_CALL_RATE);
            }
        }

        // 5. Homopolymer: multi-allele single-base homopolymer indel stutter ladder (`ALT` + `UNCALLED`)
        if filter_config.max_homopolymer_alleles > 0
            && merged.site.max_homopolymer_indel_alleles() >= filter_config.max_homopolymer_alleles
        {
            filter.insert(SiteFilter::HOMOPOLYMER);
        }

        merged.filter = filter;
    }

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
            phased: true,
            gq: 35,
            dp: 30,
            min_dp: None,
            ad: smallvec![15, 15, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![350, 0, 320, 400, 380, 900],
            ps: Some(1000),
        });
        s0.ref_blocks.push(RefBlock::new_full(
            1001,
            2000,
            32,
            28,
            50,
            500,
            50,
            0,
            FilterStatus::Pass,
            None,
        ));

        // Sample 1: RefBlock covering 900..=1499 (DP=26, MIN_DP=24, GQ=40, PL=[0, 40, 400])
        //           Variant at pos=1500 (A -> G, 1/1, DP=22, PL=[600, 60, 0, 620, 80, 900])
        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks.push(RefBlock::new_full(
            900,
            1499,
            26,
            24,
            40,
            400,
            40,
            0,
            FilterStatus::Pass,
            None,
        ));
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
            min_dp: None,
            ad: smallvec![0, 22, 0],
            vaf: smallvec![1.0, 0.0],
            pl: smallvec![600, 60, 0, 620, 80, 900],
            ps: None,
        });

        let merged = genotype_window(&[s0, s1], 1, 2000, &DefaultDeepVariantAggregator);
        assert_eq!(merged.len(), 2);

        // Site 0: pos=1000 (C -> T)
        let m0 = &merged[0];
        assert_eq!(m0.site.pos, 1000);
        assert_eq!(m0.filter, SiteFilter::PASS);
        assert_eq!(m0.info_ns, 2);
        assert_eq!(m0.info_an, 4);
        assert_eq!(m0.info_ac.as_slice(), &[1]);
        assert_eq!(m0.info_af.as_slice(), &[0.25]);
        assert_eq!(m0.info_dp, 56); // 30 (variant DP) + 26 (RefBlock DP, not MIN_DP=24!)
        // Sample 0 is 0|1 with PS=1000, FT=PASS, PL [350, 0, 320]
        assert_eq!(
            m0.samples[0].gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        );
        assert!(m0.samples[0].phased);
        assert_eq!(m0.samples[0].ft, Some(FilterStatus::Pass));
        assert_eq!(m0.samples[0].ps, Some(1000));
        assert_eq!(m0.samples[0].min_dp, None);
        assert_eq!(m0.samples[0].pl.as_slice(), &[350, 0, 320]);
        assert_eq!(m0.samples[0].ad.as_slice(), &[15, 15]);
        // Sample 1 is interpolated from RefBlock 900..=1499: 0/0 with DP=26, MIN_DP=24, FT=PASS, PL [0, 40, 400]
        assert_eq!(m0.samples[1].gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m0.samples[1].ft, Some(FilterStatus::Pass));
        assert_eq!(m0.samples[1].pl.as_slice(), &[0, 40, 400]);
        assert_eq!(m0.samples[1].dp, Some(26));
        assert_eq!(m0.samples[1].min_dp, Some(24));

        // Site 1: pos=1500 (A -> G)
        let m1 = &merged[1];
        assert_eq!(m1.site.pos, 1500);
        assert_eq!(m1.filter, SiteFilter::PASS);
        assert_eq!(m1.info_ns, 2);
        assert_eq!(m1.info_an, 4);
        assert_eq!(m1.info_ac.as_slice(), &[2]);
        assert_eq!(m1.info_af.as_slice(), &[0.5]);
        assert_eq!(m1.info_dp, 54); // 32 (RefBlock DP) + 22 (variant DP)
        // Sample 0 is interpolated from RefBlock 1001..=2000: 0/0 with DP=32, MIN_DP=28, PL [0, 50, 500]
        assert_eq!(m1.samples[0].gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m1.samples[0].dp, Some(32));
        assert_eq!(m1.samples[0].min_dp, Some(28));
        assert_eq!(m1.samples[0].pl.as_slice(), &[0, 50, 500]);
        // Sample 1 is 1/1 with PL [600, 60, 0]
        assert_eq!(
            m1.samples[1].gt,
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)]
        );
        assert_eq!(m1.samples[1].pl.as_slice(), &[600, 60, 0]);
    }

    #[test]
    fn test_site_filter_reasons_and_cohort_thresholds() {
        // Sample 0:
        // - pos=100: LowQual 0/1 call (QUAL=12.0, DP=8) -> triggers LowQual & LowDP
        // - pos=200: PASS 0/0 call (AC=0 across cohort) -> triggers RefCall
        // - pos=300: PASS 0/1 call (QUAL=50.0, DP=25), while Sample 1 is missing -> triggers LowCallRate when min_call_rate=1.0
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 100,
            qual: 12.0,
            filter: FilterStatus::LowQual,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 12,
            dp: 8,
            min_dp: None,
            ad: smallvec![4, 4, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![120, 0, 100, 150, 130, 300],
            ps: None,
        });
        s0.variants.push(VariantRecord {
            pos: 200,
            qual: 25.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
            phased: false,
            gq: 25,
            dp: 20,
            min_dp: None,
            ad: smallvec![20, 0, 0],
            vaf: smallvec![0.0, 0.0],
            pl: smallvec![0, 25, 250, 30, 260, 300],
            ps: None,
        });
        s0.variants.push(VariantRecord {
            pos: 300,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 45,
            dp: 25,
            min_dp: None,
            ad: smallvec![12, 13, 0],
            vaf: smallvec![0.52, 0.0],
            pl: smallvec![500, 0, 480, 550, 520, 990],
            ps: None,
        });

        // Sample 1 has a RefBlock only for 1..=250 (missing at pos=300) and a homopolymer stutter indel at pos=220
        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks.push(RefBlock::new(1, 219, 6, 30, 300, 30, 0));
        s1.variants.push(VariantRecord {
            pos: 220,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: smallvec![
                AlleleBytes::from_slice(b"CA"),
                AlleleBytes::from_slice(b"CAA")
            ],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 40,
            dp: 22,
            min_dp: None,
            ad: smallvec![10, 9, 3, 0],
            vaf: smallvec![0.4091, 0.1364, 0.0],
            pl: smallvec![350, 0, 320, 360, 340, 700, 400, 380, 720, 900],
            ps: None,
        });
        s1.ref_blocks.push(RefBlock::new(221, 250, 6, 30, 300, 30, 0));
        s0.ref_blocks.push(RefBlock::new(201, 250, 20, 40, 400, 40, 0));

        let filter_cfg = FilterConfig {
            min_qual: 20.0,
            min_dp: 15,
            min_call_rate: 1.0,
            max_homopolymer_alleles: 2,
        };
        let merged = genotype_window_with_config(
            &[s0, s1],
            1,
            1000,
            None,
            None,
            &filter_cfg,
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(merged.len(), 4);

        // pos=100: LowQual + LowDP (DP = 8 + 6 = 14 < 15, QUAL = 12 < 20, no PASS sample)
        assert_eq!(
            merged[0].filter,
            SiteFilter::LOW_QUAL.with(SiteFilter::LOW_DP)
        );
        assert_eq!(merged[0].info_dp, 14);
        assert_eq!(merged[0].info_ns, 2);

        // pos=200: AC=0 -> RefCall (DP = 20 + 6 = 26 >= 15, QUAL = 25 >= 20)
        assert_eq!(merged[1].filter, SiteFilter::REF_CALL);
        assert_eq!(merged[1].info_ac.as_slice(), &[0]);
        assert_eq!(merged[1].info_af.as_slice(), &[0.0]);

        // pos=220: Homopolymer stutter indel (called CA + uncalled CAA -> 2 homopolymer 'A' alleles) -> Homopolymer
        assert_eq!(merged[2].site.pos, 220);
        assert_eq!(merged[2].filter, SiteFilter::HOMOPOLYMER);
        assert_eq!(merged[2].site.alt_alleles.len(), 1);
        assert_eq!(merged[2].site.alt_alleles[0].as_slice(), b"CA");
        assert_eq!(merged[2].site.uncalled_alts.len(), 1);
        assert_eq!(merged[2].site.uncalled_alts[0].as_slice(), b"CAA");

        // pos=300: Sample 1 is missing -> NS=1 out of 2 samples (call_rate=0.5 < 1.0) -> LowCallRate
        assert_eq!(merged[3].filter, SiteFilter::LOW_CALL_RATE);
        assert_eq!(merged[3].info_ns, 1);
        assert_eq!(merged[3].info_an, 2);
        assert_eq!(merged[3].info_ac.as_slice(), &[1]);
        assert_eq!(merged[3].info_af.as_slice(), &[0.5]);
    }

    #[test]
    fn test_pruned_and_trimmed_allele_projects_gt_ad_vaf_pl() {
        // Sample 0 at pos=500 has REF="ACGT", ALT=["GCGT", "A"] (plus implicit `<*>`),
        // with GT=0/1 calling the SNP "GCGT" while the 3bp deletion "A" is uncalled.
        // In its gVCF, alleles are 0="ACGT", 1="GCGT", 2="A", 3="<*>" (10 diploid PLs):
        //   (0,0)=400, (0,1)=0, (1,1)=380,
        //   (0,2)=410, (1,2)=420, (2,2)=800,
        //   (0,3)=430, (1,3)=440, (2,3)=850, (3,3)=990
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 500,
            qual: 48.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGT"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"GCGT"), AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 48,
            dp: 30,
            min_dp: None,
            ad: smallvec![14, 15, 1, 0],
            vaf: smallvec![0.5, 0.0333, 0.0],
            pl: smallvec![400, 0, 380, 410, 420, 800, 430, 440, 850, 990],
            ps: None,
        });

        // Sample 1 has a RefBlock covering ONLY 500..=500 (followed by a gap at 501..=503!).
        // Because the uncalled 3bp deletion "A" is pruned and REF is right-trimmed from "ACGT"
        // to "A" (span 500..=500), Sample 1 is cleanly called 0/0 instead of missing!
        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks.push(RefBlock::new_full(
            500,
            500,
            25,
            25,
            40,
            400,
            40,
            0,
            FilterStatus::Pass,
            None,
        ));

        let merged = genotype_window(&[s0, s1], 1, 1000, &DefaultDeepVariantAggregator);
        assert_eq!(merged.len(), 1);
        let m = &merged[0];
        assert_eq!(m.site.pos, 500);
        assert_eq!(m.site.ref_allele.as_slice(), b"A");
        assert_eq!(m.site.alt_alleles.len(), 1);
        assert_eq!(m.site.alt_alleles[0].as_slice(), b"G");
        assert_eq!(m.info_ac.as_slice(), &[1]);
        assert_eq!(m.info_an, 4);

        // Sample 0's "GCGT" (with sample_ref="ACGT") matches cohort_alt="G" (with cohort_ref="A")
        assert_eq!(
            m.samples[0].gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        );
        assert_eq!(m.samples[0].ad.as_slice(), &[14, 15]);
        assert_eq!(m.samples[0].vaf.as_slice(), &[0.5]);
        assert_eq!(m.samples[0].pl.as_slice(), &[400, 0, 380]);

        // Sample 1 is 0/0 with 3 biallelic PLs (not 6!)
        assert_eq!(m.samples[1].gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m.samples[1].pl.as_slice(), &[0, 40, 400]);
    }

    #[test]
    fn test_spanning_deletions_and_overlapping_variants() {
        // Sample 0: het 3bp deletion at pos=1000 (REF="ACGT", ALT=["A"], spans 1000..=1003, GT=0/1)
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 1000,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGT"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 48,
            dp: 30,
            min_dp: None,
            ad: smallvec![15, 15, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![400, 0, 380, 420, 430, 900],
            ps: Some(1000),
        });

        // Sample 1: RefBlock 900..=1001, SNP at pos=1002 (G->T, GT=0/1), RefBlock 1003..=1100
        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks.push(RefBlock::new_full(
            900,
            1001,
            30,
            28,
            50,
            500,
            50,
            0,
            FilterStatus::Pass,
            None,
        ));
        s1.variants.push(VariantRecord {
            pos: 1002,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 45,
            dp: 26,
            min_dp: None,
            ad: smallvec![13, 13, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![350, 0, 320, 400, 380, 900],
            ps: None,
        });
        s1.ref_blocks.push(RefBlock::new_full(
            1003,
            1100,
            32,
            29,
            48,
            480,
            48,
            0,
            FilterStatus::Pass,
            None,
        ));

        // Sample 2: hom-alt 3bp deletion at pos=1000 (REF="ACGT", ALT=["A"], GT=1/1)
        let mut s2 = PackedWindowBuffer::new();
        s2.variants.push(VariantRecord {
            pos: 1000,
            qual: 80.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGT"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            gq: 60,
            dp: 28,
            min_dp: None,
            ad: smallvec![0, 28, 0],
            vaf: smallvec![1.0, 0.0],
            pl: smallvec![800, 80, 0, 820, 90, 990],
            ps: None,
        });

        // Sample 3: compound heterozygote (het deletion at 1000 + het SNP at 1002 on the other haplotype)
        let mut s3 = PackedWindowBuffer::new();
        s3.variants.push(VariantRecord {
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
        });
        s3.variants.push(VariantRecord {
            pos: 1002,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 40,
            dp: 24,
            min_dp: None,
            ad: smallvec![0, 12, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![300, 0, 280, 330, 310, 750],
            ps: None,
        });

        let merged = genotype_window(&[s0, s1, s2, s3], 1, 2000, &DefaultDeepVariantAggregator);
        assert_eq!(merged.len(), 2);

        // Site 0: pos=1000 (REF="ACGT", ALT=["A"])
        let m0 = &merged[0];
        assert_eq!(m0.site.pos, 1000);
        assert_eq!(m0.site.ref_allele.as_slice(), b"ACGT");
        assert_eq!(m0.site.alt_alleles.len(), 1);
        assert_eq!(m0.site.alt_alleles[0].as_slice(), b"A");
        assert_eq!(m0.info_ns, 4);
        assert_eq!(m0.info_an, 8);
        assert_eq!(m0.info_ac.as_slice(), &[4]);
        // Sample 1 is called 0/0 across 1000..=1003 (bridged across its SNP at 1002!)
        assert_eq!(m0.samples[1].gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m0.samples[1].dp, Some(26));
        assert_eq!(m0.samples[1].min_dp, Some(26));
        assert_eq!(m0.samples[1].gq, Some(45));
        assert_eq!(m0.samples[1].pl.as_slice(), &[0, 48, 480]);

        // Site 1: pos=1002 (REF="G", ALT=["T", "*"])
        let m1 = &merged[1];
        assert_eq!(m1.site.pos, 1002);
        assert_eq!(m1.site.ref_allele.as_slice(), b"G");
        assert_eq!(m1.site.alt_alleles.len(), 2);
        assert_eq!(m1.site.alt_alleles[0].as_slice(), b"T");
        assert_eq!(m1.site.alt_alleles[1].as_slice(), b"*");
        assert_eq!(m1.info_ns, 4);
        assert_eq!(m1.info_an, 8);
        assert_eq!(m1.info_ac.as_slice(), &[2, 4]); // 2 copies of T, 4 copies of *

        // Sample 0 at pos=1002: phased 0|2 (REF|*) with PS=1000, AD=[15,0,15], VAF=[0.0,0.5], PL=[400,420,900,0,430,380]
        assert_eq!(
            m1.samples[0].gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(2)]
        );
        assert!(m1.samples[0].phased);
        assert_eq!(m1.samples[0].ps, Some(1000));
        assert_eq!(m1.samples[0].ad.as_slice(), &[15, 0, 15]);
        assert_eq!(m1.samples[0].vaf.as_slice(), &[0.0, 0.5]);
        assert_eq!(m1.samples[0].pl.as_slice(), &[400, 420, 900, 0, 430, 380]);

        // Sample 1 at pos=1002: 0/1 (REF/T)
        assert_eq!(
            m1.samples[1].gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        );
        assert_eq!(m1.samples[1].ad.as_slice(), &[13, 13, 0]);
        assert_eq!(m1.samples[1].pl.as_slice(), &[350, 0, 320, 400, 380, 900]);

        // Sample 2 at pos=1002: 2/2 (*/*) with AD=[0,0,28], VAF=[0.0,1.0], PL=[800,820,990,80,90,0]
        assert_eq!(
            m1.samples[2].gt,
            [GenotypeAllele::allele(2), GenotypeAllele::allele(2)]
        );
        assert_eq!(m1.samples[2].ad.as_slice(), &[0, 0, 28]);
        assert_eq!(m1.samples[2].vaf.as_slice(), &[0.0, 1.0]);
        assert_eq!(m1.samples[2].pl.as_slice(), &[800, 820, 990, 80, 90, 0]);

        // Sample 3 at pos=1002: compound heterozygote 2/1 (*/T)
        assert_eq!(
            m1.samples[3].gt,
            [GenotypeAllele::allele(2), GenotypeAllele::allele(1)]
        );
    }
}
