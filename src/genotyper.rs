use crate::index::TargetInterval;
use crate::pl::{
    aggregate_ref_blocks_with_variants, allele_deletes_pos, allele_matches_padded,
    diploid_pl_count, diploid_pl_index, haploid_pl_count, project_ref_block_pl_with_ploidy,
    project_spanning_variant_pl_with_ploidy, project_variant_record_pl_with_ploidy,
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
    /// Minimum maximum per-allele Phred quality (`INFO/AQ`) required for `PASS` (`0` = disabled, default `0`).
    pub min_aq: u32,
}

impl Default for FilterConfig {
    fn default() -> Self {
        Self {
            min_qual: 0.0,
            min_dp: 0,
            min_call_rate: 0.0,
            max_homopolymer_alleles: 2,
            min_aq: 0,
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

/// BCF v2.2 `Int16` missing sentinel (`-32768`, `0x8000` as `u16`).
pub const BCF_U16_MISSING: u16 = 0x8000;
/// BCF v2.2 `Int16` end-of-vector sentinel (`-32767`, `0x8001` as `u16`).
pub const BCF_U16_EOV: u16 = 0x8001;
/// Sentinel in `SampleColumns::ft` indicating missing (`None` / `.`).
pub const SOA_FT_MISSING: u8 = u8::MAX;

/// Structure-of-Arrays (SoA) per-sample genotype column storage for a [`MergedSiteRecord`].
///
/// Storing sample `FORMAT` fields in contiguous columnar buffers matches BCF v2.2's on-disk
/// columnar layout directly, eliminates per-sample heap indirections, and enables SIMD
/// auto-vectorization for width detection, narrowing, and serialization.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleColumns {
    pub num_samples: usize,
    pub ad_stride: usize,
    pub vaf_stride: usize,
    pub pl_stride: usize,
    pub gt0: Vec<GenotypeAllele>,
    pub gt1: Vec<GenotypeAllele>,
    pub phased: Vec<u8>,
    pub ft: Vec<u8>,
    pub gq: Vec<i16>,
    pub dp: Vec<i32>,
    pub min_dp: Vec<i32>,
    pub ps: Vec<i32>,
    pub ad_data: Vec<u16>,
    pub ad_len: Vec<u8>,
    pub vaf_data: Vec<f32>,
    pub vaf_len: Vec<u8>,
    pub pl_data: Vec<u16>,
    pub pl_len: Vec<u16>,
    pub has_ps: bool,
    pub max_ploidy: u8,
    pub max_ad_len: usize,
    pub max_vaf_len: usize,
    pub max_pl_len: usize,
    pub max_ft_len: usize,
}

impl SampleColumns {
    pub fn with_capacity(num_samples: usize, num_alts: usize) -> Self {
        let total_alleles = 1 + num_alts;
        let ad_stride = total_alleles;
        let vaf_stride = num_alts;
        let pl_stride = diploid_pl_count(total_alleles);
        Self {
            num_samples: 0,
            ad_stride,
            vaf_stride,
            pl_stride,
            gt0: Vec::with_capacity(num_samples),
            gt1: Vec::with_capacity(num_samples),
            phased: Vec::with_capacity(num_samples),
            ft: Vec::with_capacity(num_samples),
            gq: Vec::with_capacity(num_samples),
            dp: Vec::with_capacity(num_samples),
            min_dp: Vec::with_capacity(num_samples),
            ps: Vec::with_capacity(num_samples),
            ad_data: Vec::with_capacity(num_samples * ad_stride),
            ad_len: Vec::with_capacity(num_samples),
            vaf_data: Vec::with_capacity(num_samples * vaf_stride),
            vaf_len: Vec::with_capacity(num_samples),
            pl_data: Vec::with_capacity(num_samples * pl_stride),
            pl_len: Vec::with_capacity(num_samples),
            has_ps: false,
            max_ploidy: 1,
            max_ad_len: 1,
            max_vaf_len: 1,
            max_pl_len: 1,
            max_ft_len: 1,
        }
    }

    pub fn from_calls(num_alts: usize, calls: Vec<SampleGenotypeCall>) -> Self {
        let max_ad = calls.iter().map(|c| c.ad.len()).max().unwrap_or(0);
        let max_vaf = calls.iter().map(|c| c.vaf.len()).max().unwrap_or(0);
        let max_pl = calls.iter().map(|c| c.pl.len()).max().unwrap_or(0);
        let mut cols = Self::with_capacity(calls.len(), num_alts);
        cols.ad_stride = cols.ad_stride.max(max_ad);
        cols.vaf_stride = cols.vaf_stride.max(max_vaf);
        cols.pl_stride = cols.pl_stride.max(max_pl);
        cols.ad_data.reserve(calls.len() * cols.ad_stride);
        cols.vaf_data.reserve(calls.len() * cols.vaf_stride);
        cols.pl_data.reserve(calls.len() * cols.pl_stride);
        for call in calls {
            cols.push(call);
        }
        cols
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.num_samples
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.num_samples == 0
    }

    #[cold]
    fn widen_u16_stride(
        data: &mut Vec<u16>,
        lengths: &[usize],
        old_stride: usize,
        new_stride: usize,
    ) {
        let n = lengths.len();
        let mut widened = Vec::with_capacity((n + 1) * new_stride);
        for (i, &len) in lengths.iter().enumerate() {
            if old_stride > 0 {
                let row = &data[i * old_stride..(i + 1) * old_stride];
                widened.extend_from_slice(row);
            } else if len == 0 {
                widened.push(BCF_U16_MISSING);
            }
            let start_fill = old_stride.max(usize::from(len == 0));
            for _ in start_fill..new_stride {
                widened.push(BCF_U16_EOV);
            }
        }
        *data = widened;
    }

    #[cold]
    fn widen_f32_stride(data: &mut Vec<f32>, n: usize, old_stride: usize, new_stride: usize) {
        let mut widened = Vec::with_capacity((n + 1) * new_stride);
        for i in 0..n {
            if old_stride > 0 {
                widened.extend_from_slice(&data[i * old_stride..(i + 1) * old_stride]);
            }
            widened.resize(widened.len() + (new_stride - old_stride), 0.0);
        }
        *data = widened;
    }

    pub fn push(&mut self, call: SampleGenotypeCall) {
        let ad_len = call.ad.len();
        if ad_len > self.ad_stride {
            let lengths: Vec<usize> = self.ad_len.iter().map(|&l| l as usize).collect();
            Self::widen_u16_stride(&mut self.ad_data, &lengths, self.ad_stride, ad_len);
            self.ad_stride = ad_len;
        }
        let vaf_len = call.vaf.len();
        if vaf_len > self.vaf_stride {
            Self::widen_f32_stride(&mut self.vaf_data, self.num_samples, self.vaf_stride, vaf_len);
            self.vaf_stride = vaf_len;
        }
        let pl_len = call.pl.len();
        if pl_len > self.pl_stride {
            let lengths: Vec<usize> = self.pl_len.iter().map(|&l| l as usize).collect();
            Self::widen_u16_stride(&mut self.pl_data, &lengths, self.pl_stride, pl_len);
            self.pl_stride = pl_len;
        }

        self.gt0.push(call.gt[0]);
        self.gt1.push(call.gt[1]);
        self.phased.push(u8::from(call.phased));
        if !call.gt[1].is_none() {
            self.max_ploidy = 2;
        }

        match call.ft {
            Some(ft) => {
                self.ft.push(ft as u8);
                self.max_ft_len = self.max_ft_len.max(ft.as_bytes().len());
            }
            None => self.ft.push(SOA_FT_MISSING),
        }

        self.gq.push(call.gq.map_or(i16::MIN, i16::from));
        self.dp.push(call.dp.map_or(i32::MIN, i32::from));
        self.min_dp.push(call.min_dp.map_or(i32::MIN, i32::from));
        if let Some(ps) = call.ps {
            self.has_ps = true;
            self.ps.push(ps.min(i32::MAX as u32) as i32);
        } else {
            self.ps.push(i32::MIN);
        }

        // AD (clamped to i16::MAX = 32767 so bit 15 stays reserved for BCF Missing/EOV sentinels)
        self.ad_len.push(u8::try_from(ad_len).unwrap_or(u8::MAX));
        self.max_ad_len = self.max_ad_len.max(ad_len);
        if self.ad_stride > 0 {
            if ad_len == 0 {
                self.ad_data.push(BCF_U16_MISSING);
                for _ in 1..self.ad_stride {
                    self.ad_data.push(BCF_U16_EOV);
                }
            } else {
                for &v in &call.ad {
                    self.ad_data.push(v.min(i16::MAX as u16));
                }
                for _ in ad_len..self.ad_stride {
                    self.ad_data.push(BCF_U16_EOV);
                }
            }
        }

        // VAF
        self.vaf_len.push(u8::try_from(vaf_len).unwrap_or(u8::MAX));
        self.max_vaf_len = self.max_vaf_len.max(vaf_len);
        if self.vaf_stride > 0 {
            self.vaf_data.extend_from_slice(&call.vaf);
            for _ in vaf_len..self.vaf_stride {
                self.vaf_data.push(0.0);
            }
        }

        // PL (clamped to i16::MAX = 32767 so bit 15 stays reserved for BCF Missing/EOV sentinels)
        self.pl_len.push(u16::try_from(pl_len).unwrap_or(u16::MAX));
        self.max_pl_len = self.max_pl_len.max(pl_len);
        if self.pl_stride > 0 {
            if pl_len == 0 {
                self.pl_data.push(BCF_U16_MISSING);
                for _ in 1..self.pl_stride {
                    self.pl_data.push(BCF_U16_EOV);
                }
            } else {
                for &v in &call.pl {
                    self.pl_data.push(v.min(i16::MAX as u16));
                }
                for _ in pl_len..self.pl_stride {
                    self.pl_data.push(BCF_U16_EOV);
                }
            }
        }

        self.num_samples += 1;
    }

    #[inline]
    pub fn ad_slice(&self, idx: usize) -> &[u16] {
        let len = self.ad_len[idx] as usize;
        let base = idx * self.ad_stride;
        &self.ad_data[base..base + len]
    }

    #[inline]
    pub fn vaf_slice(&self, idx: usize) -> &[f32] {
        let len = self.vaf_len[idx] as usize;
        let base = idx * self.vaf_stride;
        &self.vaf_data[base..base + len]
    }

    #[inline]
    pub fn pl_slice(&self, idx: usize) -> &[u16] {
        let len = self.pl_len[idx] as usize;
        let base = idx * self.pl_stride;
        &self.pl_data[base..base + len]
    }

    pub fn get(&self, idx: usize) -> SampleGenotypeCall {
        let ft = if self.ft[idx] == SOA_FT_MISSING {
            None
        } else {
            Some(FilterStatus::from_u8(self.ft[idx]))
        };
        let gq = if self.gq[idx] == i16::MIN {
            None
        } else {
            Some(self.gq[idx] as u8)
        };
        let dp = if self.dp[idx] == i32::MIN {
            None
        } else {
            Some(self.dp[idx] as u16)
        };
        let min_dp = if self.min_dp[idx] == i32::MIN {
            None
        } else {
            Some(self.min_dp[idx] as u16)
        };
        let ps = if self.ps[idx] == i32::MIN {
            None
        } else {
            Some(self.ps[idx] as u32)
        };
        SampleGenotypeCall {
            gt: [self.gt0[idx], self.gt1[idx]],
            phased: self.phased[idx] != 0,
            ft,
            gq,
            dp,
            min_dp,
            ad: SmallVec::from_slice(self.ad_slice(idx)),
            vaf: SmallVec::from_slice(self.vaf_slice(idx)),
            pl: SmallVec::from_slice(self.pl_slice(idx)),
            ps,
        }
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = SampleGenotypeCall> + '_ {
        (0..self.num_samples).map(|i| self.get(i))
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
    /// Phred-scaled per-allele quality scores (`INFO/AQ`) for each cohort ALT allele.
    pub info_aq: SmallVec<[u32; 2]>,
    /// Combined read depth across all samples (`INFO/DP`).
    pub info_dp: u32,
    /// Per-sample genotype calls (`len == num_samples`) stored in SIMD-friendly SoA columns.
    pub samples: SampleColumns,
}

impl MergedSiteRecord {
    /// Reconstructs the [`SampleGenotypeCall`] for sample `idx`.
    #[inline]
    pub fn sample(&self, idx: usize) -> SampleGenotypeCall {
        self.samples.get(idx)
    }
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

#[inline]
fn canonicalize_gt_and_ps(
    gt: &mut [GenotypeAllele; 2],
    phased: &mut bool,
    ps: &mut Option<u32>,
    ploidy: EffectivePloidy,
) {
    let is_called = !gt[0].is_missing() && (gt[1].is_none() || !gt[1].is_missing());
    if ploidy != EffectivePloidy::Diploid || !is_called {
        *phased = false;
        *ps = None;
    }
    if !*phased {
        *ps = None;
        if !gt[1].is_none() && !gt[0].is_missing() && !gt[1].is_missing() && gt[0].0 > gt[1].0 {
            gt.swap(0, 1);
        }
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
        let mut gt = project_variant_record_pl_with_ploidy(
            var,
            &site.ref_allele,
            &site.alt_alleles,
            ploidy.as_u8(),
            &mut pl,
        );
        let mut phased = var.phased;
        let mut ps = var.ps;
        canonicalize_gt_and_ps(&mut gt, &mut phased, &mut ps, ploidy);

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
            phased,
            ft,
            gq: Some(var.gq),
            dp: Some(var.dp),
            min_dp: var.min_dp,
            ad,
            vaf,
            pl,
            ps,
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
                ft: if block.filter_status() != FilterStatus::Pass {
                    Some(block.filter_status())
                } else {
                    None
                },
                gq: if block.has_gq() { Some(block.gq) } else { None },
                dp: Some(block.dp),
                min_dp: Some(block.min_dp),
                ad: SmallVec::new(),
                vaf: SmallVec::new(),
                pl,
                ps: None,
            }
        } else {
            let mut gt = if is_haploid {
                [GenotypeAllele::REF, GenotypeAllele::NONE]
            } else {
                [GenotypeAllele::REF, GenotypeAllele::REF]
            };
            let mut phased = block.is_phased();
            let mut ps = block.phase_set();
            canonicalize_gt_and_ps(&mut gt, &mut phased, &mut ps, ploidy);
            SampleGenotypeCall {
                gt,
                phased,
                ft: Some(block.filter_status()),
                gq: Some(block.gq),
                dp: Some(block.dp),
                min_dp: Some(block.min_dp),
                ad: SmallVec::new(),
                vaf: SmallVec::new(),
                pl,
                ps,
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
        let (mut gt, del_local_idx) = project_spanning_variant_pl_with_ploidy(
            span_var,
            site.pos,
            &site.alt_alleles,
            ploidy.as_u8(),
            &mut pl,
        );
        let mut phased = span_var.phased;
        let mut ps = span_var.ps;
        canonicalize_gt_and_ps(&mut gt, &mut phased, &mut ps, ploidy);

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
            phased,
            ft,
            gq: Some(span_var.gq),
            dp: Some(span_var.dp),
            min_dp: span_var.min_dp,
            ad,
            vaf,
            pl,
            ps,
        }
    }
}

#[inline]
fn record_site_evidence(
    evidence: &mut (bool, bool, u32),
    filter: FilterStatus,
    ploidy: EffectivePloidy,
) {
    if ploidy == EffectivePloidy::Zero {
        return;
    }
    match filter {
        FilterStatus::Pass => evidence.0 = true,
        FilterStatus::LowQual | FilterStatus::Other => evidence.1 = true,
        FilterStatus::RefCall | FilterStatus::NoCall => {}
    }
}

/// Reconciles an uncalled (`0/0` or `./.`) `VariantRecord` at `site.pos` whose reference span is
/// shorter than the cohort's multi-base `REF` span (`var.end_pos() < site.end_pos()`), bridging
/// downstream `RefBlock`s and `VariantRecord`s across `[site.pos, site.end_pos().min(window_end)]`.
fn reconcile_short_uncalled_span(
    call: &mut SampleGenotypeCall,
    site: &UnifiedSite,
    var: &VariantRecord,
    ploidy: EffectivePloidy,
    ref_blocks_tail: &[RefBlock],
    variants_tail: &[VariantRecord],
    window_end: u32,
) {
    let agg_block = aggregate_ref_blocks_with_variants(
        ref_blocks_tail,
        variants_tail,
        site.pos,
        site.end_pos().min(window_end),
    );

    if agg_block.is_none_or(|agg| agg.is_missing()) {
        call.gt = if ploidy == EffectivePloidy::Haploid {
            [GenotypeAllele::MISSING, GenotypeAllele::NONE]
        } else {
            [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
        };
        call.phased = false;
        call.ps = None;
        if agg_block.is_none_or(|agg| !agg.has_gq()) {
            call.gq = None;
        }
    }

    if let Some(agg) = agg_block {
        call.dp = Some(call.dp.unwrap_or(agg.dp).min(agg.dp));
        call.min_dp = Some(call.min_dp.unwrap_or(agg.min_dp).min(agg.min_dp));
        if agg.has_gq() {
            call.gq = call.gq.map(|g| g.min(agg.gq));
        }

        let total_alleles = 1 + site.alt_alleles.len();
        if ploidy == EffectivePloidy::Diploid && call.pl.len() == diploid_pl_count(total_alleles) {
            let mut allele_present: SmallVec<[bool; 8]> = SmallVec::with_capacity(total_alleles);
            allele_present.push(true); // REF
            for c_alt in &site.alt_alleles {
                let present = var.alt_alleles.iter().any(|s_alt| {
                    allele_matches_padded(&var.ref_allele, s_alt, &site.ref_allele, c_alt)
                });
                allele_present.push(present);
            }

            if allele_present[1..].iter().any(|&p| !p) {
                for k in 1..total_alleles {
                    for j in 0..=k {
                        if !allele_present[j] || !allele_present[k] {
                            let idx = diploid_pl_index(j, k);
                            if call.pl[idx] == 990 {
                                call.pl[idx] = if j == 0 { agg.pl_01 } else { agg.pl_11 };
                            }
                        }
                    }
                }
            }

            if agg.pl_00 > call.pl[0] {
                call.pl[0] = agg.pl_00;
                if let Some(&min_pl) = call.pl.iter().min() {
                    if min_pl > 0 {
                        for p in &mut call.pl {
                            *p -= min_pl;
                        }
                    }
                }
            }
        }
    }
}

/// Combines a local called `VariantRecord` at `site.pos` with an upstream spanning deletion
/// (`span_var`) into a compound heterozygote call (`*`), updating `AD`, `VAF`, `GQ`, and
/// ensuring `PS` and allele ordering consistency.
fn merge_compound_het_spanning_del(
    call: &mut SampleGenotypeCall,
    site: &UnifiedSite,
    var: &VariantRecord,
    span_var: &VariantRecord,
    span_ploidy: EffectivePloidy,
    ploidy: EffectivePloidy,
) {
    if ploidy != EffectivePloidy::Diploid {
        return;
    }
    let Some(star_idx) = site
        .alt_alleles
        .iter()
        .position(|a| a.as_slice() == b"*")
        .map(|i| i + 1)
    else {
        return;
    };
    if star_idx >= GenotypeAllele::NONE.0 as usize {
        return;
    }

    let mut del_local_idx: Option<usize> = None;
    for (s_idx, s_alt) in span_var.alt_alleles.iter().enumerate() {
        let local_idx = s_idx + 1;
        if allele_deletes_pos(span_var.pos, &span_var.ref_allele, s_alt, site.pos)
            && is_local_allele_called(span_var, local_idx, span_ploidy)
        {
            del_local_idx = Some(local_idx);
            break;
        }
    }

    if let Some(d_idx) = del_local_idx {
        if !call.ad.is_empty() && star_idx < call.ad.len() {
            if let Some(&del_ad) = span_var.ad.get(d_idx) {
                call.ad[star_idx] = del_ad;
            }
        }
        if !call.vaf.is_empty() && (star_idx - 1) < call.vaf.len() {
            if let Some(&del_vaf) = span_var.vaf.get(d_idx - 1) {
                call.vaf[star_idx - 1] = del_vaf;
            }
        }
    }
    call.gq = call.gq.map(|g| g.min(span_var.gq));

    let star_allele = GenotypeAllele::allele(star_idx as u8);
    let var_ref_hap0 = call.gt[0] == GenotypeAllele::REF && call.gt[1] != GenotypeAllele::REF;
    let var_ref_hap1 = call.gt[1] == GenotypeAllele::REF && call.gt[0] != GenotypeAllele::REF;
    let span_ref_hap0 =
        span_var.gt[0] == GenotypeAllele::REF && span_var.gt[1] != GenotypeAllele::REF;
    let span_ref_hap1 =
        span_var.gt[1] == GenotypeAllele::REF && span_var.gt[0] != GenotypeAllele::REF;
    let opposite_haps = (var_ref_hap0 && span_ref_hap1) || (var_ref_hap1 && span_ref_hap0);
    let phase_compatible = call.phased
        && span_var.phased
        && var.ps.is_some()
        && var.ps == span_var.ps
        && opposite_haps;

    if call.gt[0] == GenotypeAllele::REF {
        call.gt[0] = star_allele;
    } else if call.gt[1] == GenotypeAllele::REF {
        call.gt[1] = star_allele;
    } else {
        return;
    }

    if phase_compatible {
        call.phased = true;
        call.ps = var.ps;
    } else {
        call.phased = false;
        call.ps = None;
        canonicalize_gt_and_ps(&mut call.gt, &mut call.phased, &mut call.ps, ploidy);
    }
}

/// Computes the per-allele Phred-scaled quality (`AQ`) contribution of a single sample `call`
/// for each alternate allele `a in 1..=num_cohort_alts`:
/// `AQ_s(a) = max(0, min_{g not containing a} PL_s(g) - min_{g containing a} PL_s(g))`.
///
/// Missing sample genotypes (`./.` or `.`) always contribute `0` so uncertain `<*>` reference
/// blocks cannot falsely inflate `INFO/AQ` for cohort alternate alleles.
fn compute_sample_allele_aq(
    call: &SampleGenotypeCall,
    num_cohort_alts: usize,
) -> SmallVec<[u32; 2]> {
    let mut out = smallvec::smallvec![0u32; num_cohort_alts];
    if num_cohort_alts == 0
        || call.gt[0].is_missing()
        || (!call.is_haploid() && call.gt[1].is_missing())
    {
        return out;
    }

    let total_alleles = 1 + num_cohort_alts;
    if call.is_haploid() {
        if call.pl.len() == haploid_pl_count(total_alleles) && call.pl.iter().any(|&p| p > 0) {
            for a in 1..total_alleles {
                let with_a = call.pl[a];
                let without_a = (0..total_alleles)
                    .filter(|&i| i != a)
                    .map(|i| call.pl[i])
                    .min()
                    .unwrap_or(0);
                out[a - 1] = without_a.saturating_sub(with_a) as u32;
            }
        }
    } else if call.pl.len() == diploid_pl_count(total_alleles) && call.pl.iter().any(|&p| p > 0) {
        for a in 1..total_alleles {
            let mut min_with_a = u16::MAX;
            let mut min_without_a = u16::MAX;
            for k in 0..total_alleles {
                for j in 0..=k {
                    let p = call.pl[diploid_pl_index(j, k)];
                    if j == a || k == a {
                        min_with_a = min_with_a.min(p);
                    } else {
                        min_without_a = min_without_a.min(p);
                    }
                }
            }
            if min_with_a < u16::MAX && min_without_a < u16::MAX {
                out[a - 1] = min_without_a.saturating_sub(min_with_a) as u32;
            }
        }
    }
    out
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
                info_aq: smallvec::smallvec![0; k],
                info_dp: 0,
                samples: SampleColumns::with_capacity(num_samples, k),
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
                        record_site_evidence(&mut site_evidence[site_idx], span_var.filter, span_ploidy);
                        (
                            aggregator.from_spanning_variant_with_ploidy(
                                &merged.site,
                                span_var,
                                span_ploidy,
                            ),
                            span_ploidy,
                        )
                    } else {
                        record_site_evidence(&mut site_evidence[site_idx], var.filter, ploidy);
                        let mut call =
                            aggregator.from_variant_record_with_ploidy(&merged.site, var, ploidy);
                        if !var_has_called_alt && var.end_pos() < site_end {
                            reconcile_short_uncalled_span(
                                &mut call,
                                &merged.site,
                                var,
                                ploidy,
                                &ref_blocks[ref_cursor..],
                                &variants[var_overlap_cursor..],
                                window_end,
                            );
                        }
                        if var_has_called_alt
                            && let Some((span_var, span_ploidy)) = active_span_del
                        {
                            merge_compound_het_spanning_del(
                                &mut call,
                                &merged.site,
                                var,
                                span_var,
                                span_ploidy,
                                ploidy,
                            );
                        }
                        (call, ploidy)
                    }
                } else if let Some((span_var, span_ploidy)) = active_span_del {
                    record_site_evidence(&mut site_evidence[site_idx], span_var.filter, span_ploidy);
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

            if call.pl.first().copied().unwrap_or(0) > 0 {
                let sample_aq = compute_sample_allele_aq(&call, merged.info_aq.len());
                for (aq_slot, &s_aq) in merged.info_aq.iter_mut().zip(sample_aq.iter()) {
                    *aq_slot = (*aq_slot).max(s_aq);
                }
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

        // 2. LowQual: triggered only by `LowQual`/`Other` sample records (no `PASS`), `QUAL < min_qual`, or `max(AQ) < min_aq`
        let max_aq = merged.info_aq.iter().copied().max().unwrap_or(0);
        if (!saw_pass && saw_low_qual)
            || (filter_config.min_qual > 0.0 && merged.site.qual < filter_config.min_qual)
            || (filter_config.min_aq > 0 && max_aq < filter_config.min_aq)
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
        let m0_s0 = m0.samples.get(0);
        assert_eq!(m0_s0.gt, [GenotypeAllele::REF, GenotypeAllele::allele(1)]);
        assert!(m0_s0.phased);
        assert_eq!(m0_s0.ft, Some(FilterStatus::Pass));
        assert_eq!(m0_s0.ps, Some(1000));
        assert_eq!(m0_s0.min_dp, None);
        assert_eq!(m0_s0.pl.as_slice(), &[350, 0, 320]);
        assert_eq!(m0_s0.ad.as_slice(), &[15, 15]);
        // Sample 1 is interpolated from RefBlock 900..=1499: 0/0 with DP=26, MIN_DP=24, FT=PASS, PL [0, 40, 400]
        let m0_s1 = m0.samples.get(1);
        assert_eq!(m0_s1.gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m0_s1.ft, Some(FilterStatus::Pass));
        assert_eq!(m0_s1.pl.as_slice(), &[0, 40, 400]);
        assert_eq!(m0_s1.dp, Some(26));
        assert_eq!(m0_s1.min_dp, Some(24));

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
        let m1_s0 = m1.samples.get(0);
        assert_eq!(m1_s0.gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m1_s0.dp, Some(32));
        assert_eq!(m1_s0.min_dp, Some(28));
        assert_eq!(m1_s0.pl.as_slice(), &[0, 50, 500]);
        // Sample 1 is 1/1 with PL [600, 60, 0]
        let m1_s1 = m1.samples.get(1);
        assert_eq!(
            m1_s1.gt,
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)]
        );
        assert_eq!(m1_s1.pl.as_slice(), &[600, 60, 0]);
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
            min_aq: 0,
        };
        let samples = [s0, s1];
        let merged = genotype_window_with_config(
            &samples,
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
        assert_eq!(merged[0].info_aq.as_slice(), &[120]);

        // pos=200: AC=0 -> RefCall (DP = 20 + 6 = 26 >= 15, QUAL = 25 >= 20)
        assert_eq!(merged[1].filter, SiteFilter::REF_CALL);
        assert_eq!(merged[1].info_ac.as_slice(), &[0]);
        assert_eq!(merged[1].info_af.as_slice(), &[0.0]);
        assert_eq!(merged[1].info_aq.as_slice(), &[0]);

        // pos=220: Homopolymer stutter indel (called CA + uncalled CAA -> 2 homopolymer 'A' alleles) -> Homopolymer
        assert_eq!(merged[2].site.pos, 220);
        assert_eq!(merged[2].filter, SiteFilter::HOMOPOLYMER);
        assert_eq!(merged[2].site.alt_alleles.len(), 1);
        assert_eq!(merged[2].site.alt_alleles[0].as_slice(), b"CA");
        assert_eq!(merged[2].site.uncalled_alts.len(), 1);
        assert_eq!(merged[2].site.uncalled_alts[0].as_slice(), b"CAA");
        assert_eq!(merged[2].info_aq.as_slice(), &[350]);

        // pos=300: Sample 1 is missing -> NS=1 out of 2 samples (call_rate=0.5 < 1.0) -> LowCallRate
        assert_eq!(merged[3].filter, SiteFilter::LOW_CALL_RATE);
        assert_eq!(merged[3].info_ns, 1);
        assert_eq!(merged[3].info_an, 2);
        assert_eq!(merged[3].info_ac.as_slice(), &[1]);
        assert_eq!(merged[3].info_af.as_slice(), &[0.5]);
        assert_eq!(merged[3].info_aq.as_slice(), &[500]);

        // Verify min_aq marks pos=100 (AQ=120) and pos=200 (AQ=0) LowQual when min_aq=200
        let aq_cfg = FilterConfig {
            min_qual: 0.0,
            min_dp: 0,
            min_call_rate: 0.0,
            max_homopolymer_alleles: 0,
            min_aq: 200,
        };
        let aq_merged = genotype_window_with_config(
            &samples,
            1,
            1000,
            None,
            None,
            &aq_cfg,
            &DefaultDeepVariantAggregator,
        );
        assert!(aq_merged[0].filter.contains(SiteFilter::LOW_QUAL));
        assert!(aq_merged[1].filter.contains(SiteFilter::LOW_QUAL));
        assert!(!aq_merged[2].filter.contains(SiteFilter::LOW_QUAL));
        assert!(!aq_merged[3].filter.contains(SiteFilter::LOW_QUAL));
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
        let s0_call = m.samples.get(0);
        assert_eq!(
            s0_call.gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(1)]
        );
        assert_eq!(s0_call.ad.as_slice(), &[14, 15]);
        assert_eq!(s0_call.vaf.as_slice(), &[0.5]);
        assert_eq!(s0_call.pl.as_slice(), &[400, 0, 380]);

        // Sample 1 is 0/0 with 3 biallelic PLs (not 6!)
        let s1_call = m.samples.get(1);
        assert_eq!(s1_call.gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(s1_call.pl.as_slice(), &[0, 40, 400]);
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
        let m0_s1 = m0.samples.get(1);
        assert_eq!(m0_s1.gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m0_s1.dp, Some(26));
        assert_eq!(m0_s1.min_dp, Some(26));
        assert_eq!(m0_s1.gq, Some(45));
        assert_eq!(m0_s1.pl.as_slice(), &[0, 48, 480]);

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
        let m1_s0 = m1.samples.get(0);
        assert_eq!(m1_s0.gt, [GenotypeAllele::REF, GenotypeAllele::allele(2)]);
        assert!(m1_s0.phased);
        assert_eq!(m1_s0.ps, Some(1000));
        assert_eq!(m1_s0.ad.as_slice(), &[15, 0, 15]);
        assert_eq!(m1_s0.vaf.as_slice(), &[0.0, 0.5]);
        assert_eq!(m1_s0.pl.as_slice(), &[400, 420, 900, 0, 430, 380]);

        // Sample 1 at pos=1002: 0/1 (REF/T)
        let m1_s1 = m1.samples.get(1);
        assert_eq!(m1_s1.gt, [GenotypeAllele::REF, GenotypeAllele::allele(1)]);
        assert_eq!(m1_s1.ad.as_slice(), &[13, 13, 0]);
        assert_eq!(m1_s1.pl.as_slice(), &[350, 0, 320, 400, 380, 900]);

        // Sample 2 at pos=1002: 2/2 (*/*) with AD=[0,0,28], VAF=[0.0,1.0], PL=[800,820,990,80,90,0]
        let m1_s2 = m1.samples.get(2);
        assert_eq!(
            m1_s2.gt,
            [GenotypeAllele::allele(2), GenotypeAllele::allele(2)]
        );
        assert_eq!(m1_s2.ad.as_slice(), &[0, 0, 28]);
        assert_eq!(m1_s2.vaf.as_slice(), &[0.0, 1.0]);
        assert_eq!(m1_s2.pl.as_slice(), &[800, 820, 990, 80, 90, 0]);

        // Sample 3 at pos=1002: unphased compound heterozygote canonicalized to 1/2 (T/*)
        let m1_s3 = m1.samples.get(3);
        assert_eq!(
            m1_s3.gt,
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]
        );
        assert!(!m1_s3.phased);
        assert_eq!(m1_s3.ps, None);
        assert_eq!(m1_s3.gq, Some(40));
        assert_eq!(m1_s3.ad.as_slice(), &[0, 12, 12]);
        assert_eq!(m1_s3.vaf.as_slice(), &[0.5, 0.5]);
    }

    #[test]
    fn test_missing_refblock_pl_nocall_ft_and_short_uncalled_span_bridging() {
        use crate::schema::{AlleleBytes, REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT};

        // Site 2701: Sample 0 has PASS SNP C->A (0/1);
        //            Sample 1 has 1-bp `./.` RefBlock with GQ=0 and PL=[29, 0, 2369];
        //            Sample 2 has NoCall SNP C->G (./.) whose candidate G is pruned -> PL=[0, 0, 0], FT=NoCall
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 2701,
            qual: 24.6,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 22,
            dp: 497,
            min_dp: None,
            ad: smallvec![344, 153, 0],
            vaf: smallvec![0.3078, 0.0],
            pl: smallvec![24, 0, 25, 990, 990, 990],
            ps: None,
        });

        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks.push(RefBlock::new_with_pl00(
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
        ));

        let mut s2 = PackedWindowBuffer::new();
        s2.variants.push(VariantRecord {
            pos: 2701,
            qual: 1.2,
            filter: FilterStatus::NoCall,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            phased: false,
            gq: 6,
            dp: 259,
            min_dp: None,
            ad: smallvec![210, 49, 0],
            vaf: smallvec![0.1892, 0.0],
            pl: smallvec![0, 4, 33, 990, 990, 990],
            ps: None,
        });

        // Site 41128: Sample 0 has PASS 7-bp deletion CGAGAGA -> C, CGAGA (1/2);
        //             Sample 1 has shorter RefCall 0/0 C->CGA at 41128 + RefBlocks 41129..=41134 (GQ=12, PL=[0,12,599]);
        //             Sample 2 has NoCall deletion CGA->C at 41128..=41130 + RefBlock 41131..=41160 -> ./. with GQ=None
        s0.variants.push(VariantRecord {
            pos: 41128,
            qual: 99.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"CGAGAGA"),
            alt_alleles: smallvec![
                AlleleBytes::from_slice(b"C"),
                AlleleBytes::from_slice(b"CGAGA")
            ],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: false,
            gq: 61,
            dp: 28,
            min_dp: None,
            ad: smallvec![6, 12, 10, 0],
            vaf: smallvec![0.4286, 0.3571, 0.0],
            pl: smallvec![99, 62, 71, 74, 0, 76, 990, 990, 990, 990],
            ps: None,
        });

        s1.variants.push(VariantRecord {
            pos: 41128,
            qual: 0.0,
            filter: FilterStatus::RefCall,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"CGA")],
            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
            phased: false,
            gq: 22,
            dp: 25,
            min_dp: None,
            ad: smallvec![21, 3, 0],
            vaf: smallvec![0.12, 0.0],
            pl: smallvec![0, 22, 41, 990, 990, 990],
            ps: None,
        });
        s1.ref_blocks
            .push(RefBlock::new(41129, 41129, 24, 72, 719, 50, 0));
        s1.ref_blocks
            .push(RefBlock::new(41130, 41130, 24, 12, 599, 12, 0));
        s1.ref_blocks
            .push(RefBlock::new(41131, 41164, 24, 72, 719, 50, 0));

        s2.variants.push(VariantRecord {
            pos: 41128,
            qual: 0.6,
            filter: FilterStatus::NoCall,
            ref_allele: AlleleBytes::from_slice(b"CGA"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"C")],
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            phased: false,
            gq: 9,
            dp: 10,
            min_dp: None,
            ad: smallvec![8, 2, 0],
            vaf: smallvec![0.2, 0.0],
            pl: smallvec![0, 8, 36, 990, 990, 990],
            ps: None,
        });
        s2.ref_blocks
            .push(RefBlock::new(41131, 41160, 9, 27, 269, 27, 0));

        let merged = genotype_window(&[s0, s1, s2], 1, 50_000, &DefaultDeepVariantAggregator);
        assert_eq!(merged.len(), 2);

        // Site 2701
        let m0 = &merged[0];
        assert_eq!(m0.site.pos, 2701);
        assert_eq!(m0.filter, SiteFilter::PASS);
        assert_eq!(m0.site.uncalled_alts.len(), 1);
        assert_eq!(m0.site.uncalled_alts[0].as_slice(), b"G");
        let m0_s1 = m0.samples.get(1);
        assert_eq!(
            m0_s1.gt,
            [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
        );
        assert_eq!(m0_s1.gq, Some(0));
        assert_eq!(m0_s1.pl.as_slice(), &[29, 0, 2369]);
        let m0_s2 = m0.samples.get(2);
        assert_eq!(m0_s2.ft, Some(FilterStatus::NoCall));
        assert_eq!(m0_s2.pl.as_slice(), &[0, 0, 0]);

        // Site 41128
        let m1 = &merged[1];
        assert_eq!(m1.site.pos, 41128);
        assert_eq!(m1.filter, SiteFilter::PASS);
        assert_eq!(m1.site.ref_allele.as_slice(), b"CGAGAGA");
        let m1_s1 = m1.samples.get(1);
        assert_eq!(m1_s1.gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m1_s1.gq, Some(12));
        assert_eq!(m1_s1.dp, Some(24));
        assert_eq!(m1_s1.min_dp, Some(24));
        // Cohort ALTs: [C (unseen -> 12/599), CGAGA (unseen -> 12/599)]
        assert_eq!(m1_s1.pl.as_slice(), &[0, 12, 599, 12, 599, 599]);
        let m1_s2 = m1.samples.get(2);
        assert_eq!(
            m1_s2.gt,
            [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
        );
        assert_eq!(m1_s2.ft, Some(FilterStatus::NoCall));
        assert_eq!(m1_s2.gq, None);
    }

    #[test]
    fn test_compound_het_phase_set_consistency_and_unphased_canonicalization() {
        use crate::schema::AlleleBytes;

        // Sample 0: same PS=100 on opposite haplotypes (1|0 deletion at 1000, 0|1 SNP at 1002) -> preserves 2|1 with PS=100
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 1000,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGT"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::REF],
            phased: true,
            gq: 48,
            dp: 30,
            min_dp: None,
            ad: smallvec![15, 15, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![400, 0, 380, 420, 430, 900],
            ps: Some(100),
        });
        s0.variants.push(VariantRecord {
            pos: 1002,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 42,
            dp: 28,
            min_dp: None,
            ad: smallvec![0, 14, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![350, 0, 320, 400, 380, 900],
            ps: Some(100),
        });

        // Sample 1: mismatched PS (1|0 PS=100 at 1000, 0|1 PS=900 at 1002) -> unphased 1/2, ps=None
        let mut s1 = PackedWindowBuffer::new();
        s1.variants.push(VariantRecord {
            pos: 1000,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGT"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::REF],
            phased: true,
            gq: 48,
            dp: 30,
            min_dp: None,
            ad: smallvec![15, 15, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![400, 0, 380, 420, 430, 900],
            ps: Some(100),
        });
        s1.variants.push(VariantRecord {
            pos: 1002,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 42,
            dp: 28,
            min_dp: None,
            ad: smallvec![0, 14, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![350, 0, 320, 400, 380, 900],
            ps: Some(900),
        });

        // Sample 2: unphased 1/0 SNP at 1002 with stray ps: Some(500) -> canonicalized to 0/1 with ps=None
        let mut s2 = PackedWindowBuffer::new();
        s2.ref_blocks
            .push(RefBlock::new(900, 1001, 30, 50, 500, 50, 0));
        s2.variants.push(VariantRecord {
            pos: 1002,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::REF],
            phased: false,
            gq: 40,
            dp: 25,
            min_dp: None,
            ad: smallvec![12, 13, 0],
            vaf: smallvec![0.52, 0.0],
            pl: smallvec![350, 0, 320, 400, 380, 900],
            ps: Some(500),
        });

        let merged = genotype_window(&[s0, s1, s2], 1, 2000, &DefaultDeepVariantAggregator);
        assert_eq!(merged.len(), 2);
        let m1 = &merged[1];
        assert_eq!(m1.site.pos, 1002);

        // Sample 0: same PS=100 on opposite haplotypes -> 2|1 with PS=100
        let m1_s0 = m1.samples.get(0);
        assert_eq!(
            m1_s0.gt,
            [GenotypeAllele::allele(2), GenotypeAllele::allele(1)]
        );
        assert!(m1_s0.phased);
        assert_eq!(m1_s0.ps, Some(100));
        assert_eq!(m1_s0.ad.as_slice(), &[0, 14, 15]);

        // Sample 1: mismatched PS -> unphased canonical 1/2 with PS=None
        let m1_s1 = m1.samples.get(1);
        assert_eq!(
            m1_s1.gt,
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]
        );
        assert!(!m1_s1.phased);
        assert_eq!(m1_s1.ps, None);

        // Sample 2: unphased 1/0 -> canonical 0/1 with PS=None
        let m1_s2 = m1.samples.get(2);
        assert_eq!(m1_s2.gt, [GenotypeAllele::REF, GenotypeAllele::allele(1)]);
        assert!(!m1_s2.phased);
        assert_eq!(m1_s2.ps, None);
    }
}
