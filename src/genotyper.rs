use crate::index::TargetInterval;
use crate::pl::{
    aggregate_ref_blocks, aggregate_ref_blocks_with_variants_scoped, allele_deletes_pos,
    allele_matches_padded, diploid_pl_count, diploid_pl_index, haploid_pl_count,
    project_ref_block_pl_with_ploidy, project_spanning_variant_pl_with_ploidy,
    project_variant_local_pl_with_ploidy, project_variant_record_pl_with_mapping,
    reproject_compound_het_spanning_pl,
};
use crate::ploidy::{ContigPloidyContext, ContigPloidyKind, EffectivePloidy, PloidyConfig};
use crate::schema::{
    AlleleBytes, CompactSlice, FilterStatus, GenotypeAllele, PackedWindowBuffer, RefBlock,
    StackVec, VariantRecord,
};
use crate::unifier::{
    UnifiedSite, UnifiedWindow, has_called_spanning_deletion, is_local_allele_called,
    unify_window_sites_with_carriers,
};
use anyhow::{Result, bail};
use std::cell::RefCell;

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
    /// Site has called single-base homopolymer indel `ALT` alleles at or above `max_homopolymer_alleles`.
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

/// Reason for a missing allele (`FORMAT/RNC`) in a sample's genotype call.
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum NoCallReason {
    /// Allele is called (or not applicable); formatted as `.`.
    #[default]
    None = 0,
    /// Input gVCF record itself was uncalled (`./.` or `.`) with non-zero depth (`I`).
    InputUncalled = 1,
    /// Zero read depth or masked below `--min-sample-dp` (`D`).
    LowDepth = 2,
    /// Genotype quality masked below `--min-sample-gq` (`Q`).
    LowGq = 3,
    /// Sample has no gVCF record/reference block covering the locus (`M`).
    MissingData = 4,
    /// Sample only partially covers a multi-base cohort `REF` span (`P`).
    PartialCoverage = 5,
    /// Unrepresentable overlapping spanning deletion (`-`).
    SpanningDeletion = 6,
    /// Sample's called allele could not be represented at the cohort site (`L`).
    LostAllele = 7,
    /// Conflicting ploidy / overlapping variant calls (`C`).
    Conflict = 8,
    /// Zero effective ploidy at locus, e.g. female `XX` on `chrY` (`Z`).
    ZeroPloidy = 9,
}

impl NoCallReason {
    #[inline]
    pub const fn as_byte(self) -> u8 {
        match self {
            Self::None => b'.',
            Self::InputUncalled => b'I',
            Self::LowDepth => b'D',
            Self::LowGq => b'Q',
            Self::MissingData => b'M',
            Self::PartialCoverage => b'P',
            Self::SpanningDeletion => b'-',
            Self::LostAllele => b'L',
            Self::Conflict => b'C',
            Self::ZeroPloidy => b'Z',
        }
    }

    #[inline]
    pub const fn from_byte(b: u8) -> Self {
        match b {
            b'I' => Self::InputUncalled,
            b'D' => Self::LowDepth,
            b'Q' => Self::LowGq,
            b'M' => Self::MissingData,
            b'P' => Self::PartialCoverage,
            b'-' => Self::SpanningDeletion,
            b'L' => Self::LostAllele,
            b'C' => Self::Conflict,
            b'Z' => Self::ZeroPloidy,
            _ => Self::None,
        }
    }

    #[inline]
    pub const fn from_u8(v: u8) -> Self {
        match v {
            1 => Self::InputUncalled,
            2 => Self::LowDepth,
            3 => Self::LowGq,
            4 => Self::MissingData,
            5 => Self::PartialCoverage,
            6 => Self::SpanningDeletion,
            7 => Self::LostAllele,
            8 => Self::Conflict,
            9 => Self::ZeroPloidy,
            _ => Self::None,
        }
    }
}

/// Bitmask selecting opt-in rich cohort `INFO` annotations (`--info`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct ExtraInfoFlags(u16);

impl ExtraInfoFlags {
    pub const NONE: Self = Self(0);
    pub const MAF: Self = Self(1 << 0);
    pub const F_MISSING: Self = Self(1 << 1);
    pub const AC_HOM: Self = Self(1 << 2);
    pub const AC_HET: Self = Self(1 << 3);
    pub const AC_HEMI: Self = Self(1 << 4);
    pub const HWE: Self = Self(1 << 5);
    pub const EXC_HET: Self = Self(1 << 6);
    pub const AB: Self = Self(1 << 7);
    pub const PASS_AC: Self = Self(1 << 8);
    pub const HP: Self = Self(1 << 9);
    pub const ALL: Self = Self(
        Self::MAF.0
            | Self::F_MISSING.0
            | Self::AC_HOM.0
            | Self::AC_HET.0
            | Self::AC_HEMI.0
            | Self::HWE.0
            | Self::EXC_HET.0
            | Self::AB.0
            | Self::PASS_AC.0
            | Self::HP.0,
    );

    #[inline]
    pub const fn is_empty(self) -> bool {
        self.0 == 0
    }

    #[inline]
    pub const fn contains(self, other: Self) -> bool {
        (self.0 & other.0) == other.0 && other.0 != 0
    }

    #[inline]
    pub fn insert(&mut self, other: Self) {
        self.0 |= other.0;
    }

    #[inline]
    pub const fn with(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }

    #[inline]
    pub const fn needs_sample_loop(self) -> bool {
        (self.0
            & (Self::AC_HOM.0
                | Self::AC_HET.0
                | Self::AC_HEMI.0
                | Self::HWE.0
                | Self::EXC_HET.0
                | Self::AB.0
                | Self::PASS_AC.0))
            != 0
    }

    pub fn from_cli_str(spec: &str) -> Result<Self> {
        let mut flags = Self::NONE;
        for raw in spec.split(',') {
            let tok = raw.trim();
            if tok.is_empty() {
                continue;
            }
            match tok.to_ascii_uppercase().as_str() {
                "ALL" => flags.insert(Self::ALL),
                "NONE" => flags = Self::NONE,
                "MAF" => flags.insert(Self::MAF),
                "F_MISSING" => flags.insert(Self::F_MISSING),
                "AC_HOM" => flags.insert(Self::AC_HOM),
                "AC_HET" => flags.insert(Self::AC_HET),
                "AC_HEMI" => flags.insert(Self::AC_HEMI),
                "HWE" => flags.insert(Self::HWE),
                "EXCHET" | "EXC_HET" => flags.insert(Self::EXC_HET),
                "AB" => flags.insert(Self::AB),
                "PASS_AC" => flags.insert(Self::PASS_AC),
                "HP" => flags.insert(Self::HP),
                _ => {
                    bail!(
                        "unrecognized --info tag '{}' (expected comma-separated list from: ALL, NONE, MAF, F_MISSING, AC_Hom, AC_Het, AC_Hemi, HWE, ExcHet, AB, PASS_AC, HP)",
                        tok
                    );
                }
            }
        }
        Ok(flags)
    }

    pub fn format_list(self) -> String {
        if self.is_empty() {
            return String::from("none");
        }
        if self == Self::ALL {
            return String::from("ALL");
        }
        let mut names = Vec::new();
        for (flag, name) in [
            (Self::MAF, "MAF"),
            (Self::F_MISSING, "F_MISSING"),
            (Self::AC_HOM, "AC_Hom"),
            (Self::AC_HET, "AC_Het"),
            (Self::AC_HEMI, "AC_Hemi"),
            (Self::HWE, "HWE"),
            (Self::EXC_HET, "ExcHet"),
            (Self::AB, "AB"),
            (Self::PASS_AC, "PASS_AC"),
            (Self::HP, "HP"),
        ] {
            if self.contains(flag) {
                names.push(name);
            }
        }
        names.join(",")
    }
}

/// Strategy for populating the VCF/BCF `ID` column.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum VariantIdMode {
    /// Leave the `ID` column empty (`.`).
    None,
    /// Full per-allele right-trimmed `<CHROM>_<POS>_<REF>_<ALT>` joined by `;` on multiallelic sites.
    #[default]
    Allele,
    /// Deterministic fixed-width unique ID derived from `(CHROM, POS, REF, ALTs)` (`v_<20 base36 chars>`).
    Hash,
    /// Global 1-based sequential site integers (`1`, `2`, `3`, ...).
    Sequential,
}

impl VariantIdMode {
    #[inline]
    pub const fn as_cli_str(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Allele => "allele",
            Self::Hash => "hash",
            Self::Sequential => "sequential",
        }
    }
}

/// Cohort-level quality control filter thresholds applied when populating the site `FILTER` column,
/// plus optional per-sample genotype masking, variant ID mode, and extra annotation flags.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FilterConfig {
    /// Minimum site `QUAL` score required for `PASS` (sites below this are marked `LowQual`).
    pub min_qual: f32,
    /// Minimum combined cohort read depth (`INFO/DP`) required for `PASS` (sites below this are marked `LowDP`).
    pub min_dp: u32,
    /// Minimum fraction (`0.0..=1.0`) of eligible samples with a called genotype (`INFO/NS`)
    /// required for `PASS` (sites below this are marked `LowCallRate`).
    pub min_call_rate: f32,
    /// Minimum number of called single-base homopolymer indel `ALT` alleles of the same 1-bp
    /// motif that triggers `FILTER=Homopolymer` (`0` = disabled, default `0`).
    pub max_homopolymer_alleles: usize,
    /// Minimum maximum per-allele Phred quality (`INFO/AQ`) required for `PASS` (`0` = disabled, default `0`).
    pub min_aq: u32,
    /// Inject symbolic spanning deletion (`*`) alleles at sites overlapped by upstream deletions (`true` by default).
    pub spanning_deletions: bool,
    /// Minimum per-sample read depth (`FORMAT/DP`); samples below this are masked to `./.` (or `.`) (`0` = disabled).
    pub min_sample_dp: u32,
    /// Minimum per-sample genotype quality (`FORMAT/GQ`); samples below this are masked to `./.` (or `.`) (`0` = disabled).
    pub min_sample_gq: u32,
    /// Emit conditional per-sample `FORMAT/RNC` (Reason for No Call) tags on sites with missing alleles.
    pub emit_rnc: bool,
    /// Opt-in rich cohort `INFO` annotations (`--info`).
    pub extra_info: ExtraInfoFlags,
    /// Variant `ID` formatting mode (`--id-mode`).
    pub id_mode: VariantIdMode,
    /// Emit VCF v4.5 Local Alleles (`FORMAT/LAA`, `LAD`, `LVAF`, `LPL`) instead of dense `AD`/`VAF`/`PL` (`false` = default VCF v4.2).
    pub local_alleles: bool,
}

impl Default for FilterConfig {
    fn default() -> Self {
        Self {
            min_qual: 0.0,
            min_dp: 0,
            min_call_rate: 0.0,
            max_homopolymer_alleles: 0,
            min_aq: 0,
            spanning_deletions: true,
            min_sample_dp: 0,
            min_sample_gq: 0,
            emit_rnc: false,
            extra_info: ExtraInfoFlags::NONE,
            id_mode: VariantIdMode::Allele,
            local_alleles: false,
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

/// Computes minor allele frequency (`INFO/MAF`) as the 2nd highest allele frequency across
/// `[REF, ALT_1, ..., ALT_K]` in `O(K)` without allocating.
#[inline]
pub fn compute_maf(ac: &[u32], an: u32) -> f32 {
    if an == 0 || ac.is_empty() {
        return 0.0;
    }
    let alt_sum: u32 = ac.iter().sum();
    let ref_cnt = an.saturating_sub(alt_sum);
    let mut first = ref_cnt;
    let mut second = 0u32;
    for &c in ac {
        if c >= first {
            second = first;
            first = c;
        } else if c > second {
            second = c;
        }
    }
    compute_af(second, an)
}

/// Computes exact Hardy-Weinberg Equilibrium two-sided p-value (`HWE`) and heterozygote-excess
/// one-sided p-value (`ExcHet`) using Wigginton, Cutler & Abecasis (2005).
pub fn exact_hwe_and_exchet(n_hom_ref: u32, n_het: u32, n_hom_alt: u32) -> (f32, f32) {
    let genotypes = (n_hom_ref as usize)
        .saturating_add(n_het as usize)
        .saturating_add(n_hom_alt as usize);
    if genotypes == 0 {
        return (1.0, 1.0);
    }
    let obs_hets = n_het as usize;
    let obs_homc = (n_hom_ref.min(n_hom_alt)) as usize;
    let rare_copies = 2 * obs_homc + obs_hets;
    if rare_copies == 0 || rare_copies == 2 * genotypes {
        return (1.0, 1.0);
    }

    let mut het_probs = vec![0.0f64; rare_copies + 1];
    let mut mid = ((rare_copies as u64 * (2 * genotypes as u64 - rare_copies as u64))
        / (2 * genotypes as u64)) as usize;
    if (rare_copies & 1) != (mid & 1) {
        mid += 1;
    }

    het_probs[mid] = 1.0;
    let mut sum = 1.0f64;

    let mut curr_hets = mid;
    let mut curr_homc = (rare_copies - mid) / 2;
    let mut curr_homr = genotypes - mid - curr_homc;
    while curr_hets > 1 {
        let p = het_probs[curr_hets] * (curr_hets * (curr_hets - 1)) as f64
            / (4.0 * (curr_homc + 1) as f64 * (curr_homr + 1) as f64);
        curr_hets -= 2;
        curr_homc += 1;
        curr_homr += 1;
        het_probs[curr_hets] = p;
        sum += p;
    }

    let mut curr_hets = mid;
    let mut curr_homc = (rare_copies - mid) / 2;
    let mut curr_homr = genotypes - mid - curr_homc;
    while curr_hets + 2 <= rare_copies {
        let p = het_probs[curr_hets] * 4.0 * (curr_homc * curr_homr) as f64
            / ((curr_hets + 2) * (curr_hets + 1)) as f64;
        curr_hets += 2;
        curr_homc -= 1;
        curr_homr -= 1;
        het_probs[curr_hets] = p;
        sum += p;
    }

    if sum <= 0.0 || !sum.is_finite() {
        return (1.0, 1.0);
    }

    let target = het_probs[obs_hets];
    let threshold = target * (1.0 + 1e-7);
    let parity = rare_copies & 1;

    let mut hwe_sum = 0.0f64;
    for h in (parity..=rare_copies).step_by(2) {
        if het_probs[h] <= threshold {
            hwe_sum += het_probs[h];
        }
    }

    let mut exc_het_sum = 0.0f64;
    for h in (obs_hets..=rare_copies).step_by(2) {
        exc_het_sum += het_probs[h];
    }

    let p_hwe = (hwe_sum / sum).clamp(0.0, 1.0) as f32;
    let p_exc_het = (exc_het_sum / sum).clamp(0.0, 1.0) as f32;
    (p_hwe, p_exc_het)
}

/// Optional rich cohort-level `INFO` annotations populated when `--info` is requested.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RichInfoFields {
    pub flags: ExtraInfoFlags,
    pub maf: Option<f32>,
    pub f_missing: Option<f32>,
    pub ac_hom: Vec<u32>,
    pub ac_het: Vec<u32>,
    pub ac_hemi: Vec<u32>,
    pub hwe: Vec<f32>,
    pub exc_het: Vec<f32>,
    pub ab: Vec<Option<f32>>,
    pub pass_ac: Vec<u32>,
    pub hp: Option<u32>,
}

impl RichInfoFields {
    #[inline]
    pub fn clear(&mut self) {
        self.flags = ExtraInfoFlags::NONE;
        self.maf = None;
        self.f_missing = None;
        self.ac_hom.clear();
        self.ac_het.clear();
        self.ac_hemi.clear();
        self.hwe.clear();
        self.exc_het.clear();
        self.ab.clear();
        self.pass_ac.clear();
        self.hp = None;
    }
}

/// Per-site scratch accumulators for opt-in rich `INFO` annotations.
#[derive(Debug, Clone, Default)]
pub(crate) struct RichInfoAccum {
    pub n_diploid_called: u32,
    pub ac_hom: Vec<u32>,
    pub ac_het: Vec<u32>,
    pub ac_hemi: Vec<u32>,
    pub pass_ac: Vec<u32>,
    pub ab_sum: Vec<f64>,
    pub ab_cnt: Vec<u32>,
}

impl RichInfoAccum {
    #[inline]
    pub fn reset(&mut self, k: usize) {
        self.n_diploid_called = 0;
        self.ac_hom.clear();
        self.ac_hom.resize(k, 0);
        self.ac_het.clear();
        self.ac_het.resize(k, 0);
        self.ac_hemi.clear();
        self.ac_hemi.resize(k, 0);
        self.pass_ac.clear();
        self.pass_ac.resize(k, 0);
        self.ab_sum.clear();
        self.ab_sum.resize(k, 0.0);
        self.ab_cnt.clear();
        self.ab_cnt.resize(k, 0);
    }

    #[inline]
    pub fn observe_call(&mut self, call: &SampleGenotypeCall, local_alleles: bool) {
        let is_pass = call.ft == Some(FilterStatus::Pass);
        if call.is_haploid() {
            if let Some(a) = call.gt[0].index()
                && a >= 1
                && (a - 1) < self.ac_hemi.len()
            {
                self.ac_hemi[a - 1] += 1;
                if is_pass {
                    self.pass_ac[a - 1] += 1;
                }
            }
            return;
        }

        if is_pass {
            for g in call.gt {
                if let Some(a) = g.index()
                    && a >= 1
                    && (a - 1) < self.pass_ac.len()
                {
                    self.pass_ac[a - 1] += 1;
                }
            }
        }

        let (Some(a0), Some(a1)) = (call.gt[0].index(), call.gt[1].index()) else {
            return;
        };
        self.n_diploid_called += 1;
        if a0 == 0 && a1 == 0 {
            // Homozygous REF: accounted for via `n_diploid_called`.
        } else if a0 == 0 || a1 == 0 {
            let alt_idx = a0.max(a1);
            if alt_idx >= 1 && (alt_idx - 1) < self.ac_het.len() {
                self.ac_het[alt_idx - 1] += 1;
                let (ad_slot, vaf_slot) = if local_alleles {
                    match call.laa.iter().position(|&a| usize::from(a) == alt_idx) {
                        Some(p) => (Some(1 + p), Some(p)),
                        None => (None, None),
                    }
                } else {
                    (Some(alt_idx), Some(alt_idx - 1))
                };
                if let Some(a_slot) = ad_slot
                    && call.ad.len() > a_slot
                {
                    let ref_ad = call.ad[0] as u64;
                    let alt_ad = call.ad[a_slot] as u64;
                    let tot = ref_ad + alt_ad;
                    if tot > 0 {
                        self.ab_sum[alt_idx - 1] += alt_ad as f64 / tot as f64;
                        self.ab_cnt[alt_idx - 1] += 1;
                    }
                } else if let Some(v_slot) = vaf_slot
                    && call.vaf.len() > v_slot
                    && call.vaf[v_slot].is_finite()
                {
                    self.ab_sum[alt_idx - 1] += call.vaf[v_slot] as f64;
                    self.ab_cnt[alt_idx - 1] += 1;
                }
            }
        } else {
            if a0 == a1 {
                if (a0 - 1) < self.ac_hom.len() {
                    self.ac_hom[a0 - 1] += 2;
                }
            } else {
                if (a0 - 1) < self.ac_het.len() {
                    self.ac_het[a0 - 1] += 1;
                }
                if (a1 - 1) < self.ac_het.len() {
                    self.ac_het[a1 - 1] += 1;
                }
            }
        }
    }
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
    /// 1-based localized alternate allele indices (`FORMAT/LAA`) when VCF v4.5 Local Alleles are enabled; empty otherwise.
    pub laa: Vec<u16>,
    /// Allelic depths (`FORMAT/AD` or `FORMAT/LAD`); empty if missing (`.`).
    pub ad: Vec<u16>,
    /// Variant allele frequencies (`FORMAT/VAF` or `FORMAT/LVAF`); empty if missing (`.`).
    pub vaf: Vec<f32>,
    /// Projected Phred-scaled genotype likelihoods (`FORMAT/PL` or `FORMAT/LPL`).
    pub pl: Vec<u16>,
    /// Phase set identifier (`FORMAT/PS`), `None` if unphased or not present (`.`).
    pub ps: Option<u32>,
    /// Reason for no-call (`FORMAT/RNC`) per haplotype slot (`NoCallReason::None` when called).
    pub rnc: [NoCallReason; 2],
}

impl Default for SampleGenotypeCall {
    fn default() -> Self {
        Self {
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            phased: false,
            ft: None,
            gq: None,
            dp: None,
            min_dp: None,
            laa: Vec::new(),
            ad: Vec::new(),
            vaf: Vec::new(),
            pl: Vec::new(),
            ps: None,
            rnc: [NoCallReason::None; 2],
        }
    }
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

trait LenAsUsize: Copy {
    fn as_usize(self) -> usize;
}

impl LenAsUsize for u16 {
    #[inline(always)]
    fn as_usize(self) -> usize {
        self as usize
    }
}

impl LenAsUsize for u32 {
    #[inline(always)]
    fn as_usize(self) -> usize {
        self as usize
    }
}

/// Structure-of-Arrays (SoA) per-sample genotype column storage for a [`MergedSiteRecord`].
///
/// Storing sample `FORMAT` fields in contiguous columnar buffers matches BCF v2.2's on-disk
/// columnar layout directly, eliminates per-sample heap indirections, and enables SIMD
/// auto-vectorization for width detection, narrowing, and serialization.
#[derive(Debug, Clone)]
pub struct SampleColumns {
    pub num_samples: usize,
    pub local_alleles: bool,
    pub laa_stride: usize,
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
    pub laa_data: Vec<u16>,
    pub laa_len: Vec<u16>,
    pub ad_data: Vec<u16>,
    pub ad_len: Vec<u16>,
    pub vaf_data: Vec<f32>,
    pub vaf_len: Vec<u16>,
    pub pl_data: Vec<u16>,
    pub pl_len: Vec<u32>,
    pub rnc: Vec<u8>,
    pub has_ps: bool,
    pub has_rnc: bool,
    pub rnc_enabled: bool,
    pub max_ploidy: u8,
    pub max_laa_len: usize,
    pub max_ad_len: usize,
    pub max_vaf_len: usize,
    pub max_pl_len: usize,
    pub max_ft_len: usize,
    pub max_gq: i16,
    pub max_dp: i32,
    pub max_min_dp: i32,
    pub max_ps: i32,
    pub max_laa: u16,
    pub max_ad: i16,
    pub max_pl: i16,
    pub any_haploid: bool,
    pub any_phased: bool,
    pub any_vaf: bool,
    pub(crate) ref_prefilled: bool,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct PreparedAutosomalRef {
    pub gq_i: i16,
    pub dp_i: i32,
    pub min_dp_i: i32,
    pub p01: u16,
    pub p11: u16,
    pub max_pl_val: i16,
    pub ft_byte: u8,
    pub ft_len: usize,
}

impl PreparedAutosomalRef {
    #[inline(always)]
    pub(crate) fn from_block(b: &RefBlock) -> Self {
        let gq = if b.has_gq() { b.gq } else { 0 };
        let agg_filter = match b.filter_status() {
            FilterStatus::LowQual | FilterStatus::Other => FilterStatus::LowQual,
            f => f,
        };
        let p01 = b.pl_01.min(i16::MAX as u16);
        let p11 = b.pl_11.min(i16::MAX as u16);
        Self {
            gq_i: i16::from(gq),
            dp_i: i32::from(b.dp),
            min_dp_i: i32::from(b.min_dp),
            p01,
            p11,
            max_pl_val: (p01 as i16).max(p11 as i16),
            ft_byte: agg_filter as u8,
            ft_len: agg_filter.as_bytes().len(),
        }
    }
}

impl SampleColumns {
    pub fn with_capacity(num_samples: usize, num_alts: usize) -> Self {
        Self::with_capacity_with_mode(num_samples, num_alts, false)
    }

    pub fn with_capacity_with_mode(
        num_samples: usize,
        num_alts: usize,
        local_alleles: bool,
    ) -> Self {
        let total_alleles = 1 + num_alts;
        let laa_stride = usize::from(local_alleles);
        let ad_stride = if local_alleles { 2 } else { total_alleles };
        let vaf_stride = if local_alleles { 1 } else { num_alts };
        let pl_stride = if local_alleles {
            3
        } else {
            diploid_pl_count(total_alleles)
        };
        Self {
            num_samples: 0,
            local_alleles,
            laa_stride,
            ad_stride,
            vaf_stride,
            pl_stride,
            gt0: Vec::with_capacity(num_samples),
            gt1: Vec::with_capacity(num_samples),
            phased: Vec::new(),
            ft: Vec::with_capacity(num_samples),
            gq: Vec::with_capacity(num_samples),
            dp: Vec::with_capacity(num_samples),
            min_dp: Vec::with_capacity(num_samples),
            ps: Vec::new(),
            laa_data: Vec::with_capacity(num_samples * laa_stride),
            laa_len: Vec::with_capacity(num_samples),
            ad_data: Vec::with_capacity(num_samples * ad_stride),
            ad_len: Vec::with_capacity(num_samples),
            vaf_data: Vec::with_capacity(num_samples * vaf_stride),
            vaf_len: Vec::with_capacity(num_samples),
            pl_data: Vec::with_capacity(num_samples * pl_stride),
            pl_len: Vec::with_capacity(num_samples),
            rnc: Vec::new(),
            has_ps: false,
            has_rnc: false,
            rnc_enabled: true,
            max_ploidy: 1,
            max_laa_len: 1,
            max_ad_len: 1,
            max_vaf_len: 1,
            max_pl_len: 1,
            max_ft_len: 1,
            max_gq: 0,
            max_dp: 0,
            max_min_dp: 0,
            max_ps: 0,
            max_laa: 0,
            max_ad: 0,
            max_pl: 0,
            any_haploid: false,
            any_phased: false,
            any_vaf: false,
            ref_prefilled: false,
        }
    }

    pub fn from_calls(num_alts: usize, calls: Vec<SampleGenotypeCall>) -> Self {
        Self::from_calls_with_mode(num_alts, calls, false)
    }

    pub fn from_calls_with_mode(
        num_alts: usize,
        calls: Vec<SampleGenotypeCall>,
        local_alleles: bool,
    ) -> Self {
        let max_laa = if local_alleles {
            calls.iter().map(|c| c.laa.len()).max().unwrap_or(0)
        } else {
            0
        };
        let max_ad = calls.iter().map(|c| c.ad.len()).max().unwrap_or(0);
        let max_vaf = calls.iter().map(|c| c.vaf.len()).max().unwrap_or(0);
        let max_pl = calls.iter().map(|c| c.pl.len()).max().unwrap_or(0);
        let mut cols = Self::with_capacity_with_mode(calls.len(), num_alts, local_alleles);
        cols.laa_stride = cols.laa_stride.max(max_laa);
        cols.ad_stride = cols.ad_stride.max(max_ad);
        cols.vaf_stride = cols.vaf_stride.max(max_vaf);
        cols.pl_stride = cols.pl_stride.max(max_pl);
        cols.laa_data.reserve(calls.len() * cols.laa_stride);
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

    #[inline]
    pub fn reserve(&mut self, additional: usize) {
        if self.gt0.capacity() - self.gt0.len() < additional {
            self.gt0.reserve(additional);
        }
        if self.gt1.capacity() - self.gt1.len() < additional {
            self.gt1.reserve(additional);
        }
        if self.any_phased && self.phased.capacity() - self.phased.len() < additional {
            self.phased.reserve(additional);
        }
        if self.ft.capacity() - self.ft.len() < additional {
            self.ft.reserve(additional);
        }
        if self.gq.capacity() - self.gq.len() < additional {
            self.gq.reserve(additional);
        }
        if self.dp.capacity() - self.dp.len() < additional {
            self.dp.reserve(additional);
        }
        if self.min_dp.capacity() - self.min_dp.len() < additional {
            self.min_dp.reserve(additional);
        }
        if self.has_ps && self.ps.capacity() - self.ps.len() < additional {
            self.ps.reserve(additional);
        }
        if self.has_rnc && self.rnc.capacity() - self.rnc.len() < additional {
            self.rnc.reserve(additional);
        }
        let need_laa = additional * self.laa_stride;
        if self.laa_data.capacity() - self.laa_data.len() < need_laa {
            self.laa_data.reserve(need_laa);
        }
        if self.laa_len.capacity() - self.laa_len.len() < additional {
            self.laa_len.reserve(additional);
        }
        let need_ad = additional * self.ad_stride;
        if self.ad_data.capacity() - self.ad_data.len() < need_ad {
            self.ad_data.reserve(need_ad);
        }
        if self.ad_len.capacity() - self.ad_len.len() < additional {
            self.ad_len.reserve(additional);
        }
        let need_vaf = additional * self.vaf_stride;
        if self.vaf_data.capacity() - self.vaf_data.len() < need_vaf {
            self.vaf_data.reserve(need_vaf);
        }
        if self.vaf_len.capacity() - self.vaf_len.len() < additional {
            self.vaf_len.reserve(additional);
        }
        let need_pl = additional * self.pl_stride;
        if self.pl_data.capacity() - self.pl_data.len() < need_pl {
            self.pl_data.reserve(need_pl);
        }
        if self.pl_len.capacity() - self.pl_len.len() < additional {
            self.pl_len.reserve(additional);
        }
    }

    #[cold]
    fn widen_u16_stride_presized<L: LenAsUsize>(
        data: &mut Vec<u16>,
        written_lengths: &[L],
        total_samples: usize,
        old_stride: usize,
        new_stride: usize,
    ) {
        let mut widened = Vec::with_capacity(total_samples * new_stride);
        for (i, &len_raw) in written_lengths.iter().enumerate() {
            let len: usize = len_raw.as_usize();
            if old_stride > 0 {
                let row = &data[i * old_stride..(i + 1) * old_stride];
                widened.extend_from_slice(row);
            } else if len == 0 {
                widened.push(BCF_U16_MISSING);
            }
            let start_fill = old_stride.max(usize::from(len == 0));
            widened.resize(widened.len() + new_stride.saturating_sub(start_fill), BCF_U16_EOV);
        }
        widened.resize(total_samples * new_stride, BCF_U16_EOV);
        *data = widened;
    }

    #[cold]
    fn widen_f32_stride_presized(
        data: &mut Vec<f32>,
        written_samples: usize,
        total_samples: usize,
        old_stride: usize,
        new_stride: usize,
    ) {
        let mut widened = Vec::with_capacity(total_samples * new_stride);
        for i in 0..written_samples {
            if old_stride > 0 {
                widened.extend_from_slice(&data[i * old_stride..(i + 1) * old_stride]);
            }
            widened.resize(widened.len() + (new_stride - old_stride), 0.0);
        }
        widened.resize(total_samples * new_stride, 0.0);
        *data = widened;
    }

    #[cfg(test)]
    pub(crate) fn prepare_for_site(
        &mut self,
        num_samples: usize,
        num_alts: usize,
        prefill_autosomal_ref: bool,
    ) {
        self.prepare_for_site_with_options(num_samples, num_alts, prefill_autosomal_ref, true, false);
    }

    pub(crate) fn prepare_for_site_with_options(
        &mut self,
        num_samples: usize,
        num_alts: usize,
        prefill_autosomal_ref: bool,
        rnc_enabled: bool,
        local_alleles: bool,
    ) {
        let total_alleles = 1 + num_alts;
        self.num_samples = num_samples;
        self.local_alleles = local_alleles;
        self.laa_stride = usize::from(local_alleles);
        self.ad_stride = if local_alleles { 2 } else { total_alleles };
        self.vaf_stride = if local_alleles { 1 } else { num_alts };
        self.pl_stride = if local_alleles {
            3
        } else {
            diploid_pl_count(total_alleles)
        };
        self.has_ps = false;
        self.has_rnc = false;
        self.rnc_enabled = rnc_enabled;
        self.max_ploidy = 1;
        self.max_laa_len = 1;
        self.max_ad_len = 1;
        self.max_vaf_len = 1;
        self.max_pl_len = 1;
        self.max_ft_len = 1;
        self.max_gq = 0;
        self.max_dp = 0;
        self.max_min_dp = 0;
        self.max_ps = 0;
        self.max_laa = 0;
        self.max_ad = 0;
        self.max_pl = 0;
        self.any_haploid = false;
        self.any_phased = false;
        self.any_vaf = false;
        self.phased.clear();
        self.ps.clear();
        self.rnc.clear();
        if prefill_autosomal_ref {
            self.gt0.clear();
            self.gt0.resize(num_samples, GenotypeAllele::REF);
            self.gt1.clear();
            self.gt1.resize(num_samples, GenotypeAllele::REF);
            self.ft.resize(num_samples, SOA_FT_MISSING);
            self.gq.resize(num_samples, i16::MIN);
            self.dp.resize(num_samples, i32::MIN);
            self.min_dp.resize(num_samples, i32::MIN);
            self.laa_len.clear();
            if self.laa_stride > 0 {
                self.laa_len.resize(num_samples, 0);
                self.laa_data.resize(num_samples * self.laa_stride, BCF_U16_EOV);
                if self.laa_stride == 1 {
                    self.laa_data.fill(BCF_U16_MISSING);
                } else {
                    self.laa_data.fill(BCF_U16_EOV);
                    for row in self.laa_data.chunks_exact_mut(self.laa_stride) {
                        row[0] = BCF_U16_MISSING;
                    }
                }
            } else {
                self.laa_data.clear();
            }
            self.ad_len.clear();
            self.ad_len.resize(num_samples, 0);
            self.vaf_len.clear();
            self.vaf_len.resize(num_samples, 0);
            self.pl_len.clear();
            if local_alleles {
                self.pl_len.resize(num_samples, 0);
                self.pl_data.resize(num_samples * self.pl_stride, BCF_U16_EOV);
                self.pl_data.fill(BCF_U16_EOV);
                for row in self.pl_data.chunks_exact_mut(self.pl_stride) {
                    row[0] = BCF_U16_MISSING;
                }
            } else {
                let default_pl_len = u32::try_from(self.pl_stride).unwrap_or(u32::MAX);
                self.pl_len.resize(num_samples, default_pl_len);
                self.pl_data
                    .resize(num_samples * self.pl_stride, BCF_U16_EOV);
            }
            let ad_total = num_samples * self.ad_stride;
            self.ad_data.resize(ad_total, BCF_U16_EOV);
            if self.ad_stride == 2 {
                for pair in self.ad_data.as_chunks_mut::<2>().0 {
                    pair[0] = BCF_U16_MISSING;
                    pair[1] = BCF_U16_EOV;
                }
            } else if self.ad_stride > 0 {
                self.ad_data.fill(BCF_U16_EOV);
                for row in self.ad_data.chunks_exact_mut(self.ad_stride) {
                    row[0] = BCF_U16_MISSING;
                }
            }
            self.vaf_data.resize(num_samples * self.vaf_stride, 0.0);
            self.ref_prefilled = true;
        } else {
            self.gt0.resize(num_samples, GenotypeAllele::MISSING);
            self.gt1.resize(num_samples, GenotypeAllele::MISSING);
            self.ft.resize(num_samples, SOA_FT_MISSING);
            self.gq.resize(num_samples, i16::MIN);
            self.dp.resize(num_samples, i32::MIN);
            self.min_dp.resize(num_samples, i32::MIN);
            if self.laa_stride > 0 {
                self.laa_len.resize(num_samples, 0);
                self.laa_data.resize(num_samples * self.laa_stride, BCF_U16_EOV);
            } else {
                self.laa_len.clear();
                self.laa_data.clear();
            }
            self.ad_len.resize(num_samples, 0);
            self.vaf_len.resize(num_samples, 0);
            self.pl_len.resize(num_samples, 0);
            self.ad_data
                .resize(num_samples * self.ad_stride, BCF_U16_EOV);
            self.vaf_data.resize(num_samples * self.vaf_stride, 0.0);
            self.pl_data
                .resize(num_samples * self.pl_stride, BCF_U16_EOV);
            self.ref_prefilled = false;
        }
    }

    pub fn push(&mut self, call: SampleGenotypeCall) {
        self.push_ref(&call);
    }

    pub fn push_ref(&mut self, call: &SampleGenotypeCall) {
        let s_idx = self.num_samples;
        self.num_samples += 1;
        self.gt0.push(GenotypeAllele::MISSING);
        self.gt1.push(GenotypeAllele::MISSING);
        if self.any_phased {
            self.phased.push(0);
        }
        self.ft.push(SOA_FT_MISSING);
        self.gq.push(i16::MIN);
        self.dp.push(i32::MIN);
        self.min_dp.push(i32::MIN);
        if self.has_ps {
            self.ps.push(i32::MIN);
        }
        if self.has_rnc {
            self.rnc.push(0);
        }
        if self.local_alleles {
            self.laa_len.push(0);
            if call.laa.len() <= self.laa_stride && self.laa_stride > 0 {
                self.laa_data
                    .resize(self.laa_data.len() + self.laa_stride, BCF_U16_EOV);
            }
        }
        self.ad_len.push(0);
        self.vaf_len.push(0);
        self.pl_len.push(0);
        if call.ad.len() <= self.ad_stride && self.ad_stride > 0 {
            self.ad_data
                .resize(self.ad_data.len() + self.ad_stride, BCF_U16_EOV);
        }
        if call.vaf.len() <= self.vaf_stride && self.vaf_stride > 0 {
            self.vaf_data
                .resize(self.vaf_data.len() + self.vaf_stride, 0.0);
        }
        if call.pl.len() <= self.pl_stride && self.pl_stride > 0 {
            self.pl_data
                .resize(self.pl_data.len() + self.pl_stride, BCF_U16_EOV);
        }
        self.write_ref_at(s_idx, call);
    }

    pub(crate) fn write_ref_at(&mut self, s_idx: usize, call: &SampleGenotypeCall) {
        let laa_len = if self.local_alleles { call.laa.len() } else { 0 };
        if self.local_alleles && laa_len > self.laa_stride {
            Self::widen_u16_stride_presized(
                &mut self.laa_data,
                &self.laa_len[..s_idx],
                self.num_samples,
                self.laa_stride,
                laa_len,
            );
            self.laa_stride = laa_len;
            self.ref_prefilled = false;
        }
        let ad_len = call.ad.len();
        if ad_len > self.ad_stride {
            Self::widen_u16_stride_presized(
                &mut self.ad_data,
                &self.ad_len[..s_idx],
                self.num_samples,
                self.ad_stride,
                ad_len,
            );
            self.ad_stride = ad_len;
            self.ref_prefilled = false;
        }
        let vaf_len = call.vaf.len();
        if vaf_len > self.vaf_stride {
            Self::widen_f32_stride_presized(
                &mut self.vaf_data,
                s_idx,
                self.num_samples,
                self.vaf_stride,
                vaf_len,
            );
            self.vaf_stride = vaf_len;
        }
        let pl_len = call.pl.len();
        if pl_len > self.pl_stride {
            Self::widen_u16_stride_presized(
                &mut self.pl_data,
                &self.pl_len[..s_idx],
                self.num_samples,
                self.pl_stride,
                pl_len,
            );
            self.pl_stride = pl_len;
            self.ref_prefilled = false;
        }

        self.gt0[s_idx] = call.gt[0];
        self.gt1[s_idx] = call.gt[1];
        if call.phased {
            if !self.any_phased {
                self.any_phased = true;
                self.phased.resize(self.num_samples, 0);
            }
            self.phased[s_idx] = 1;
        }
        if call.gt[1].is_none() {
            self.any_haploid = true;
        } else {
            self.max_ploidy = 2;
        }

        match call.ft {
            Some(ft) => {
                self.ft[s_idx] = ft as u8;
                self.max_ft_len = self.max_ft_len.max(ft.as_bytes().len());
            }
            None => self.ft[s_idx] = SOA_FT_MISSING,
        }

        if let Some(gq) = call.gq {
            let gq_i = i16::from(gq);
            self.gq[s_idx] = gq_i;
            self.max_gq = self.max_gq.max(gq_i);
        } else {
            self.gq[s_idx] = i16::MIN;
        }
        if let Some(dp) = call.dp {
            let dp_i = i32::from(dp);
            self.dp[s_idx] = dp_i;
            self.max_dp = self.max_dp.max(dp_i);
        } else {
            self.dp[s_idx] = i32::MIN;
        }
        if let Some(min_dp) = call.min_dp {
            let mdp_i = i32::from(min_dp);
            self.min_dp[s_idx] = mdp_i;
            self.max_min_dp = self.max_min_dp.max(mdp_i);
        } else {
            self.min_dp[s_idx] = i32::MIN;
        }
        if let Some(ps) = call.ps {
            if !self.has_ps {
                self.has_ps = true;
                self.ps.resize(self.num_samples, i32::MIN);
            }
            let ps_i = ps.min(i32::MAX as u32) as i32;
            self.ps[s_idx] = ps_i;
            self.max_ps = self.max_ps.max(ps_i);
        }

        if self.rnc_enabled {
            let r0 = call.rnc[0];
            let r1 = if call.gt[1].is_none() {
                NoCallReason::None
            } else {
                call.rnc[1]
            };
            let packed = (r0 as u8) | ((r1 as u8) << 4);
            if packed != 0 && !self.has_rnc {
                self.has_rnc = true;
                self.rnc.resize(self.num_samples, 0);
            }
            if self.has_rnc {
                self.rnc[s_idx] = packed;
            }
        }

        // LAA (when local_alleles == true)
        if self.local_alleles {
            self.laa_len[s_idx] = u16::try_from(laa_len).unwrap_or(u16::MAX);
            self.max_laa_len = self.max_laa_len.max(laa_len);
            if self.laa_stride > 0 {
                let base = s_idx * self.laa_stride;
                if laa_len == 0 {
                    self.laa_data[base] = BCF_U16_MISSING;
                    for dst in &mut self.laa_data[base + 1..base + self.laa_stride] {
                        *dst = BCF_U16_EOV;
                    }
                } else {
                    for (j, &v) in call.laa.iter().enumerate() {
                        self.max_laa = self.max_laa.max(v);
                        self.laa_data[base + j] = v;
                    }
                    for dst in &mut self.laa_data[base + laa_len..base + self.laa_stride] {
                        *dst = BCF_U16_EOV;
                    }
                }
            }
        }

        // AD
        self.ad_len[s_idx] = u16::try_from(ad_len).unwrap_or(u16::MAX);
        self.max_ad_len = self.max_ad_len.max(ad_len);
        if self.ad_stride > 0 {
            let base = s_idx * self.ad_stride;
            if ad_len == 0 {
                self.ad_data[base] = BCF_U16_MISSING;
                for dst in &mut self.ad_data[base + 1..base + self.ad_stride] {
                    *dst = BCF_U16_EOV;
                }
            } else {
                for (j, &v) in call.ad.iter().enumerate() {
                    let clamped = v.min(i16::MAX as u16);
                    self.max_ad = self.max_ad.max(clamped as i16);
                    self.ad_data[base + j] = clamped;
                }
                for dst in &mut self.ad_data[base + ad_len..base + self.ad_stride] {
                    *dst = BCF_U16_EOV;
                }
            }
        }

        // VAF (skip touching `vaf_data` when `vaf_len == 0`)
        self.vaf_len[s_idx] = u16::try_from(vaf_len).unwrap_or(u16::MAX);
        self.max_vaf_len = self.max_vaf_len.max(vaf_len);
        if vaf_len > 0 {
            self.any_vaf = true;
            let base = s_idx * self.vaf_stride;
            self.vaf_data[base..base + vaf_len].copy_from_slice(&call.vaf);
            if vaf_len < self.vaf_stride {
                self.vaf_data[base + vaf_len..base + self.vaf_stride].fill(0.0);
            }
        }

        // PL
        self.pl_len[s_idx] = u32::try_from(pl_len).unwrap_or(u32::MAX);
        self.max_pl_len = self.max_pl_len.max(pl_len);
        if self.pl_stride > 0 {
            let base = s_idx * self.pl_stride;
            if pl_len == 0 {
                self.pl_data[base] = BCF_U16_MISSING;
                for dst in &mut self.pl_data[base + 1..base + self.pl_stride] {
                    *dst = BCF_U16_EOV;
                }
            } else {
                for (j, &v) in call.pl.iter().enumerate() {
                    let clamped = v.min(i16::MAX as u16);
                    self.max_pl = self.max_pl.max(clamped as i16);
                    self.pl_data[base + j] = clamped;
                }
                for dst in &mut self.pl_data[base + pl_len..base + self.pl_stride] {
                    *dst = BCF_U16_EOV;
                }
            }
        }
    }

    #[inline(always)]
    pub(crate) fn write_prepared_autosomal_ref_at(
        &mut self,
        s_idx: usize,
        r: PreparedAutosomalRef,
        num_alts: usize,
    ) {
        self.max_ploidy = 2;
        self.ft[s_idx] = r.ft_byte;
        self.max_ft_len = self.max_ft_len.max(r.ft_len);

        self.gq[s_idx] = r.gq_i;
        self.max_gq = self.max_gq.max(r.gq_i);

        self.dp[s_idx] = r.dp_i;
        self.max_dp = self.max_dp.max(r.dp_i);

        self.min_dp[s_idx] = r.min_dp_i;
        self.max_min_dp = self.max_min_dp.max(r.min_dp_i);

        if self.local_alleles {
            if !self.ref_prefilled {
                self.gt0[s_idx] = GenotypeAllele::REF;
                self.gt1[s_idx] = GenotypeAllele::REF;
                self.laa_len[s_idx] = 0;
                if self.laa_stride > 0 {
                    let base = s_idx * self.laa_stride;
                    self.laa_data[base] = BCF_U16_MISSING;
                    for dst in &mut self.laa_data[base + 1..base + self.laa_stride] {
                        *dst = BCF_U16_EOV;
                    }
                }
                self.ad_len[s_idx] = 0;
                if self.ad_stride > 0 {
                    let base = s_idx * self.ad_stride;
                    self.ad_data[base] = BCF_U16_MISSING;
                    for dst in &mut self.ad_data[base + 1..base + self.ad_stride] {
                        *dst = BCF_U16_EOV;
                    }
                }
                self.vaf_len[s_idx] = 0;
                self.pl_len[s_idx] = 0;
                if self.pl_stride > 0 {
                    let base = s_idx * self.pl_stride;
                    self.pl_data[base] = BCF_U16_MISSING;
                    for dst in &mut self.pl_data[base + 1..base + self.pl_stride] {
                        *dst = BCF_U16_EOV;
                    }
                }
            }
            return;
        }

        let pl_len = diploid_pl_count(1 + num_alts);
        if pl_len > self.pl_stride {
            Self::widen_u16_stride_presized(
                &mut self.pl_data,
                &self.pl_len[..s_idx],
                self.num_samples,
                self.pl_stride,
                pl_len,
            );
            self.pl_stride = pl_len;
            self.ref_prefilled = false;
        }

        self.max_pl = self.max_pl.max(r.max_pl_val);
        self.max_pl_len = self.max_pl_len.max(pl_len);

        if !self.ref_prefilled {
            self.gt0[s_idx] = GenotypeAllele::REF;
            self.gt1[s_idx] = GenotypeAllele::REF;
            self.ad_len[s_idx] = 0;
            if self.ad_stride > 0 {
                let base = s_idx * self.ad_stride;
                if self.ad_stride == 2 {
                    self.ad_data[base] = BCF_U16_MISSING;
                    self.ad_data[base + 1] = BCF_U16_EOV;
                } else {
                    self.ad_data[base] = BCF_U16_MISSING;
                    for dst in &mut self.ad_data[base + 1..base + self.ad_stride] {
                        *dst = BCF_U16_EOV;
                    }
                }
            }
            self.vaf_len[s_idx] = 0;
            self.pl_len[s_idx] = u32::try_from(pl_len).unwrap_or(u32::MAX);
        } else if pl_len != self.pl_stride {
            self.pl_len[s_idx] = u32::try_from(pl_len).unwrap_or(u32::MAX);
        }

        if self.pl_stride > 0 {
            let base = s_idx * self.pl_stride;
            if num_alts == 1 && self.pl_stride == 3 {
                let dst = &mut self.pl_data[base..base + 3];
                dst[0] = 0;
                dst[1] = r.p01;
                dst[2] = r.p11;
            } else {
                let total_alleles = 1 + num_alts;
                let mut offset = base;
                self.pl_data[offset] = 0;
                offset += 1;
                for k in 1..total_alleles {
                    self.pl_data[offset] = r.p01;
                    offset += 1;
                    for _ in 1..=k {
                        self.pl_data[offset] = r.p11;
                        offset += 1;
                    }
                }
                if !self.ref_prefilled || pl_len < self.pl_stride {
                    for dst in &mut self.pl_data[base + pl_len..base + self.pl_stride] {
                        *dst = BCF_U16_EOV;
                    }
                }
            }
        }
    }

    #[cfg(test)]
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn write_autosomal_ref_block_fast_at(
        &mut self,
        s_idx: usize,
        gq: u8,
        dp: u16,
        min_dp: u16,
        pl_01: u16,
        pl_11: u16,
        agg_filter: FilterStatus,
        num_alts: usize,
    ) {
        let p01 = pl_01.min(i16::MAX as u16);
        let p11 = pl_11.min(i16::MAX as u16);
        self.write_prepared_autosomal_ref_at(
            s_idx,
            PreparedAutosomalRef {
                gq_i: i16::from(gq),
                dp_i: i32::from(dp),
                min_dp_i: i32::from(min_dp),
                p01,
                p11,
                max_pl_val: (p01 as i16).max(p11 as i16),
                ft_byte: agg_filter as u8,
                ft_len: agg_filter.as_bytes().len(),
            },
            num_alts,
        );
    }

    #[inline]
    pub fn laa_slice(&self, idx: usize) -> &[u16] {
        if !self.local_alleles {
            return &[];
        }
        let len = self.laa_len[idx] as usize;
        let base = idx * self.laa_stride;
        &self.laa_data[base..base + len]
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

    #[inline]
    pub fn rnc_pair(&self, idx: usize) -> [NoCallReason; 2] {
        if !self.has_rnc {
            [NoCallReason::None; 2]
        } else {
            let packed = self.rnc[idx];
            [
                NoCallReason::from_u8(packed & 0x0f),
                NoCallReason::from_u8(packed >> 4),
            ]
        }
    }

    pub fn set_rnc_enabled(&mut self, enabled: bool) {
        self.rnc_enabled = enabled;
        if !enabled {
            self.has_rnc = false;
            self.rnc.clear();
        }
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
        let ps = if !self.has_ps || self.ps[idx] == i32::MIN {
            None
        } else {
            Some(self.ps[idx] as u32)
        };
        let rnc = self.rnc_pair(idx);
        SampleGenotypeCall {
            gt: [self.gt0[idx], self.gt1[idx]],
            phased: self.any_phased && self.phased[idx] != 0,
            ft,
            gq,
            dp,
            min_dp,
            laa: self.laa_slice(idx).to_vec(),
            ad: self.ad_slice(idx).to_vec(),
            vaf: self.vaf_slice(idx).to_vec(),
            pl: self.pl_slice(idx).to_vec(),
            ps,
            rnc,
        }
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = SampleGenotypeCall> + '_ {
        (0..self.num_samples).map(|i| self.get(i))
    }
}

impl PartialEq for SampleColumns {
    fn eq(&self, other: &Self) -> bool {
        self.local_alleles == other.local_alleles
            && self.num_samples == other.num_samples
            && (0..self.num_samples).all(|i| self.get(i) == other.get(i))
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
    pub info_ac: Vec<u32>,
    /// Alternate allele frequencies (`AC / AN`) for each cohort ALT allele (`INFO/AF`).
    pub info_af: Vec<f32>,
    /// Phred-scaled per-allele quality scores (`INFO/AQ`) for each cohort ALT allele.
    pub info_aq: Vec<u32>,
    /// Combined read depth across all samples (`INFO/DP`).
    pub info_dp: u32,
    /// Opt-in rich cohort `INFO` annotations (`--info`).
    pub rich_info: RichInfoFields,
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
    fn fill_from_variant_record_with_ploidy(
        &self,
        site: &UnifiedSite,
        var: &VariantRecord,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    );

    fn fill_from_ref_block_with_ploidy(
        &self,
        site: &UnifiedSite,
        block: &RefBlock,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    );

    fn fill_from_missing_with_ploidy(
        &self,
        site: &UnifiedSite,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    );

    fn fill_from_spanning_variant_with_ploidy(
        &self,
        site: &UnifiedSite,
        span_var: &VariantRecord,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        self.fill_from_variant_record_with_ploidy(site, span_var, ploidy, call);
    }

    fn fill_from_variant_record_local_with_ploidy(
        &self,
        site: &UnifiedSite,
        var: &VariantRecord,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        self.fill_from_variant_record_with_ploidy(site, var, ploidy, call);
        localize_dense_call(call);
    }

    fn fill_from_ref_block_local_with_ploidy(
        &self,
        site: &UnifiedSite,
        block: &RefBlock,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        self.fill_from_ref_block_with_ploidy(site, block, ploidy, call);
        call.laa.clear();
        call.ad.clear();
        call.vaf.clear();
        call.pl.clear();
    }

    fn fill_from_missing_local_with_ploidy(
        &self,
        site: &UnifiedSite,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        self.fill_from_missing_with_ploidy(site, ploidy, call);
        call.laa.clear();
        call.ad.clear();
        call.vaf.clear();
        call.pl.clear();
    }

    fn fill_from_spanning_variant_local_with_ploidy(
        &self,
        site: &UnifiedSite,
        span_var: &VariantRecord,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        self.fill_from_spanning_variant_with_ploidy(site, span_var, ploidy, call);
        localize_dense_call(call);
    }

    /// Returns `true` if `fill_from_ref_block_with_ploidy` matches
    /// [`DefaultDeepVariantAggregator`] and can bypass temporary `SampleGenotypeCall` construction
    /// on standard autosomal diploid `0/0` reference blocks.
    #[inline]
    fn allows_direct_ref_block_soa(&self) -> bool {
        false
    }
}

/// Converts a dense cohort [`SampleGenotypeCall`] into VCF v4.5 Local Alleles form (`LAA`, `LAD`,
/// `LVAF`, `LPL`) in place.
pub(crate) fn localize_dense_call(call: &mut SampleGenotypeCall) {
    let mut laa: Vec<u16> = Vec::new();
    for g in call.gt {
        if let Some(idx) = g.index()
            && idx >= 1
            && let Ok(idx_u16) = u16::try_from(idx)
        {
            laa.push(idx_u16);
        }
    }
    for (idx, &ad_val) in call.ad.iter().enumerate().skip(1) {
        if ad_val > 0
            && let Ok(idx_u16) = u16::try_from(idx)
        {
            laa.push(idx_u16);
        }
    }
    for (idx, &vaf_val) in call.vaf.iter().enumerate() {
        if vaf_val > 0.0
            && let Ok(idx_u16) = u16::try_from(idx + 1)
        {
            laa.push(idx_u16);
        }
    }
    laa.sort_unstable();
    laa.dedup();

    if laa.is_empty() && call.ad.is_empty() && call.vaf.is_empty() {
        call.laa.clear();
        call.pl.clear();
        return;
    }

    if !call.ad.is_empty() {
        let mut new_ad = Vec::with_capacity(1 + laa.len());
        new_ad.push(call.ad[0]);
        for &a in &laa {
            new_ad.push(call.ad.get(a as usize).copied().unwrap_or(0));
        }
        call.ad = new_ad;
    }

    if !call.vaf.is_empty() {
        let mut new_vaf = Vec::with_capacity(laa.len());
        for &a in &laa {
            new_vaf.push(call.vaf.get(a as usize - 1).copied().unwrap_or(0.0));
        }
        call.vaf = new_vaf;
    }

    if !call.pl.is_empty() {
        let mut new_pl = Vec::new();
        let is_missing_gt =
            call.gt[0].is_missing() && (call.is_haploid() || call.gt[1].is_missing());
        if laa.is_empty() && is_missing_gt {
            call.pl = new_pl;
        } else if call.is_haploid() {
            new_pl.push(call.pl[0]);
            for &a in &laa {
                new_pl.push(call.pl.get(a as usize).copied().unwrap_or(990));
            }
            call.pl = new_pl;
        } else {
            let mut indices: StackVec<usize, 4> = StackVec::with_capacity(1 + laa.len());
            indices.push(0);
            for &a in &laa {
                indices.push(a as usize);
            }
            new_pl.reserve(diploid_pl_count(indices.len()));
            for (k_pos, &gk) in indices.iter().enumerate() {
                for &gj in &indices[..=k_pos] {
                    let d_idx = diploid_pl_index(gj, gk);
                    new_pl.push(call.pl.get(d_idx).copied().unwrap_or(990));
                }
            }
            call.pl = new_pl;
        }
    }

    call.laa = laa;
}

/// Expands a VCF v4.5 Local Alleles [`SampleGenotypeCall`] back into dense `num_alts` form (`AD`,
/// `VAF`, `PL`) in place for cross-mode `--pVCF` updates.
pub(crate) fn expand_local_call_to_dense(
    call: &mut SampleGenotypeCall,
    num_alts: usize,
    ploidy: EffectivePloidy,
) {
    if ploidy == EffectivePloidy::Zero {
        call.laa.clear();
        call.ad.clear();
        call.vaf.clear();
        call.pl.clear();
        return;
    }

    let mut global_to_local: StackVec<Option<usize>, 8> = StackVec::new();
    global_to_local.resize(num_alts + 1, None);
    global_to_local[0] = Some(0);
    for (loc_i, &g_idx) in call.laa.iter().enumerate() {
        let g = g_idx as usize;
        if g <= num_alts {
            global_to_local[g] = Some(1 + loc_i);
        }
    }

    if !call.ad.is_empty() {
        let mut dense_ad = vec![0u16; 1 + num_alts];
        dense_ad[0] = call.ad[0];
        for (loc_i, &g_idx) in call.laa.iter().enumerate() {
            let g = g_idx as usize;
            if g >= 1 && g <= num_alts {
                dense_ad[g] = call.ad.get(1 + loc_i).copied().unwrap_or(0);
            }
        }
        call.ad = dense_ad;
    }

    if !call.vaf.is_empty() {
        let mut dense_vaf = vec![0.0f32; num_alts];
        for (loc_i, &g_idx) in call.laa.iter().enumerate() {
            let g = g_idx as usize;
            if g >= 1 && g <= num_alts {
                dense_vaf[g - 1] = call.vaf.get(loc_i).copied().unwrap_or(0.0);
            }
        }
        call.vaf = dense_vaf;
    }

    let total_alleles = 1 + num_alts;
    let is_missing_gt = call.gt[0].is_missing() && (call.is_haploid() || call.gt[1].is_missing());
    let mut dense_pl = Vec::new();
    if call.pl.is_empty() {
        if is_missing_gt {
            let len = if ploidy == EffectivePloidy::Haploid {
                haploid_pl_count(total_alleles)
            } else {
                diploid_pl_count(total_alleles)
            };
            dense_pl.resize(len, 0);
        } else {
            let gq_u16 = u16::from(call.gq.unwrap_or(0));
            if ploidy == EffectivePloidy::Haploid {
                dense_pl.push(0);
                dense_pl.resize(total_alleles, gq_u16.min(990));
            } else {
                let p11 = gq_u16.saturating_mul(10).min(990);
                dense_pl.reserve(diploid_pl_count(total_alleles));
                dense_pl.push(0);
                for k in 1..total_alleles {
                    dense_pl.push(gq_u16);
                    for _j in 1..=k {
                        dense_pl.push(p11);
                    }
                }
            }
        }
    } else if ploidy == EffectivePloidy::Haploid {
        let fallback = call.pl.iter().copied().max().unwrap_or(990).max(990);
        dense_pl.reserve(total_alleles);
        for g in 0..total_alleles {
            let val = global_to_local[g]
                .and_then(|l| call.pl.get(l).copied())
                .unwrap_or(fallback);
            dense_pl.push(val);
        }
    } else {
        let fallback = call.pl.iter().copied().max().unwrap_or(990).max(990);
        dense_pl.reserve(diploid_pl_count(total_alleles));
        for k in 0..total_alleles {
            for j in 0..=k {
                let val = match (global_to_local[j], global_to_local[k]) {
                    (Some(lj), Some(lk)) => call.pl.get(diploid_pl_index(lj, lk)).copied().unwrap_or(fallback),
                    _ => fallback,
                };
                dense_pl.push(val);
            }
        }
    }
    call.pl = dense_pl;
    call.laa.clear();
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

#[inline]
fn compute_variant_rnc(
    var: &VariantRecord,
    remapped_gt: [GenotypeAllele; 2],
    ploidy: EffectivePloidy,
    unmapped_reason: NoCallReason,
) -> [NoCallReason; 2] {
    let input_missing_reason = if var.dp == 0 {
        NoCallReason::LowDepth
    } else {
        NoCallReason::InputUncalled
    };
    if ploidy == EffectivePloidy::Haploid {
        let r0 = if !remapped_gt[0].is_missing() {
            NoCallReason::None
        } else if !var.is_haploid()
            && !var.gt[0].is_missing()
            && !var.gt[1].is_missing()
            && var.gt[0] != var.gt[1]
        {
            NoCallReason::Conflict
        } else if var.gt[0].is_missing() {
            input_missing_reason
        } else {
            unmapped_reason
        };
        [r0, NoCallReason::None]
    } else {
        let src0 = var.gt[0];
        let src1 = if var.is_haploid() {
            var.gt[0]
        } else {
            var.gt[1]
        };
        [
            if !remapped_gt[0].is_missing() {
                NoCallReason::None
            } else if src0.is_missing() {
                input_missing_reason
            } else {
                unmapped_reason
            },
            if !remapped_gt[1].is_missing() {
                NoCallReason::None
            } else if src1.is_missing() {
                input_missing_reason
            } else {
                unmapped_reason
            },
        ]
    }
}

/// Default DeepVariant `FORMAT` tag aggregator focused on exact `PL` projection
/// and faithful pass-through of sample-level calls across haploid, diploid, and PAR regions.
#[derive(Debug, Default, Clone, Copy)]
pub struct DefaultDeepVariantAggregator;

impl FormatAggregator for DefaultDeepVariantAggregator {
    #[inline]
    fn allows_direct_ref_block_soa(&self) -> bool {
        true
    }

    fn fill_from_variant_record_with_ploidy(
        &self,
        site: &UnifiedSite,
        var: &VariantRecord,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        if ploidy == EffectivePloidy::Zero {
            self.fill_from_missing_with_ploidy(site, EffectivePloidy::Zero, call);
            return;
        }

        let mut cohort_to_sample: StackVec<usize, 8> = StackVec::new();
        call.gt = project_variant_record_pl_with_mapping(
            var,
            &site.ref_allele,
            &site.alt_alleles,
            ploidy.as_u8(),
            &mut call.pl,
            &mut cohort_to_sample,
        );
        call.phased = var.phased;
        call.ps = var.ps;
        canonicalize_gt_and_ps(&mut call.gt, &mut call.phased, &mut call.ps, ploidy);
        call.rnc = compute_variant_rnc(var, call.gt, ploidy, NoCallReason::LostAllele);

        let k_cohort = site.alt_alleles.len();
        let m_s = var.alt_alleles.len();
        call.laa.clear();
        call.ad.clear();
        call.vaf.clear();

        if !var.ad.is_empty() {
            call.ad.reserve(1 + k_cohort);
            call.ad.push(var.ad[0]);
            for &local_idx in &cohort_to_sample[1..] {
                let matched_ad = if local_idx <= m_s {
                    var.ad.get(local_idx).copied().unwrap_or(0)
                } else {
                    0
                };
                call.ad.push(matched_ad);
            }
        }

        if !var.vaf.is_empty() {
            call.vaf.reserve(k_cohort);
            for &local_idx in &cohort_to_sample[1..] {
                let matched_vaf = if local_idx >= 1 && local_idx <= m_s {
                    var.vaf.get(local_idx - 1).copied().unwrap_or(0.0)
                } else {
                    0.0
                };
                call.vaf.push(matched_vaf);
            }
        }

        let is_called =
            !call.gt[0].is_missing() && (call.gt[1].is_none() || !call.gt[1].is_missing());
        call.ft = if is_called || var.filter != FilterStatus::Pass {
            Some(var.filter)
        } else {
            None
        };
        call.gq = Some(var.gq);
        call.dp = Some(var.dp);
        call.min_dp = var.min_dp;
    }

    fn fill_from_ref_block_with_ploidy(
        &self,
        site: &UnifiedSite,
        block: &RefBlock,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        if ploidy == EffectivePloidy::Zero {
            self.fill_from_missing_with_ploidy(site, EffectivePloidy::Zero, call);
            return;
        }

        project_ref_block_pl_with_ploidy(
            block,
            site.alt_alleles.len(),
            ploidy.as_u8(),
            &mut call.pl,
        );
        call.laa.clear();
        call.ad.clear();
        call.vaf.clear();

        let is_haploid = ploidy == EffectivePloidy::Haploid;
        if block.is_missing() {
            let reason = if block.has_partial_gap() {
                NoCallReason::PartialCoverage
            } else if block.dp == 0 {
                NoCallReason::LowDepth
            } else {
                NoCallReason::InputUncalled
            };
            call.gt = if is_haploid {
                [GenotypeAllele::MISSING, GenotypeAllele::NONE]
            } else {
                [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
            };
            call.rnc = if is_haploid {
                [reason, NoCallReason::None]
            } else {
                [reason, reason]
            };
            call.phased = false;
            call.ft = if block.filter_status() != FilterStatus::Pass {
                Some(block.filter_status())
            } else {
                None
            };
            call.gq = if block.has_gq() { Some(block.gq) } else { None };
            call.dp = Some(block.dp);
            call.min_dp = Some(block.min_dp);
            call.ps = None;
        } else {
            call.gt = if is_haploid {
                [GenotypeAllele::REF, GenotypeAllele::NONE]
            } else {
                [GenotypeAllele::REF, GenotypeAllele::REF]
            };
            call.rnc = [NoCallReason::None; 2];
            call.phased = block.is_phased();
            call.ps = block.phase_set();
            canonicalize_gt_and_ps(&mut call.gt, &mut call.phased, &mut call.ps, ploidy);
            call.ft = Some(block.filter_status());
            call.gq = Some(block.gq);
            call.dp = Some(block.dp);
            call.min_dp = Some(block.min_dp);
        }
    }

    fn fill_from_missing_with_ploidy(
        &self,
        site: &UnifiedSite,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        let total_alleles = 1 + site.alt_alleles.len();
        call.pl.clear();
        call.gt = match ploidy {
            EffectivePloidy::Zero => {
                call.rnc = [NoCallReason::ZeroPloidy, NoCallReason::None];
                [GenotypeAllele::MISSING, GenotypeAllele::NONE]
            }
            EffectivePloidy::Haploid => {
                call.pl.resize(haploid_pl_count(total_alleles), 0);
                call.rnc = [NoCallReason::MissingData, NoCallReason::None];
                [GenotypeAllele::MISSING, GenotypeAllele::NONE]
            }
            EffectivePloidy::Diploid => {
                call.pl.resize(diploid_pl_count(total_alleles), 0);
                call.rnc = [NoCallReason::MissingData, NoCallReason::MissingData];
                [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
            }
        };
        call.phased = false;
        call.ft = None;
        call.gq = None;
        call.dp = None;
        call.min_dp = None;
        call.laa.clear();
        call.ad.clear();
        call.vaf.clear();
        call.ps = None;
    }

    fn fill_from_variant_record_local_with_ploidy(
        &self,
        site: &UnifiedSite,
        var: &VariantRecord,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        if ploidy == EffectivePloidy::Zero {
            self.fill_from_missing_local_with_ploidy(site, EffectivePloidy::Zero, call);
            return;
        }

        let mut local_to_sample: StackVec<usize, 4> = StackVec::new();
        call.gt = project_variant_local_pl_with_ploidy(
            var,
            &site.ref_allele,
            &site.alt_alleles,
            ploidy.as_u8(),
            &mut call.laa,
            &mut call.pl,
            &mut local_to_sample,
        );
        call.phased = var.phased;
        call.ps = var.ps;
        canonicalize_gt_and_ps(&mut call.gt, &mut call.phased, &mut call.ps, ploidy);
        call.rnc = compute_variant_rnc(var, call.gt, ploidy, NoCallReason::LostAllele);

        let m_s = var.alt_alleles.len();
        call.ad.clear();
        call.vaf.clear();

        if !var.ad.is_empty() {
            call.ad.reserve(local_to_sample.len());
            call.ad.push(var.ad[0]);
            for &local_idx in &local_to_sample[1..] {
                let matched_ad = if local_idx <= m_s {
                    var.ad.get(local_idx).copied().unwrap_or(0)
                } else {
                    0
                };
                call.ad.push(matched_ad);
            }
        }

        if !var.vaf.is_empty() {
            call.vaf.reserve(call.laa.len());
            for &local_idx in &local_to_sample[1..] {
                let matched_vaf = if local_idx >= 1 && local_idx <= m_s {
                    var.vaf.get(local_idx - 1).copied().unwrap_or(0.0)
                } else {
                    0.0
                };
                call.vaf.push(matched_vaf);
            }
        }

        let is_called =
            !call.gt[0].is_missing() && (call.gt[1].is_none() || !call.gt[1].is_missing());
        call.ft = if is_called || var.filter != FilterStatus::Pass {
            Some(var.filter)
        } else {
            None
        };
        call.gq = Some(var.gq);
        call.dp = Some(var.dp);
        call.min_dp = var.min_dp;
    }

    fn fill_from_ref_block_local_with_ploidy(
        &self,
        site: &UnifiedSite,
        block: &RefBlock,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        if ploidy == EffectivePloidy::Zero {
            self.fill_from_missing_local_with_ploidy(site, EffectivePloidy::Zero, call);
            return;
        }
        call.laa.clear();
        call.ad.clear();
        call.vaf.clear();
        call.pl.clear();

        let is_haploid = ploidy == EffectivePloidy::Haploid;
        if block.is_missing() {
            let reason = if block.has_partial_gap() {
                NoCallReason::PartialCoverage
            } else if block.dp == 0 {
                NoCallReason::LowDepth
            } else {
                NoCallReason::InputUncalled
            };
            call.gt = if is_haploid {
                [GenotypeAllele::MISSING, GenotypeAllele::NONE]
            } else {
                [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
            };
            call.rnc = if is_haploid {
                [reason, NoCallReason::None]
            } else {
                [reason, reason]
            };
            call.phased = false;
            call.ft = if block.filter_status() != FilterStatus::Pass {
                Some(block.filter_status())
            } else {
                None
            };
            call.gq = if block.has_gq() { Some(block.gq) } else { None };
            call.dp = Some(block.dp);
            call.min_dp = Some(block.min_dp);
            call.ps = None;
        } else {
            call.gt = if is_haploid {
                [GenotypeAllele::REF, GenotypeAllele::NONE]
            } else {
                [GenotypeAllele::REF, GenotypeAllele::REF]
            };
            call.rnc = [NoCallReason::None; 2];
            call.phased = block.is_phased();
            call.ps = block.phase_set();
            canonicalize_gt_and_ps(&mut call.gt, &mut call.phased, &mut call.ps, ploidy);
            call.ft = Some(block.filter_status());
            call.gq = Some(block.gq);
            call.dp = Some(block.dp);
            call.min_dp = Some(block.min_dp);
        }
    }

    fn fill_from_missing_local_with_ploidy(
        &self,
        _site: &UnifiedSite,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        call.laa.clear();
        call.ad.clear();
        call.vaf.clear();
        call.pl.clear();
        call.gt = match ploidy {
            EffectivePloidy::Zero => {
                call.rnc = [NoCallReason::ZeroPloidy, NoCallReason::None];
                [GenotypeAllele::MISSING, GenotypeAllele::NONE]
            }
            EffectivePloidy::Haploid => {
                call.rnc = [NoCallReason::MissingData, NoCallReason::None];
                [GenotypeAllele::MISSING, GenotypeAllele::NONE]
            }
            EffectivePloidy::Diploid => {
                call.rnc = [NoCallReason::MissingData, NoCallReason::MissingData];
                [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
            }
        };
        call.phased = false;
        call.ft = None;
        call.gq = None;
        call.dp = None;
        call.min_dp = None;
        call.ps = None;
    }

    fn fill_from_spanning_variant_local_with_ploidy(
        &self,
        site: &UnifiedSite,
        span_var: &VariantRecord,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        if ploidy == EffectivePloidy::Zero {
            self.fill_from_missing_local_with_ploidy(site, EffectivePloidy::Zero, call);
            return;
        }

        let Some(star_idx) = site
            .alt_alleles
            .iter()
            .position(|a| a.as_slice() == b"*")
            .map(|i| i + 1)
            .filter(|&idx| idx < GenotypeAllele::NONE.0 as usize)
        else {
            // `*` is absent (or unrepresentable in `u16` `GenotypeAllele`/`LAA`). In dense mode,
            // `project_spanning_variant_pl_with_ploidy` maps every non-`*` cohort ALT identically,
            // so evaluating a <=1-ALT proxy site and localizing matches dense bit-for-bit in O(1).
            let mut proxy_alts = CompactSlice::new();
            if !site.alt_alleles.is_empty() {
                proxy_alts.push(AlleleBytes::from_slice(b"N"));
            }
            let proxy_site = UnifiedSite {
                pos: site.pos,
                ref_allele: site.ref_allele.clone(),
                alt_alleles: proxy_alts,
                uncalled_alts: CompactSlice::new(),
                qual: site.qual,
            };
            self.fill_from_spanning_variant_with_ploidy(&proxy_site, span_var, ploidy, call);
            localize_dense_call(call);
            return;
        };

        let star_only = [AlleleBytes::from_slice(b"*")];
        let (mut gt, _) = project_spanning_variant_pl_with_ploidy(
            span_var,
            site.pos,
            &star_only,
            ploidy.as_u8(),
            &mut call.pl,
        );
        let star_global = GenotypeAllele::allele(star_idx as u16);
        for g in &mut gt {
            if g.index() == Some(1) {
                *g = star_global;
            }
        }
        call.gt = gt;
        call.phased = span_var.phased;
        call.ps = span_var.ps;
        canonicalize_gt_and_ps(&mut call.gt, &mut call.phased, &mut call.ps, ploidy);
        call.rnc = compute_variant_rnc(span_var, call.gt, ploidy, NoCallReason::SpanningDeletion);

        call.laa.clear();
        call.laa.push(star_idx as u16);
        call.ad.clear();
        call.vaf.clear();

        if !span_var.ad.is_empty() {
            let mut ref_ad_sum = span_var.ad[0];
            let mut del_ad_sum = 0u16;
            for (s_idx, s_alt) in span_var.alt_alleles.iter().enumerate() {
                let a_ad = span_var.ad.get(s_idx + 1).copied().unwrap_or(0);
                if allele_deletes_pos(span_var.pos, &span_var.ref_allele, s_alt, site.pos) {
                    del_ad_sum = del_ad_sum.saturating_add(a_ad);
                } else {
                    ref_ad_sum = ref_ad_sum.saturating_add(a_ad);
                }
            }
            call.ad.push(ref_ad_sum);
            call.ad.push(del_ad_sum);
        }

        if !span_var.vaf.is_empty() {
            let mut del_vaf_sum = 0.0f32;
            for (s_idx, s_alt) in span_var.alt_alleles.iter().enumerate() {
                if allele_deletes_pos(span_var.pos, &span_var.ref_allele, s_alt, site.pos) {
                    del_vaf_sum += span_var.vaf.get(s_idx).copied().unwrap_or(0.0);
                }
            }
            call.vaf.push(del_vaf_sum.clamp(0.0, 1.0));
        }

        let is_called =
            !call.gt[0].is_missing() && (call.gt[1].is_none() || !call.gt[1].is_missing());
        call.ft = if is_called || span_var.filter != FilterStatus::Pass {
            Some(span_var.filter)
        } else {
            None
        };
        call.gq = Some(span_var.gq);
        call.dp = Some(span_var.dp);
        call.min_dp = span_var.min_dp;
    }

    fn fill_from_spanning_variant_with_ploidy(
        &self,
        site: &UnifiedSite,
        span_var: &VariantRecord,
        ploidy: EffectivePloidy,
        call: &mut SampleGenotypeCall,
    ) {
        if ploidy == EffectivePloidy::Zero {
            self.fill_from_missing_with_ploidy(site, EffectivePloidy::Zero, call);
            return;
        }

        let (gt, _) = project_spanning_variant_pl_with_ploidy(
            span_var,
            site.pos,
            &site.alt_alleles,
            ploidy.as_u8(),
            &mut call.pl,
        );
        call.gt = gt;
        call.phased = span_var.phased;
        call.ps = span_var.ps;
        canonicalize_gt_and_ps(&mut call.gt, &mut call.phased, &mut call.ps, ploidy);
        call.rnc = compute_variant_rnc(span_var, call.gt, ploidy, NoCallReason::SpanningDeletion);

        let k_cohort = site.alt_alleles.len();
        call.laa.clear();
        call.ad.clear();
        call.vaf.clear();

        if !span_var.ad.is_empty() {
            let mut ref_ad_sum = span_var.ad[0];
            let mut del_ad_sum = 0u16;
            for (s_idx, s_alt) in span_var.alt_alleles.iter().enumerate() {
                let a_ad = span_var.ad.get(s_idx + 1).copied().unwrap_or(0);
                if allele_deletes_pos(span_var.pos, &span_var.ref_allele, s_alt, site.pos) {
                    del_ad_sum = del_ad_sum.saturating_add(a_ad);
                } else {
                    ref_ad_sum = ref_ad_sum.saturating_add(a_ad);
                }
            }
            call.ad.reserve(1 + k_cohort);
            call.ad.push(ref_ad_sum);
            for c_alt in &site.alt_alleles {
                if c_alt.as_slice() == b"*" {
                    call.ad.push(del_ad_sum);
                } else {
                    call.ad.push(0);
                }
            }
        }

        if !span_var.vaf.is_empty() {
            let mut del_vaf_sum = 0.0f32;
            for (s_idx, s_alt) in span_var.alt_alleles.iter().enumerate() {
                if allele_deletes_pos(span_var.pos, &span_var.ref_allele, s_alt, site.pos) {
                    del_vaf_sum += span_var.vaf.get(s_idx).copied().unwrap_or(0.0);
                }
            }
            let del_vaf = del_vaf_sum.clamp(0.0, 1.0);
            call.vaf.reserve(k_cohort);
            for c_alt in &site.alt_alleles {
                if c_alt.as_slice() == b"*" {
                    call.vaf.push(del_vaf);
                } else {
                    call.vaf.push(0.0);
                }
            }
        }

        let is_called =
            !call.gt[0].is_missing() && (call.gt[1].is_none() || !call.gt[1].is_missing());
        call.ft = if is_called || span_var.filter != FilterStatus::Pass {
            Some(span_var.filter)
        } else {
            None
        };
        call.gq = Some(span_var.gq);
        call.dp = Some(span_var.dp);
        call.min_dp = span_var.min_dp;
    }
}

#[inline]
pub(crate) fn record_site_evidence(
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
#[allow(clippy::too_many_arguments)]
pub(crate) fn reconcile_short_uncalled_span(
    call: &mut SampleGenotypeCall,
    site: &UnifiedSite,
    var: &VariantRecord,
    ploidy: EffectivePloidy,
    ref_blocks_tail: &[RefBlock],
    variants_tail: &[VariantRecord],
    window_end: u32,
    local_alleles: bool,
    is_pvcf_synthesized: bool,
) {
    if ploidy == EffectivePloidy::Zero {
        return;
    }

    let agg_block = aggregate_ref_blocks_with_variants_scoped(
        ref_blocks_tail,
        variants_tail,
        site.pos,
        site.end_pos().min(window_end),
        is_pvcf_synthesized,
    );

    if agg_block.is_none_or(|agg| agg.is_missing()) {
        let span_reason = match agg_block {
            None => NoCallReason::PartialCoverage,
            Some(agg) if agg.has_partial_gap() => NoCallReason::PartialCoverage,
            Some(agg) if agg.dp == 0 => NoCallReason::LowDepth,
            Some(_) => NoCallReason::InputUncalled,
        };
        if !call.gt[0].is_missing() || call.rnc[0] == NoCallReason::None {
            call.rnc[0] = span_reason;
        }
        if ploidy != EffectivePloidy::Haploid
            && (!call.gt[1].is_missing() || call.rnc[1] == NoCallReason::None)
        {
            call.rnc[1] = span_reason;
        }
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
        if local_alleles && call.laa.is_empty() {
            call.pl.clear();
        }
    }

    if let Some(agg) = agg_block {
        call.dp = Some(call.dp.unwrap_or(agg.dp).min(agg.dp));
        call.min_dp = Some(call.min_dp.unwrap_or(agg.min_dp).min(agg.min_dp));
        if agg.has_gq() {
            call.gq = call.gq.map(|g| g.min(agg.gq));
        }

        if local_alleles {
            let total_local = 1 + call.laa.len();
            if ploidy == EffectivePloidy::Diploid
                && !call.pl.is_empty()
                && call.pl.len() == diploid_pl_count(total_local)
            {
                let mut allele_present: StackVec<bool, 8> = StackVec::with_capacity(total_local);
                allele_present.push(true);
                for &c_idx_u16 in &call.laa {
                    let present = site
                        .alt_alleles
                        .get((c_idx_u16 as usize).saturating_sub(1))
                        .is_some_and(|c_alt| {
                            var.alt_alleles.iter().any(|s_alt| {
                                allele_matches_padded(&var.ref_allele, s_alt, &site.ref_allele, c_alt)
                            })
                        });
                    allele_present.push(present);
                }

                if allele_present[1..].iter().any(|&p| !p) {
                    for k in 1..total_local {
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
                    if let Some(&min_pl) = call.pl.iter().min()
                        && min_pl > 0
                    {
                        for p in &mut call.pl {
                            *p -= min_pl;
                        }
                    }
                }
            }
        } else {
            let total_alleles = 1 + site.alt_alleles.len();
            if ploidy == EffectivePloidy::Diploid
                && call.pl.len() == diploid_pl_count(total_alleles)
            {
                let mut allele_present: StackVec<bool, 8> = StackVec::with_capacity(total_alleles);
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
                    if let Some(&min_pl) = call.pl.iter().min()
                        && min_pl > 0
                    {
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
/// (`span_var`) into a compound heterozygote call (`*`), updating `GT`, `PL`, `AD`, `VAF`, `GQ`,
/// and ensuring `PS` and allele ordering consistency.
///
/// Handles both `0/ALT` local calls and hemizygous-ALT `ALT/ALT` calls observed when a single
/// upstream deleting haplotype (`del_hap_count == 1`) leaves only the intact `ALT` haplotype
/// covered at `site.pos`.
pub(crate) fn merge_compound_het_spanning_del(
    call: &mut SampleGenotypeCall,
    site: &UnifiedSite,
    var: &VariantRecord,
    span_var: &VariantRecord,
    span_ploidy: EffectivePloidy,
    ploidy: EffectivePloidy,
    local_alleles: bool,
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

    let star_allele = GenotypeAllele::allele(star_idx as u16);
    let has_ref = call.gt[0] == GenotypeAllele::REF || call.gt[1] == GenotypeAllele::REF;
    let is_hom_alt = !has_ref
        && call.gt[0] == call.gt[1]
        && call.gt[0].index().is_some()
        && call.gt[0] != star_allele;
    if !has_ref && !is_hom_alt {
        return;
    }

    let hap_deletes = |g: GenotypeAllele| -> bool {
        let Some(local_idx) = g.index() else {
            return false;
        };
        if local_idx == 0 {
            return false;
        }
        span_var
            .alt_alleles
            .get(local_idx - 1)
            .is_some_and(|alt| {
                allele_deletes_pos(span_var.pos, &span_var.ref_allele, alt, site.pos)
            })
    };
    let span_del_hap0 = hap_deletes(span_var.gt[0]);
    let span_del_hap1 = !span_var.is_haploid() && hap_deletes(span_var.gt[1]);
    let del_hap_count = usize::from(span_del_hap0) + usize::from(span_del_hap1);
    if is_hom_alt && (del_hap_count != 1 || span_var.is_haploid()) {
        return;
    }
    let existing_star_count =
        usize::from(call.gt[0] == star_allele) + usize::from(call.gt[1] == star_allele);
    if existing_star_count >= del_hap_count.max(1) {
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

    call.gq = call.gq.map(|g| g.min(span_var.gq));

    let same_phase_set =
        call.phased && span_var.phased && var.ps.is_some() && var.ps == span_var.ps;
    let phase_compatible = same_phase_set
        && (!has_ref || {
            let var_ref_hap0 =
                call.gt[0] == GenotypeAllele::REF && call.gt[1] != GenotypeAllele::REF;
            let var_ref_hap1 =
                call.gt[1] == GenotypeAllele::REF && call.gt[0] != GenotypeAllele::REF;
            (var_ref_hap0 && span_del_hap0 && !span_del_hap1)
                || (var_ref_hap1 && span_del_hap1 && !span_del_hap0)
        });

    if call.gt[0] == GenotypeAllele::REF {
        call.gt[0] = star_allele;
    } else if call.gt[1] == GenotypeAllele::REF {
        call.gt[1] = star_allele;
    } else if phase_compatible && span_del_hap0 {
        call.gt[0] = star_allele;
    } else {
        call.gt[1] = star_allele;
    }

    if local_alleles {
        let star_u16 = star_idx as u16;
        let ins_pos = call.laa.partition_point(|&a| a < star_u16);
        let star_already_in_laa = call.laa.get(ins_pos) == Some(&star_u16);
        let old_laa_len = call.laa.len();
        if !star_already_in_laa {
            call.laa.insert(ins_pos, star_u16);
        }
        let star_local_idx = 1 + ins_pos;

        if !call.ad.is_empty() {
            if !star_already_in_laa {
                call.ad.insert(star_local_idx, 0);
            }
            if let Some(d_idx) = del_local_idx
                && let Some(&del_ad) = span_var.ad.get(d_idx)
                && star_local_idx < call.ad.len()
            {
                call.ad[star_local_idx] = del_ad;
            }
        }
        if !call.vaf.is_empty() {
            if !star_already_in_laa {
                call.vaf.insert(ins_pos, 0.0);
            }
            if let Some(d_idx) = del_local_idx
                && let Some(&del_vaf) = span_var.vaf.get(d_idx - 1)
                && ins_pos < call.vaf.len()
            {
                call.vaf[ins_pos] = del_vaf;
            }
        }

        let new_total_local = 1 + call.laa.len();
        if !star_already_in_laa {
            let old_total_local = 1 + old_laa_len;
            if call.pl.len() == diploid_pl_count(old_total_local) {
                if ins_pos == old_laa_len {
                    call.pl.resize(diploid_pl_count(new_total_local), 0);
                } else {
                    let mut expanded_pl: Vec<u16> =
                        Vec::with_capacity(diploid_pl_count(new_total_local));
                    for nk in 0..new_total_local {
                        for nj in 0..=nk {
                            if nj == star_local_idx || nk == star_local_idx {
                                expanded_pl.push(0);
                            } else {
                                let oj = if nj > star_local_idx { nj - 1 } else { nj };
                                let ok = if nk > star_local_idx { nk - 1 } else { nk };
                                expanded_pl.push(call.pl[diploid_pl_index(oj, ok)]);
                            }
                        }
                    }
                    call.pl = expanded_pl;
                }
            }
        }
        reproject_compound_het_spanning_pl(
            span_var,
            site.pos,
            new_total_local,
            star_local_idx,
            &mut call.pl,
        );
    } else {
        if let Some(d_idx) = del_local_idx {
            if !call.ad.is_empty()
                && star_idx < call.ad.len()
                && let Some(&del_ad) = span_var.ad.get(d_idx)
            {
                call.ad[star_idx] = del_ad;
            }
            if !call.vaf.is_empty()
                && (star_idx - 1) < call.vaf.len()
                && let Some(&del_vaf) = span_var.vaf.get(d_idx - 1)
            {
                call.vaf[star_idx - 1] = del_vaf;
            }
        }
        reproject_compound_het_spanning_pl(
            span_var,
            site.pos,
            1 + site.alt_alleles.len(),
            star_idx,
            &mut call.pl,
        );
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

/// Updates `info_aq` in place with the per-allele Phred-scaled quality (`AQ`) contribution
/// of a single sample `call` for each alternate allele `a in 1..=num_cohort_alts`:
/// `AQ_s(a) = max(0, min_{g not containing a} PL_s(g) - min_{g containing a} PL_s(g))`.
///
/// Missing sample genotypes (`./.` or `.`) always contribute `0` so uncertain `<*>` reference
/// blocks cannot falsely inflate `INFO/AQ` for cohort alternate alleles.
#[inline]
pub(crate) fn update_sample_allele_aq(
    call: &SampleGenotypeCall,
    num_cohort_alts: usize,
    local_alleles: bool,
    info_aq: &mut [u32],
) {
    if num_cohort_alts == 0
        || call.gt[0].is_missing()
        || (!call.is_haploid() && call.gt[1].is_missing())
    {
        return;
    }
    // Fast path: if PL(0/0) == 0 (or PL(0) == 0) or empty in local mode, AQ_s(a) == 0.
    if call.pl.is_empty() || call.pl.first() == Some(&0) {
        return;
    }

    if local_alleles {
        let total_local = 1 + call.laa.len();
        if call.is_haploid() {
            if call.pl.len() == haploid_pl_count(total_local) && call.pl.iter().any(|&p| p > 0) {
                for loc_a in 1..total_local {
                    let cohort_idx = call.laa[loc_a - 1] as usize;
                    if cohort_idx >= 1 && cohort_idx <= num_cohort_alts {
                        let with_a = call.pl[loc_a];
                        let without_a = (0..total_local)
                            .filter(|&i| i != loc_a)
                            .map(|i| call.pl[i])
                            .min()
                            .unwrap_or(0);
                        let s_aq = without_a.saturating_sub(with_a) as u32;
                        info_aq[cohort_idx - 1] = info_aq[cohort_idx - 1].max(s_aq);
                    }
                }
            }
        } else if call.pl.len() == diploid_pl_count(total_local) && call.pl.iter().any(|&p| p > 0)
        {
            for loc_a in 1..total_local {
                let cohort_idx = call.laa[loc_a - 1] as usize;
                if cohort_idx >= 1 && cohort_idx <= num_cohort_alts {
                    let mut min_with_a = u16::MAX;
                    let mut min_without_a = u16::MAX;
                    for k in 0..total_local {
                        for j in 0..=k {
                            let p = call.pl[diploid_pl_index(j, k)];
                            if j == loc_a || k == loc_a {
                                min_with_a = min_with_a.min(p);
                            } else {
                                min_without_a = min_without_a.min(p);
                            }
                        }
                    }
                    if min_with_a < u16::MAX && min_without_a < u16::MAX {
                        let s_aq = min_without_a.saturating_sub(min_with_a) as u32;
                        info_aq[cohort_idx - 1] = info_aq[cohort_idx - 1].max(s_aq);
                    }
                }
            }
        }
        return;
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
                let s_aq = without_a.saturating_sub(with_a) as u32;
                info_aq[a - 1] = info_aq[a - 1].max(s_aq);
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
                let s_aq = min_without_a.saturating_sub(min_with_a) as u32;
                info_aq[a - 1] = info_aq[a - 1].max(s_aq);
            }
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct SampleSweepCursor {
    var_cursor: usize,
    var_overlap_cursor: usize,
    ref_cursor: usize,
}

const TILE_SITES: usize = 32;

#[inline]
pub(crate) fn apply_sample_masking(
    call: &mut SampleGenotypeCall,
    ploidy: EffectivePloidy,
    filter_config: &FilterConfig,
) {
    if ploidy == EffectivePloidy::Zero
        || (filter_config.min_sample_dp == 0 && filter_config.min_sample_gq == 0)
    {
        return;
    }
    let low_dp = filter_config.min_sample_dp > 0
        && call
            .dp
            .is_none_or(|dp| (dp as u32) < filter_config.min_sample_dp);
    let low_gq = filter_config.min_sample_gq > 0
        && call
            .gq
            .is_none_or(|gq| (gq as u32) < filter_config.min_sample_gq);
    let mask_reason = if low_dp {
        Some(NoCallReason::LowDepth)
    } else if low_gq {
        Some(NoCallReason::LowGq)
    } else {
        None
    };
    if let Some(reason) = mask_reason {
        let mut masked_any = false;
        if !call.gt[0].is_missing() {
            call.gt[0] = GenotypeAllele::MISSING;
            call.rnc[0] = reason;
            masked_any = true;
        }
        if !call.gt[1].is_none() && !call.gt[1].is_missing() {
            call.gt[1] = GenotypeAllele::MISSING;
            call.rnc[1] = reason;
            masked_any = true;
        }
        if masked_any {
            call.phased = false;
            call.ps = None;
        }
    }
}

struct TileSlot {
    merged: MergedSiteRecord,
    evidence: (bool, bool, u32),
    rich_accum: RichInfoAccum,
}

impl TileSlot {
    fn new(num_samples: usize) -> Self {
        Self {
            merged: MergedSiteRecord {
                site: UnifiedSite {
                    pos: 0,
                    ref_allele: AlleleBytes::new(),
                    alt_alleles: CompactSlice::new(),
                    uncalled_alts: CompactSlice::new(),
                    qual: 0.0,
                },
                filter: SiteFilter::PASS,
                info_ns: 0,
                info_an: 0,
                info_ac: Vec::new(),
                info_af: Vec::new(),
                info_aq: Vec::new(),
                info_dp: 0,
                rich_info: RichInfoFields::default(),
                samples: SampleColumns::with_capacity(num_samples, 1),
            },
            evidence: (false, false, 0),
            rich_accum: RichInfoAccum::default(),
        }
    }

    #[inline]
    fn reset_for_site(
        &mut self,
        site: &UnifiedSite,
        num_samples: usize,
        prefill_autosomal_ref: bool,
        filter_config: &FilterConfig,
    ) {
        let k = site.alt_alleles.len();
        self.merged.site.clone_from(site);
        self.merged.filter = SiteFilter::PASS;
        self.merged.info_ns = 0;
        self.merged.info_an = 0;
        self.merged.info_dp = 0;
        self.merged.info_ac.clear();
        self.merged.info_ac.resize(k, 0);
        self.merged.info_af.clear();
        self.merged.info_af.resize(k, 0.0);
        self.merged.info_aq.clear();
        self.merged.info_aq.resize(k, 0);
        self.merged.rich_info.clear();
        self.merged.samples.prepare_for_site_with_options(
            num_samples,
            k,
            prefill_autosomal_ref,
            filter_config.emit_rnc,
            filter_config.local_alleles,
        );
        self.evidence = (false, false, 0);
        if filter_config.extra_info.needs_sample_loop() {
            self.rich_accum.reset(k);
        }
    }
}

struct TileGenotypeScratch {
    slots: Vec<TileSlot>,
    cursors: Vec<SampleSweepCursor>,
    call_buf: SampleGenotypeCall,
}

impl TileGenotypeScratch {
    fn new() -> Self {
        Self {
            slots: Vec::with_capacity(TILE_SITES),
            cursors: Vec::new(),
            call_buf: SampleGenotypeCall::default(),
        }
    }
}

thread_local! {
    static TILE_SCRATCH: RefCell<TileGenotypeScratch> = RefCell::new(TileGenotypeScratch::new());
}

#[inline]
fn ref_block_qualifies_fast(
    b: &RefBlock,
    next: Option<&RefBlock>,
    site_pos: u32,
    span_end: u32,
    filter_config: &FilterConfig,
) -> bool {
    site_pos <= span_end
        && b.start <= site_pos
        && b.end >= span_end
        && !b.is_missing()
        && !b.is_haploid()
        && b.pl_00 == 0
        && !b.is_phased()
        && (b.dp as u32) >= filter_config.min_sample_dp
        && (filter_config.min_sample_gq == 0
            || (b.has_gq() && (b.gq as u32) >= filter_config.min_sample_gq))
        && next.is_none_or(|n| n.start > span_end)
}

#[inline]
fn record_sample_call_into_merged(
    merged: &mut MergedSiteRecord,
    evidence: &mut (bool, bool, u32),
    rich_accum: Option<&mut RichInfoAccum>,
    call: &SampleGenotypeCall,
    ploidy: EffectivePloidy,
    k: usize,
    local_alleles: bool,
) {
    if ploidy != EffectivePloidy::Zero {
        evidence.2 += 1;
    }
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
    if let Some(accum) = rich_accum {
        accum.observe_call(call, local_alleles);
    }
    update_sample_allele_aq(call, k, local_alleles, &mut merged.info_aq);
}

/// Populates `call` from an active upstream spanning deletion (`span_var`), emitting `*` alleles
/// (and recording `pending_evidence`) when `filter_config.spanning_deletions` is enabled, or
/// masking `call` to missing (`./.` / `.`, `RNC` `--` / `-`) otherwise.
#[inline]
#[allow(clippy::too_many_arguments)]
fn apply_active_spanning_deletion<A: FormatAggregator>(
    site: &UnifiedSite,
    span_var: &VariantRecord,
    span_ploidy: EffectivePloidy,
    filter_config: &FilterConfig,
    aggregator: &A,
    pending_evidence: &mut Option<(FilterStatus, EffectivePloidy)>,
    call: &mut SampleGenotypeCall,
) {
    if filter_config.spanning_deletions {
        *pending_evidence = Some((span_var.filter, span_ploidy));
        if filter_config.local_alleles {
            aggregator.fill_from_spanning_variant_local_with_ploidy(
                site,
                span_var,
                span_ploidy,
                call,
            );
        } else {
            aggregator.fill_from_spanning_variant_with_ploidy(site, span_var, span_ploidy, call);
        }
    } else {
        if filter_config.local_alleles {
            aggregator.fill_from_missing_local_with_ploidy(site, span_ploidy, call);
        } else {
            aggregator.fill_from_missing_with_ploidy(site, span_ploidy, call);
        }
        if span_ploidy != EffectivePloidy::Zero {
            call.rnc = if span_ploidy == EffectivePloidy::Haploid {
                [NoCallReason::SpanningDeletion, NoCallReason::None]
            } else {
                [NoCallReason::SpanningDeletion, NoCallReason::SpanningDeletion]
            };
            call.dp = Some(span_var.dp);
            call.min_dp = span_var.min_dp;
        }
    }
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn genotype_sample_call_into<A: FormatAggregator>(
    merged: &mut MergedSiteRecord,
    evidence: &mut (bool, bool, u32),
    rich_accum: Option<&mut RichInfoAccum>,
    call: &mut SampleGenotypeCall,
    variants: &[VariantRecord],
    ref_blocks: &[RefBlock],
    var_cursor: usize,
    var_overlap_cursor: usize,
    ref_cursor: usize,
    s_idx: usize,
    site_pos: u32,
    site_end: u32,
    span_end: u32,
    k: usize,
    window_end: u32,
    contig_ploidy: Option<&ContigPloidyContext>,
    active_span_del: Option<(&VariantRecord, EffectivePloidy)>,
    is_pvcf_synthesized: bool,
    filter_config: &FilterConfig,
    aggregator: &A,
) {
    let local_alleles = filter_config.local_alleles;
    let mut pending_evidence: Option<(FilterStatus, EffectivePloidy)> = None;
    let ploidy = if var_cursor < variants.len() && variants[var_cursor].pos == site_pos {
        let var = &variants[var_cursor];
        let ploidy =
            resolve_effective_ploidy(contig_ploidy, s_idx, site_pos, site_end, var.is_haploid());
        let var_has_called_alt = (0..var.alt_alleles.len())
            .any(|alt_idx| is_local_allele_called(var, alt_idx + 1, ploidy));

        if !var_has_called_alt && let Some((span_var, span_ploidy)) = active_span_del {
            apply_active_spanning_deletion(
                &merged.site,
                span_var,
                span_ploidy,
                filter_config,
                aggregator,
                &mut pending_evidence,
                call,
            );
            span_ploidy
        } else {
            pending_evidence = Some((var.filter, ploidy));
            if local_alleles {
                aggregator.fill_from_variant_record_local_with_ploidy(
                    &merged.site,
                    var,
                    ploidy,
                    call,
                );
            } else {
                aggregator.fill_from_variant_record_with_ploidy(&merged.site, var, ploidy, call);
            }
            if ploidy != EffectivePloidy::Zero && !var_has_called_alt && var.end_pos() < site_end {
                reconcile_short_uncalled_span(
                    call,
                    &merged.site,
                    var,
                    ploidy,
                    &ref_blocks[ref_cursor..],
                    &variants[var_overlap_cursor..],
                    window_end,
                    local_alleles,
                    is_pvcf_synthesized,
                );
            }
            if filter_config.spanning_deletions
                && var_has_called_alt
                && let Some((span_var, span_ploidy)) = active_span_del
            {
                merge_compound_het_spanning_del(
                    call,
                    &merged.site,
                    var,
                    span_var,
                    span_ploidy,
                    ploidy,
                    local_alleles,
                );
            }
            ploidy
        }
    } else if let Some((span_var, span_ploidy)) = active_span_del {
        apply_active_spanning_deletion(
            &merged.site,
            span_var,
            span_ploidy,
            filter_config,
            aggregator,
            &mut pending_evidence,
            call,
        );
        span_ploidy
    } else if let Some(agg_block) = aggregate_ref_blocks_with_variants_scoped(
        &ref_blocks[ref_cursor..],
        &variants[var_overlap_cursor..],
        site_pos,
        span_end,
        is_pvcf_synthesized,
    ) {
        let ploidy = resolve_effective_ploidy(
            contig_ploidy,
            s_idx,
            site_pos,
            site_end,
            agg_block.is_haploid(),
        );
        if local_alleles {
            aggregator.fill_from_ref_block_local_with_ploidy(&merged.site, &agg_block, ploidy, call);
        } else {
            aggregator.fill_from_ref_block_with_ploidy(&merged.site, &agg_block, ploidy, call);
        }
        ploidy
    } else {
        let ploidy = resolve_effective_ploidy(contig_ploidy, s_idx, site_pos, site_end, false);
        if local_alleles {
            aggregator.fill_from_missing_local_with_ploidy(&merged.site, ploidy, call);
        } else {
            aggregator.fill_from_missing_with_ploidy(&merged.site, ploidy, call);
        }
        ploidy
    };

    let was_called_before = !call.gt[0].is_missing()
        && (ploidy == EffectivePloidy::Haploid || !call.gt[1].is_missing());
    apply_sample_masking(call, ploidy, filter_config);
    let is_called_after = !call.gt[0].is_missing()
        && (ploidy == EffectivePloidy::Haploid || !call.gt[1].is_missing());
    if let Some((ev_filter, ev_ploidy)) = pending_evidence
        && !(was_called_before && !is_called_after)
    {
        record_site_evidence(evidence, ev_filter, ev_ploidy);
    }
    record_sample_call_into_merged(
        merged,
        evidence,
        rich_accum,
        call,
        ploidy,
        k,
        local_alleles,
    );
}

#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn try_fill_fast_ref_run(
    tile_slots: &mut [TileSlot],
    ref_blocks: &[RefBlock],
    ref_cursor: usize,
    s_idx: usize,
    t: &mut usize,
    t_len: usize,
    tile_pos: &[u32; TILE_SITES],
    tile_clamped_end: &[u32; TILE_SITES],
    tile_k: &[usize; TILE_SITES],
    limit_pos: u32,
    needs_rich: bool,
    filter_config: &FilterConfig,
) -> bool {
    let site_pos = tile_pos[*t];
    let span_end = tile_clamped_end[*t];
    if span_end >= limit_pos {
        return false;
    }
    let Some(b) = ref_blocks.get(ref_cursor) else {
        return false;
    };
    let next = ref_blocks.get(ref_cursor + 1);
    if !ref_block_qualifies_fast(b, next, site_pos, span_end, filter_config) {
        return false;
    }
    let block_end = b.end;
    let next_start = next.map_or(u32::MAX, |n| n.start);
    let dp = b.dp;
    let prep = PreparedAutosomalRef::from_block(b);

    while *t < t_len {
        let s_pos = tile_pos[*t];
        let s_end = tile_clamped_end[*t];
        if s_pos > s_end || s_end >= limit_pos || s_end > block_end || next_start <= s_end {
            break;
        }
        let slot = &mut tile_slots[*t];
        slot.evidence.2 += 1;
        slot.merged.info_dp = slot.merged.info_dp.saturating_add(dp as u32);
        slot.merged.info_an += 2;
        slot.merged.info_ns += 1;
        if needs_rich {
            slot.rich_accum.n_diploid_called += 1;
        }
        slot.merged
            .samples
            .write_prepared_autosomal_ref_at(s_idx, prep, tile_k[*t]);
        *t += 1;
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn genotype_single_sample_at_site<A: FormatAggregator>(
    slot: &mut TileSlot,
    call: &mut SampleGenotypeCall,
    variants: &[VariantRecord],
    ref_blocks: &[RefBlock],
    cur: &mut SampleSweepCursor,
    s_idx: usize,
    site_pos: u32,
    site_end: u32,
    span_end: u32,
    k: usize,
    window_end: u32,
    contig_ploidy: Option<&ContigPloidyContext>,
    active_span_del: Option<(&VariantRecord, EffectivePloidy)>,
    allow_fast_ref: bool,
    is_pvcf_synthesized: bool,
    filter_config: &FilterConfig,
    aggregator: &A,
) {
    let needs_rich = filter_config.extra_info.needs_sample_loop();
    let has_var_at_site = cur.var_cursor < variants.len() && variants[cur.var_cursor].pos == site_pos;
    if !has_var_at_site && active_span_del.is_none() {
        let no_var_overlap = cur.var_overlap_cursor == cur.var_cursor
            && variants
                .get(cur.var_cursor)
                .is_none_or(|v| v.pos > span_end);
        if allow_fast_ref
            && no_var_overlap
            && let Some(b) = ref_blocks.get(cur.ref_cursor)
            && ref_block_qualifies_fast(
                b,
                ref_blocks.get(cur.ref_cursor + 1),
                site_pos,
                span_end,
                filter_config,
            )
        {
            let prep = PreparedAutosomalRef::from_block(b);
            slot.evidence.2 += 1;
            slot.merged.info_dp = slot.merged.info_dp.saturating_add(b.dp as u32);
            slot.merged.info_an += 2;
            slot.merged.info_ns += 1;
            if needs_rich {
                slot.rich_accum.n_diploid_called += 1;
            }
            slot.merged
                .samples
                .write_prepared_autosomal_ref_at(s_idx, prep, k);
            return;
        }
    }

    genotype_sample_call_into(
        &mut slot.merged,
        &mut slot.evidence,
        needs_rich.then_some(&mut slot.rich_accum),
        call,
        variants,
        ref_blocks,
        cur.var_cursor,
        cur.var_overlap_cursor,
        cur.ref_cursor,
        s_idx,
        site_pos,
        site_end,
        span_end,
        k,
        window_end,
        contig_ploidy,
        active_span_del,
        is_pvcf_synthesized,
        filter_config,
        aggregator,
    );
    slot.merged.samples.write_ref_at(s_idx, call);
}

#[allow(clippy::too_many_arguments)]
fn for_each_genotyped_site_slice_impl<A, F>(
    sample_windows: &[PackedWindowBuffer],
    sites_slice: &[UnifiedSite],
    unified_window: Option<&UnifiedWindow>,
    slice_start: usize,
    window_end: u32,
    contig_ploidy: Option<&ContigPloidyContext>,
    filter_config: &FilterConfig,
    aggregator: &A,
    mut on_site: F,
) -> Result<usize>
where
    A: FormatAggregator,
    F: FnMut(&MergedSiteRecord) -> Result<()>,
{
    if sites_slice.is_empty() {
        return Ok(0);
    }

    let num_samples = sample_windows.len();
    let num_sites = sites_slice.len();
    let first_pos = sites_slice[0].pos;
    let is_autosomal = contig_ploidy.is_none_or(|ctx| ctx.kind() == ContigPloidyKind::Autosomal);
    let allow_fast_ref = is_autosomal && aggregator.allows_direct_ref_block_soa();

    TILE_SCRATCH.with(|cell| {
        let mut scratch = cell.borrow_mut();
        let tile_target = num_sites.min(TILE_SITES);
        while scratch.slots.len() < tile_target {
            scratch.slots.push(TileSlot::new(num_samples));
        }

        scratch.cursors.clear();
        scratch.cursors.reserve(num_samples);
        if let Some(uw) = unified_window {
            for (sample_buf, &max_span) in
                sample_windows.iter().zip(uw.sample_max_var_span.iter())
            {
                let variants = &sample_buf.variants;
                let ref_blocks = &sample_buf.ref_blocks;
                let var_cursor = variants.partition_point(|v| v.pos < first_pos);
                let mut var_overlap_cursor = if max_span == 0 {
                    var_cursor
                } else {
                    variants[..var_cursor]
                        .partition_point(|v| v.pos < first_pos.saturating_sub(max_span))
                };
                while var_overlap_cursor < var_cursor
                    && variants[var_overlap_cursor].end_pos() < first_pos
                {
                    var_overlap_cursor += 1;
                }
                let ref_cursor = ref_blocks.partition_point(|b| b.end < first_pos);
                scratch.cursors.push(SampleSweepCursor {
                    var_cursor,
                    var_overlap_cursor,
                    ref_cursor,
                });
            }
        } else {
            for sample_buf in sample_windows {
                let max_span = sample_buf
                    .variants
                    .iter()
                    .map(|v| v.ref_allele.len().saturating_sub(1) as u32)
                    .max()
                    .unwrap_or(0);
                let variants = &sample_buf.variants;
                let ref_blocks = &sample_buf.ref_blocks;
                let var_cursor = variants.partition_point(|v| v.pos < first_pos);
                let mut var_overlap_cursor = if max_span == 0 {
                    var_cursor
                } else {
                    variants[..var_cursor]
                        .partition_point(|v| v.pos < first_pos.saturating_sub(max_span))
                };
                while var_overlap_cursor < var_cursor
                    && variants[var_overlap_cursor].end_pos() < first_pos
                {
                    var_overlap_cursor += 1;
                }
                let ref_cursor = ref_blocks.partition_point(|b| b.end < first_pos);
                scratch.cursors.push(SampleSweepCursor {
                    var_cursor,
                    var_overlap_cursor,
                    ref_cursor,
                });
            }
        }

        let TileGenotypeScratch {
            slots: tile_slots,
            cursors,
            call_buf,
            ..
        } = &mut *scratch;

        let mut tile_pos = [0u32; TILE_SITES];
        let mut tile_end = [0u32; TILE_SITES];
        let mut tile_clamped_end = [0u32; TILE_SITES];
        let mut tile_k = [0usize; TILE_SITES];
        let mut tile_has_span_del = [false; TILE_SITES];

        for tile_offset in (0..num_sites).step_by(TILE_SITES) {
            let t_len = (num_sites - tile_offset).min(TILE_SITES);
            let mut tile_max_end = 0u32;

            for t in 0..t_len {
                let global_idx = slice_start + tile_offset + t;
                let site = &sites_slice[tile_offset + t];
                let s_end = site.end_pos();
                let clamped_end = s_end.min(window_end);
                tile_pos[t] = site.pos;
                tile_end[t] = s_end;
                tile_clamped_end[t] = clamped_end;
                tile_k[t] = site.alt_alleles.len();
                tile_has_span_del[t] =
                    unified_window.is_none_or(|uw| uw.site_has_span_del[global_idx]);
                tile_max_end = tile_max_end.max(clamped_end);
                tile_slots[t].reset_for_site(site, num_samples, allow_fast_ref, filter_config);
            }

            let tile_start_pos = tile_pos[0];
            let needs_rich = filter_config.extra_info.needs_sample_loop();

            for (s_idx, (sample_buf, cur)) in
                sample_windows.iter().zip(cursors.iter_mut()).enumerate()
            {
                let variants = &sample_buf.variants;
                let ref_blocks = &sample_buf.ref_blocks;

                while cur.var_cursor < variants.len() && variants[cur.var_cursor].pos < tile_start_pos
                {
                    cur.var_cursor += 1;
                }
                while cur.var_overlap_cursor < cur.var_cursor
                    && variants[cur.var_overlap_cursor].end_pos() < tile_start_pos
                {
                    cur.var_overlap_cursor += 1;
                }

                let no_vars_in_tile = cur.var_overlap_cursor == cur.var_cursor
                    && (cur.var_cursor >= variants.len()
                        || variants[cur.var_cursor].pos > tile_max_end);

                if no_vars_in_tile && allow_fast_ref {
                    let mut t = 0usize;
                    while t < t_len {
                        let site_pos = tile_pos[t];
                        let span_end = tile_clamped_end[t];
                        while cur.ref_cursor < ref_blocks.len()
                            && ref_blocks[cur.ref_cursor].end < site_pos
                        {
                            cur.ref_cursor += 1;
                        }
                        if try_fill_fast_ref_run(
                            tile_slots,
                            ref_blocks,
                            cur.ref_cursor,
                            s_idx,
                            &mut t,
                            t_len,
                            &tile_pos,
                            &tile_clamped_end,
                            &tile_k,
                            u32::MAX,
                            needs_rich,
                            filter_config,
                        ) {
                            continue;
                        }

                        let slot = &mut tile_slots[t];
                        let ploidy = if let Some(agg_block) =
                            aggregate_ref_blocks(&ref_blocks[cur.ref_cursor..], site_pos, span_end)
                        {
                            let ploidy = if agg_block.is_haploid() {
                                EffectivePloidy::Haploid
                            } else {
                                EffectivePloidy::Diploid
                            };
                            if filter_config.local_alleles {
                                aggregator.fill_from_ref_block_local_with_ploidy(
                                    &slot.merged.site,
                                    &agg_block,
                                    ploidy,
                                    call_buf,
                                );
                            } else {
                                aggregator.fill_from_ref_block_with_ploidy(
                                    &slot.merged.site,
                                    &agg_block,
                                    ploidy,
                                    call_buf,
                                );
                            }
                            ploidy
                        } else {
                            if filter_config.local_alleles {
                                aggregator.fill_from_missing_local_with_ploidy(
                                    &slot.merged.site,
                                    EffectivePloidy::Diploid,
                                    call_buf,
                                );
                            } else {
                                aggregator.fill_from_missing_with_ploidy(
                                    &slot.merged.site,
                                    EffectivePloidy::Diploid,
                                    call_buf,
                                );
                            }
                            EffectivePloidy::Diploid
                        };
                        apply_sample_masking(call_buf, ploidy, filter_config);
                        record_sample_call_into_merged(
                            &mut slot.merged,
                            &mut slot.evidence,
                            needs_rich.then_some(&mut slot.rich_accum),
                            call_buf,
                            ploidy,
                            tile_k[t],
                            filter_config.local_alleles,
                        );
                        slot.merged.samples.write_ref_at(s_idx, call_buf);
                        t += 1;
                    }
                } else {
                    let mut t = 0usize;
                    while t < t_len {
                        let site_pos = tile_pos[t];
                        let site_end = tile_end[t];
                        let span_end = tile_clamped_end[t];
                        advance_sample_cursors(
                            variants,
                            ref_blocks,
                            &mut cur.var_cursor,
                            &mut cur.var_overlap_cursor,
                            &mut cur.ref_cursor,
                            site_pos,
                        );

                        let no_overlap_vars = cur.var_overlap_cursor == cur.var_cursor;
                        if allow_fast_ref && no_overlap_vars {
                            let next_var_pos =
                                variants.get(cur.var_cursor).map_or(u32::MAX, |v| v.pos);
                            if try_fill_fast_ref_run(
                                tile_slots,
                                ref_blocks,
                                cur.ref_cursor,
                                s_idx,
                                &mut t,
                                t_len,
                                &tile_pos,
                                &tile_clamped_end,
                                &tile_k,
                                next_var_pos,
                                needs_rich,
                                filter_config,
                            ) {
                                continue;
                            }
                        }

                        let active_span_del = if tile_has_span_del[t] && !no_overlap_vars {
                            if let Some(uw) = unified_window {
                                let global_idx = slice_start + tile_offset + t;
                                let span_s = uw.span_del_offsets[global_idx] as usize;
                                let span_e = uw.span_del_offsets[global_idx + 1] as usize;
                                let span_slice = &uw.span_del_carriers[span_s..span_e];
                                span_slice
                                    .binary_search_by_key(&(s_idx as u32), |c| c.sample_idx)
                                    .ok()
                                    .map(|found| {
                                        let v = &variants[span_slice[found].var_idx as usize];
                                        let v_ploidy = resolve_effective_ploidy(
                                            contig_ploidy,
                                            s_idx,
                                            site_pos,
                                            site_end,
                                            v.is_haploid(),
                                        );
                                        (v, v_ploidy)
                                    })
                            } else {
                                let mut found: Option<(&VariantRecord, EffectivePloidy)> = None;
                                for v in &variants[cur.var_overlap_cursor..cur.var_cursor] {
                                    if v.end_pos() >= site_pos {
                                        let v_ploidy = resolve_effective_ploidy(
                                            contig_ploidy,
                                            s_idx,
                                            site_pos,
                                            site_end,
                                            v.is_haploid(),
                                        );
                                        if has_called_spanning_deletion(v, site_pos, v_ploidy) {
                                            found = Some((v, v_ploidy));
                                        }
                                    }
                                }
                                found
                            }
                        } else {
                            None
                        };

                        genotype_single_sample_at_site(
                            &mut tile_slots[t],
                            call_buf,
                            variants,
                            ref_blocks,
                            cur,
                            s_idx,
                            site_pos,
                            site_end,
                            span_end,
                            tile_k[t],
                            window_end,
                            contig_ploidy,
                            active_span_del,
                            allow_fast_ref,
                            sample_buf.is_pvcf_synthesized,
                            filter_config,
                            aggregator,
                        );
                        t += 1;
                    }
                }
            }

            for slot in tile_slots.iter_mut().take(t_len) {
                finalize_merged_site(
                    &mut slot.merged,
                    slot.evidence,
                    needs_rich.then_some(&slot.rich_accum),
                    filter_config,
                );
                on_site(&slot.merged)?;
            }
        }

        Ok(num_sites)
    })
}

/// Streams genotyped cohort sites in `[window_start, window_end]` one site at a time into `on_site`,
/// reusing cache-tiled [`MergedSiteRecord`] buffers across the Micro-Window.
/// Returns the total number of cohort sites emitted.
#[allow(clippy::too_many_arguments)]
pub fn for_each_genotyped_site_with_context<A, F>(
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
    contig_ploidy: Option<&ContigPloidyContext>,
    filter_config: &FilterConfig,
    aggregator: &A,
    on_site: F,
) -> Result<usize>
where
    A: FormatAggregator,
    F: FnMut(&MergedSiteRecord) -> Result<()>,
{
    let unified = unify_window_sites_with_carriers(
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        contig_ploidy,
        filter_config.spanning_deletions,
    );
    if unified.sites.is_empty() {
        return Ok(0);
    }
    for_each_genotyped_site_slice_indexed(
        sample_windows,
        &unified,
        0,
        unified.sites.len(),
        window_end,
        contig_ploidy,
        filter_config,
        aggregator,
        on_site,
    )
}

/// Streams genotyped cohort sites for a slice `slice_start..slice_end` of a [`UnifiedWindow`]
/// using precomputed CSR carrier metadata and cache-tiled sample-outer traversal.
#[allow(clippy::too_many_arguments)]
pub fn for_each_genotyped_site_slice_indexed<A, F>(
    sample_windows: &[PackedWindowBuffer],
    unified_window: &UnifiedWindow,
    slice_start: usize,
    slice_end: usize,
    window_end: u32,
    contig_ploidy: Option<&ContigPloidyContext>,
    filter_config: &FilterConfig,
    aggregator: &A,
    on_site: F,
) -> Result<usize>
where
    A: FormatAggregator,
    F: FnMut(&MergedSiteRecord) -> Result<()>,
{
    let sites_slice = &unified_window.sites[slice_start..slice_end];
    for_each_genotyped_site_slice_impl(
        sample_windows,
        sites_slice,
        Some(unified_window),
        slice_start,
        window_end,
        contig_ploidy,
        filter_config,
        aggregator,
        on_site,
    )
}

/// Resolves the effective ploidy of `s_idx` at `[site_pos, site_end]` given an optional
/// pre-resolved [`ContigPloidyContext`].
#[inline]
pub(crate) fn resolve_effective_ploidy(
    ploidy_context: Option<&ContigPloidyContext>,
    s_idx: usize,
    site_pos: u32,
    site_end: u32,
    record_is_haploid: bool,
) -> EffectivePloidy {
    match ploidy_context {
        Some(ctx) => ctx.effective_ploidy_for_sample(s_idx, site_pos, site_end, record_is_haploid),
        None => {
            if record_is_haploid {
                EffectivePloidy::Haploid
            } else {
                EffectivePloidy::Diploid
            }
        }
    }
}

/// Advances a sample's two-pointer cursors (`var_cursor`, `var_overlap_cursor`, `ref_cursor`)
/// to `site_pos`.
#[inline]
pub(crate) fn advance_sample_cursors(
    variants: &[VariantRecord],
    ref_blocks: &[RefBlock],
    var_cursor: &mut usize,
    var_overlap_cursor: &mut usize,
    ref_cursor: &mut usize,
    site_pos: u32,
) {
    while *var_cursor < variants.len() && variants[*var_cursor].pos < site_pos {
        *var_cursor += 1;
    }
    while *var_overlap_cursor < *var_cursor && variants[*var_overlap_cursor].end_pos() < site_pos {
        *var_overlap_cursor += 1;
    }
    while *ref_cursor < ref_blocks.len() && ref_blocks[*ref_cursor].end < site_pos {
        *ref_cursor += 1;
    }
}

/// Genotypes a single sample at `merged.site` using pre-positioned sample cursors, updates
/// `site_evidence` and cohort `INFO` counters (`DP`, `NS`, `AN`, `AC`, `AQ`), and appends the
/// resulting `SampleGenotypeCall` to `merged.samples`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn genotype_sample_with_cursors<A: FormatAggregator>(
    merged: &mut MergedSiteRecord,
    site_evidence: &mut (bool, bool, u32),
    rich_accum: Option<&mut RichInfoAccum>,
    sample_buf: &PackedWindowBuffer,
    s_idx: usize,
    var_cursor: usize,
    var_overlap_cursor: usize,
    ref_cursor: usize,
    window_end: u32,
    ploidy_context: Option<&ContigPloidyContext>,
    filter_config: &FilterConfig,
    aggregator: &A,
) {
    let variants = &sample_buf.variants;
    let ref_blocks = &sample_buf.ref_blocks;
    let site_pos = merged.site.pos;
    let site_end = merged.site.end_pos();

    // Check if any upstream variant (`pos < site_pos && end_pos >= site_pos`) has a called
    // deletion overlapping `site_pos` (emitted as `*` when `spanning_deletions` is enabled, or
    // masked to missing with `RNC=-` when `--no-spanning-deletions` is set).
    let mut active_span_del: Option<(&VariantRecord, EffectivePloidy)> = None;
    for v in &variants[var_overlap_cursor..var_cursor] {
        if v.end_pos() >= site_pos {
            let v_ploidy =
                resolve_effective_ploidy(ploidy_context, s_idx, site_pos, site_end, v.is_haploid());
            if has_called_spanning_deletion(v, site_pos, v_ploidy) {
                active_span_del = Some((v, v_ploidy));
            }
        }
    }

    let k = merged.info_aq.len();
    let mut call = SampleGenotypeCall::default();
    genotype_sample_call_into(
        merged,
        site_evidence,
        rich_accum,
        &mut call,
        variants,
        ref_blocks,
        var_cursor,
        var_overlap_cursor,
        ref_cursor,
        s_idx,
        site_pos,
        site_end,
        site_end.min(window_end),
        k,
        window_end,
        ploidy_context,
        active_span_del,
        sample_buf.is_pvcf_synthesized,
        filter_config,
        aggregator,
    );
    merged.samples.push(call);
}

/// Finalizes `INFO/AF`, site-level `FILTER` (`PASS` or `<REASON>`), and opt-in `rich_info`
/// for `merged` from `site_evidence = (saw_pass, saw_low_qual, eligible_samples)` and `filter_config`.
pub(crate) fn finalize_merged_site(
    merged: &mut MergedSiteRecord,
    evidence: (bool, bool, u32),
    rich_accum: Option<&RichInfoAccum>,
    filter_config: &FilterConfig,
) {
    for (af_slot, &ac) in merged.info_af.iter_mut().zip(merged.info_ac.iter()) {
        *af_slot = compute_af(ac, merged.info_an);
    }

    let (saw_pass, saw_low_qual, eligible_samples) = evidence;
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

    let extra = filter_config.extra_info;
    let hp_alleles = if filter_config.max_homopolymer_alleles > 0
        || extra.contains(ExtraInfoFlags::HP)
    {
        Some(merged.site.max_homopolymer_indel_alleles())
    } else {
        None
    };

    // 5. Homopolymer: multi-allele called single-base homopolymer indel stutter ladder
    if filter_config.max_homopolymer_alleles > 0
        && hp_alleles.unwrap_or(0) >= filter_config.max_homopolymer_alleles
    {
        filter.insert(SiteFilter::HOMOPOLYMER);
    }

    merged.filter = filter;

    if !extra.is_empty() {
        let mut rich = RichInfoFields {
            flags: extra,
            ..RichInfoFields::default()
        };
        if extra.contains(ExtraInfoFlags::MAF) {
            rich.maf = Some(compute_maf(&merged.info_ac, merged.info_an));
        }
        if extra.contains(ExtraInfoFlags::F_MISSING) {
            let f_miss = if eligible_samples == 0 {
                1.0
            } else {
                compute_af(
                    eligible_samples.saturating_sub(merged.info_ns),
                    eligible_samples,
                )
            };
            rich.f_missing = Some(f_miss);
        }
        if extra.contains(ExtraInfoFlags::HP) {
            rich.hp = hp_alleles.map(|h| h as u32);
        }
        if let Some(acc) = rich_accum {
            if extra.contains(ExtraInfoFlags::AC_HOM) {
                rich.ac_hom.clone_from(&acc.ac_hom);
            }
            if extra.contains(ExtraInfoFlags::AC_HET) {
                rich.ac_het.clone_from(&acc.ac_het);
            }
            if extra.contains(ExtraInfoFlags::AC_HEMI) {
                rich.ac_hemi.clone_from(&acc.ac_hemi);
            }
            if extra.contains(ExtraInfoFlags::HWE) || extra.contains(ExtraInfoFlags::EXC_HET) {
                let k = acc.ac_hom.len();
                if extra.contains(ExtraInfoFlags::HWE) {
                    rich.hwe.reserve(k);
                }
                if extra.contains(ExtraInfoFlags::EXC_HET) {
                    rich.exc_het.reserve(k);
                }
                for idx in 0..k {
                    // Per-ALT one-vs-rest biallelic collapse (matches `bcftools norm -m -any | bcftools +fill-tags`):
                    // every called diploid genotype carrying 0 copies of ALT `idx` counts as `n_hom_other`.
                    let n_hom_alt = acc.ac_hom[idx] / 2;
                    let n_het = acc.ac_het[idx];
                    let n_hom_other = acc
                        .n_diploid_called
                        .saturating_sub(n_het.saturating_add(n_hom_alt));
                    let (hwe, exc_het) = exact_hwe_and_exchet(n_hom_other, n_het, n_hom_alt);
                    if extra.contains(ExtraInfoFlags::HWE) {
                        rich.hwe.push(hwe);
                    }
                    if extra.contains(ExtraInfoFlags::EXC_HET) {
                        rich.exc_het.push(exc_het);
                    }
                }
            }
            if extra.contains(ExtraInfoFlags::AB) {
                rich.ab.reserve(acc.ab_sum.len());
                for (&sum, &cnt) in acc.ab_sum.iter().zip(acc.ab_cnt.iter()) {
                    rich.ab.push(if cnt > 0 {
                        Some((sum / cnt as f64) as f32)
                    } else {
                        None
                    });
                }
            }
            if extra.contains(ExtraInfoFlags::PASS_AC) {
                rich.pass_ac.clone_from(&acc.pass_ac);
            }
        }
        merged.rich_info = rich;
    }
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
    let owned_ctx = ploidy_context.map(|(contig_name, sample_names, cfg)| {
        ContigPloidyContext::new(contig_name, sample_names, cfg)
    });
    let mut merged_records = Vec::new();
    let _ = for_each_genotyped_site_with_context(
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        owned_ctx.as_ref(),
        filter_config,
        aggregator,
        |rec| {
            merged_records.push(rec.clone());
            Ok(())
        },
    );
    merged_records
}

#[cfg(test)]
mod tests {
    use crate::schema::CompactSlice;
    use super::*;
    use crate::schema::{AlleleBytes, FilterStatus};
    use crate::compact_slice;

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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 35,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![350, 0, 320, 400, 380, 900],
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            gq: 60,
            dp: 22,
            min_dp: None,
            ad: compact_slice![0, 22, 0],
            vaf: compact_slice![1.0, 0.0],
            pl: compact_slice![600, 60, 0, 620, 80, 900],
            ps: None,
        });

        let merged = genotype_window_with_config(
            &[s0, s1],
            1,
            2000,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 12,
            dp: 8,
            min_dp: None,
            ad: compact_slice![4, 4, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![120, 0, 100, 150, 130, 300],
            ps: None,
        });
        s0.variants.push(VariantRecord {
            pos: 200,
            qual: 25.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
            phased: false,
            gq: 25,
            dp: 20,
            min_dp: None,
            ad: compact_slice![20, 0, 0],
            vaf: compact_slice![0.0, 0.0],
            pl: compact_slice![0, 25, 250, 30, 260, 300],
            ps: None,
        });
        s0.variants.push(VariantRecord {
            pos: 300,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 45,
            dp: 25,
            min_dp: None,
            ad: compact_slice![12, 13, 0],
            vaf: compact_slice![0.52, 0.0],
            pl: compact_slice![500, 0, 480, 550, 520, 990],
            ps: None,
        });

        // Sample 1 has a RefBlock only for 1..=250 (missing at pos=300),
        // an uncalled homopolymer candidate at pos=210 (1 called + 1 uncalled -> NOT Homopolymer),
        // and a 2-called homopolymer stutter indel at pos=220 (`1/2` -> Homopolymer when enabled)
        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks.push(RefBlock::new(1, 209, 6, 30, 300, 30, 0));
        s1.variants.push(VariantRecord {
            pos: 210,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"CA"),
            alt_alleles: compact_slice![
                AlleleBytes::from_slice(b"C"),
                AlleleBytes::from_slice(b"CAA")
            ],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 40,
            dp: 22,
            min_dp: None,
            ad: compact_slice![10, 12, 0, 0],
            vaf: compact_slice![0.5455, 0.0, 0.0],
            pl: compact_slice![350, 0, 320, 360, 340, 700, 400, 380, 720, 900],
            ps: None,
        });
        s1.ref_blocks.push(RefBlock::new(212, 219, 6, 30, 300, 30, 0));
        s1.variants.push(VariantRecord {
            pos: 220,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: compact_slice![
                AlleleBytes::from_slice(b"CA"),
                AlleleBytes::from_slice(b"CAA")
            ],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: false,
            gq: 40,
            dp: 22,
            min_dp: None,
            ad: compact_slice![2, 10, 10, 0],
            vaf: compact_slice![0.4545, 0.4545, 0.0],
            pl: compact_slice![380, 350, 360, 370, 0, 340, 420, 400, 410, 990],
            ps: None,
        });
        s1.ref_blocks
            .push(RefBlock::new(221, 250, 6, 30, 300, 30, 0));
        s0.ref_blocks
            .push(RefBlock::new(201, 250, 20, 40, 400, 40, 0));

        let filter_cfg = FilterConfig {
            min_qual: 20.0,
            min_dp: 15,
            min_call_rate: 1.0,
            max_homopolymer_alleles: 2,
            min_aq: 0,
            spanning_deletions: true,
            ..FilterConfig::default()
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
        assert_eq!(merged.len(), 5);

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

        // pos=210: 1 called deletion C + 1 uncalled CAA -> count = 1 < 2 -> PASS
        assert_eq!(merged[2].site.pos, 210);
        assert_eq!(merged[2].filter, SiteFilter::PASS);
        assert_eq!(merged[2].site.alt_alleles.len(), 1);
        assert_eq!(merged[2].site.uncalled_alts.len(), 1);
        assert_eq!(merged[2].site.uncalled_alts[0].as_slice(), b"CAA");

        // pos=220: 2 called homopolymer ALTs (CA, CAA) -> Homopolymer when max_homopolymer_alleles=2
        assert_eq!(merged[3].site.pos, 220);
        assert_eq!(merged[3].filter, SiteFilter::HOMOPOLYMER);
        assert_eq!(merged[3].site.alt_alleles.len(), 2);
        assert_eq!(merged[3].site.alt_alleles[0].as_slice(), b"CA");
        assert_eq!(merged[3].site.alt_alleles[1].as_slice(), b"CAA");
        assert!(merged[3].site.uncalled_alts.is_empty());
        assert_eq!(merged[3].info_aq.as_slice(), &[340, 350]);

        // pos=300: Sample 1 is missing -> NS=1 out of 2 samples (call_rate=0.5 < 1.0) -> LowCallRate
        assert_eq!(merged[4].filter, SiteFilter::LOW_CALL_RATE);
        assert_eq!(merged[4].info_ns, 1);
        assert_eq!(merged[4].info_an, 2);
        assert_eq!(merged[4].info_ac.as_slice(), &[1]);
        assert_eq!(merged[4].info_af.as_slice(), &[0.5]);
        assert_eq!(merged[4].info_aq.as_slice(), &[500]);

        // Verify FilterConfig::default() keeps multi-allelic homopolymers as PASS
        let default_merged = genotype_window_with_config(
            &samples,
            1,
            1000,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(default_merged[2].filter, SiteFilter::PASS);
        assert_eq!(default_merged[3].filter, SiteFilter::PASS);

        // Verify min_aq marks pos=100 (AQ=120) and pos=200 (AQ=0) LowQual when min_aq=200
        let aq_cfg = FilterConfig {
            min_qual: 0.0,
            min_dp: 0,
            min_call_rate: 0.0,
            max_homopolymer_alleles: 0,
            min_aq: 200,
            spanning_deletions: true,
            ..FilterConfig::default()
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
        assert!(!aq_merged[4].filter.contains(SiteFilter::LOW_QUAL));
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
            alt_alleles: compact_slice![
                AlleleBytes::from_slice(b"GCGT"),
                AlleleBytes::from_slice(b"A")
            ],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 48,
            dp: 30,
            min_dp: None,
            ad: compact_slice![14, 15, 1, 0],
            vaf: compact_slice![0.5, 0.0333, 0.0],
            pl: compact_slice![400, 0, 380, 410, 420, 800, 430, 440, 850, 990],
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

        let merged = genotype_window_with_config(
            &[s0, s1],
            1,
            1000,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 48,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![400, 0, 380, 420, 430, 900],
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 45,
            dp: 26,
            min_dp: None,
            ad: compact_slice![13, 13, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![350, 0, 320, 400, 380, 900],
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            gq: 60,
            dp: 28,
            min_dp: None,
            ad: compact_slice![0, 28, 0],
            vaf: compact_slice![1.0, 0.0],
            pl: compact_slice![800, 80, 0, 820, 90, 990],
            ps: None,
        });

        // Sample 3: compound heterozygote (het deletion at 1000 + het SNP at 1002 on the other haplotype)
        let mut s3 = PackedWindowBuffer::new();
        s3.variants.push(VariantRecord {
            pos: 1000,
            qual: 55.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGT"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 42,
            dp: 24,
            min_dp: None,
            ad: compact_slice![12, 12, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![360, 0, 340, 390, 370, 800],
            ps: None,
        });
        s3.variants.push(VariantRecord {
            pos: 1002,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 40,
            dp: 24,
            min_dp: None,
            ad: compact_slice![0, 12, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![300, 0, 280, 330, 310, 750],
            ps: None,
        });

        let merged = genotype_window_with_config(
            &[s0, s1, s2, s3],
            1,
            2000,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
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
        assert_eq!(m1_s3.pl.as_slice(), &[660, 360, 640, 300, 0, 640]);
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 22,
            dp: 497,
            min_dp: None,
            ad: compact_slice![344, 153, 0],
            vaf: compact_slice![0.3078, 0.0],
            pl: compact_slice![24, 0, 25, 990, 990, 990],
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            phased: false,
            gq: 6,
            dp: 259,
            min_dp: None,
            ad: compact_slice![210, 49, 0],
            vaf: compact_slice![0.1892, 0.0],
            pl: compact_slice![0, 4, 33, 990, 990, 990],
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
            alt_alleles: compact_slice![
                AlleleBytes::from_slice(b"C"),
                AlleleBytes::from_slice(b"CGAGA")
            ],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: false,
            gq: 61,
            dp: 28,
            min_dp: None,
            ad: compact_slice![6, 12, 10, 0],
            vaf: compact_slice![0.4286, 0.3571, 0.0],
            pl: compact_slice![99, 62, 71, 74, 0, 76, 990, 990, 990, 990],
            ps: None,
        });

        s1.variants.push(VariantRecord {
            pos: 41128,
            qual: 0.0,
            filter: FilterStatus::RefCall,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"CGA")],
            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
            phased: false,
            gq: 22,
            dp: 25,
            min_dp: None,
            ad: compact_slice![21, 3, 0],
            vaf: compact_slice![0.12, 0.0],
            pl: compact_slice![0, 22, 41, 990, 990, 990],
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"C")],
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            phased: false,
            gq: 9,
            dp: 10,
            min_dp: None,
            ad: compact_slice![8, 2, 0],
            vaf: compact_slice![0.2, 0.0],
            pl: compact_slice![0, 8, 36, 990, 990, 990],
            ps: None,
        });
        s2.ref_blocks
            .push(RefBlock::new(41131, 41160, 9, 27, 269, 27, 0));

        let merged = genotype_window_with_config(
            &[s0, s1, s2],
            1,
            50_000,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::REF],
            phased: true,
            gq: 48,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![400, 0, 380, 420, 430, 900],
            ps: Some(100),
        });
        s0.variants.push(VariantRecord {
            pos: 1002,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 42,
            dp: 28,
            min_dp: None,
            ad: compact_slice![0, 14, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![350, 0, 320, 400, 380, 900],
            ps: Some(100),
        });

        // Sample 1: mismatched PS (1|0 PS=100 at 1000, 0|1 PS=900 at 1002) -> unphased 1/2, ps=None
        let mut s1 = PackedWindowBuffer::new();
        s1.variants.push(VariantRecord {
            pos: 1000,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGT"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::REF],
            phased: true,
            gq: 48,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![400, 0, 380, 420, 430, 900],
            ps: Some(100),
        });
        s1.variants.push(VariantRecord {
            pos: 1002,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 42,
            dp: 28,
            min_dp: None,
            ad: compact_slice![0, 14, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![350, 0, 320, 400, 380, 900],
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
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::REF],
            phased: false,
            gq: 40,
            dp: 25,
            min_dp: None,
            ad: compact_slice![12, 13, 0],
            vaf: compact_slice![0.52, 0.0],
            pl: compact_slice![350, 0, 320, 400, 380, 900],
            ps: Some(500),
        });

        let merged = genotype_window_with_config(
            &[s0.clone(), s1, s2],
            1,
            2000,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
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
        assert_eq!(m1_s0.pl.as_slice(), &[750, 400, 720, 350, 0, 730]);

        // Sample 1: mismatched PS -> unphased canonical 1/2 with PS=None
        let m1_s1 = m1.samples.get(1);
        assert_eq!(
            m1_s1.gt,
            [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]
        );
        assert!(!m1_s1.phased);
        assert_eq!(m1_s1.ps, None);
        assert_eq!(m1_s1.pl.as_slice(), &[750, 400, 720, 350, 0, 730]);
        assert_eq!(m1.info_aq.as_slice(), &[350, 400]);

        // Sample 2: unphased 1/0 -> canonical 0/1 with PS=None
        let m1_s2 = m1.samples.get(2);
        assert_eq!(m1_s2.gt, [GenotypeAllele::REF, GenotypeAllele::allele(1)]);
        assert!(!m1_s2.phased);
        assert_eq!(m1_s2.ps, None);

        // Edge case 1: local 1/2 (two distinct concrete ALTs) overlapped by upstream het deletion
        // must NOT have GT/AD/GQ/PL mutated.
        let mut multi_site = m1.site.clone();
        multi_site.alt_alleles = compact_slice![
            AlleleBytes::from_slice(b"T"),
            AlleleBytes::from_slice(b"C"),
            AlleleBytes::from_slice(b"*"),
        ];
        let mut comp_concrete_call = SampleGenotypeCall {
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: false,
            ft: Some(FilterStatus::Pass),
            gq: Some(60),
            dp: Some(30),
            min_dp: None,
            laa: Vec::new(),
            ad: vec![0, 15, 15, 0],
            vaf: vec![0.5, 0.5, 0.0],
            pl: vec![800, 400, 300, 400, 0, 300, 900, 500, 500, 990],
            ps: None,
            rnc: [NoCallReason::None; 2],
        };
        let comp_before = comp_concrete_call.clone();
        merge_compound_het_spanning_del(
            &mut comp_concrete_call,
            &multi_site,
            &s0.variants[1],
            &s0.variants[0],
            EffectivePloidy::Diploid,
            EffectivePloidy::Diploid,
            false,
        );
        assert_eq!(comp_concrete_call, comp_before);

        // Edge case 2: local hemizygous 1/1 overlapped by upstream 1|0 het deletion converts to 1/*
        // (unphased -> canonical 1/2; phased with matching PS=100 -> 2|1 with PS=100).
        let mut hom_call = SampleGenotypeCall {
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            ft: Some(FilterStatus::Pass),
            gq: Some(60),
            dp: Some(30),
            min_dp: None,
            laa: Vec::new(),
            ad: vec![0, 30, 0],
            vaf: vec![1.0, 0.0],
            pl: vec![800, 90, 0, 900, 100, 990],
            ps: None,
            rnc: [NoCallReason::None; 2],
        };
        let mut hom_phased = hom_call.clone();
        hom_phased.phased = true;
        hom_phased.ps = Some(100);

        merge_compound_het_spanning_del(
            &mut hom_call,
            &m1.site,
            &s0.variants[1],
            &s0.variants[0],
            EffectivePloidy::Diploid,
            EffectivePloidy::Diploid,
            false,
        );
        assert_eq!(hom_call.gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]);
        assert!(!hom_call.phased);
        assert_eq!(hom_call.ps, None);
        assert_eq!(hom_call.gq, Some(48));
        assert_eq!(hom_call.ad.as_slice(), &[0, 30, 15]);
        assert_eq!(hom_call.pl[diploid_pl_index(1, 2)], 0);

        merge_compound_het_spanning_del(
            &mut hom_phased,
            &m1.site,
            &s0.variants[1],
            &s0.variants[0],
            EffectivePloidy::Diploid,
            EffectivePloidy::Diploid,
            false,
        );
        assert_eq!(hom_phased.gt, [GenotypeAllele::allele(2), GenotypeAllele::allele(1)]);
        assert!(hom_phased.phased);
        assert_eq!(hom_phased.ps, Some(100));
        assert_eq!(hom_phased.pl[diploid_pl_index(1, 2)], 0);
    }

    #[test]
    fn test_tiled_direct_soa_and_carrier_index_bit_for_bit_equivalence() {
        use crate::index::TargetRegions;
        use crate::ploidy::SampleSex;
        use crate::schema::{AlleleBytes, REF_FLAG_HAPLOID, REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT, REF_FLAG_PHASED};
        use crate::writer::{format_bcf_site_record, format_site_record};

        // Wrapper forcing `allows_direct_ref_block_soa() == false` so every site goes
        // through the general `SampleGenotypeCall` + `write_ref_at` fallback path.
        struct GeneralOnlyAggregator(DefaultDeepVariantAggregator);
        impl FormatAggregator for GeneralOnlyAggregator {
            fn fill_from_variant_record_with_ploidy(
                &self,
                site: &UnifiedSite,
                var: &VariantRecord,
                ploidy: EffectivePloidy,
                call: &mut SampleGenotypeCall,
            ) {
                self.0
                    .fill_from_variant_record_with_ploidy(site, var, ploidy, call);
            }
            fn fill_from_ref_block_with_ploidy(
                &self,
                site: &UnifiedSite,
                block: &RefBlock,
                ploidy: EffectivePloidy,
                call: &mut SampleGenotypeCall,
            ) {
                self.0
                    .fill_from_ref_block_with_ploidy(site, block, ploidy, call);
            }
            fn fill_from_missing_with_ploidy(
                &self,
                site: &UnifiedSite,
                ploidy: EffectivePloidy,
                call: &mut SampleGenotypeCall,
            ) {
                self.0.fill_from_missing_with_ploidy(site, ploidy, call);
            }
            fn fill_from_spanning_variant_with_ploidy(
                &self,
                site: &UnifiedSite,
                span_var: &VariantRecord,
                ploidy: EffectivePloidy,
                call: &mut SampleGenotypeCall,
            ) {
                self.0
                    .fill_from_spanning_variant_with_ploidy(site, span_var, ploidy, call);
            }
            fn allows_direct_ref_block_soa(&self) -> bool {
                false
            }
        }

        let make_var = |pos: u32,
                        qual: f32,
                        filter: FilterStatus,
                        ref_b: &[u8],
                        alts: &[&[u8]],
                        gt: [GenotypeAllele; 2],
                        phased: bool,
                        ps: Option<u32>| VariantRecord {
            pos,
            qual,
            filter,
            ref_allele: AlleleBytes::from_slice(ref_b),
            alt_alleles: alts.iter().map(|a| AlleleBytes::from_slice(a)).collect(),
            gt,
            phased,
            gq: 42,
            dp: 30,
            min_dp: Some(25),
            ad: if alts.len() == 1 {
                compact_slice![15, 15, 0]
            } else {
                compact_slice![10, 10, 10, 0]
            },
            vaf: if alts.len() == 1 {
                compact_slice![0.5, 0.0]
            } else {
                compact_slice![0.3333, 0.3333, 0.0]
            },
            pl: if alts.len() == 1 {
                compact_slice![300, 0, 280, 350, 340, 900]
            } else {
                compact_slice![400, 100, 200, 50, 0, 180, 410, 390, 420, 950]
            },
            ps,
        };

        // Build a 6-sample, ~140-site cohort spanning >4 tiles of 32 (triggering 2-pass radix sort >= 128).
        let mut s0 = PackedWindowBuffer::new();
        let mut s1 = PackedWindowBuffer::new();
        let mut s2 = PackedWindowBuffer::new();
        let mut s3 = PackedWindowBuffer::new();
        let mut s4 = PackedWindowBuffer::new();
        let mut s5 = PackedWindowBuffer::new();

        // s1: long RefBlock across the whole window (spans multiple tiles cleanly)
        s1.ref_blocks
            .push(RefBlock::new(1, 95_000, 34, 48, 480, 45, 0));
        s1.variants.push(make_var(
            95_100,
            50.0,
            FilterStatus::Pass,
            b"C",
            &[b"A"],
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            false,
            None,
        ));
        // Out-of-order/non-qualifying RefCall at pos without qualifying variant (filtered by bitset)
        s1.variants.push(make_var(
            96_000,
            0.1,
            FilterStatus::RefCall,
            b"G",
            &[b"T"],
            [GenotypeAllele::REF, GenotypeAllele::REF],
            false,
            None,
        ));

        // s2: mix of contiguous blocks, non-zero pl_00, phased ref block, missing GQ, and coverage gap
        s2.ref_blocks.push(RefBlock::new_with_pl00(
            1,
            15_000,
            22,
            18,
            3,
            0,
            400,
            30,
            REF_FLAG_HAS_GQ,
            FilterStatus::LowQual,
            None,
        ));
        s2.ref_blocks.push(RefBlock::new_with_pl00(
            15_001,
            35_000,
            26,
            20,
            0,
            35,
            350,
            35,
            REF_FLAG_HAS_GQ | REF_FLAG_PHASED,
            FilterStatus::Pass,
            Some(15_001),
        ));
        // Gap 35_001..=45_000 (missing `./.`), then unflagged has_gq=false block, then Other filter
        s2.ref_blocks.push(RefBlock::new_with_pl00(
            45_001,
            60_000,
            19,
            12,
            0,
            25,
            250,
            0,
            0,
            FilterStatus::Other,
            None,
        ));
        s2.ref_blocks.push(RefBlock::new_with_pl00(
            60_001,
            99_000,
            10,
            8,
            15,
            0,
            300,
            10,
            REF_FLAG_MISSING_GT | REF_FLAG_HAS_GQ,
            FilterStatus::NoCall,
            None,
        ));

        // Populate 135 qualifying variants across [500..=98_500] step 700 bp across s0/s3/s4/s5
        for i in 0..135u32 {
            let pos = 500 + i * 700;
            match i % 9 {
                0 => {
                    // Multiallelic indel + right-trim case in s0, plus RefCall at qualifying pos in s3
                    s0.variants.push(make_var(
                        pos,
                        60.0,
                        FilterStatus::Pass,
                        b"ACGT",
                        &[b"GCGT", b"A"],
                        [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
                        true,
                        Some(pos),
                    ));
                    s3.variants.push(make_var(
                        pos,
                        1.0,
                        FilterStatus::RefCall,
                        b"A",
                        &[b"T"],
                        [GenotypeAllele::REF, GenotypeAllele::REF],
                        false,
                        None,
                    ));
                    s3.ref_blocks
                        .push(RefBlock::new(pos + 1, pos + 50, 28, 45, 450, 40, 0));
                }
                1 => {
                    // Spanning deletion at pos..=pos+6 in s0 + s4 (two overlapping span dels on s4!)
                    s0.variants.push(make_var(
                        pos,
                        72.0,
                        FilterStatus::Pass,
                        b"ACGTACG",
                        &[b"A"],
                        [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        true,
                        Some(pos),
                    ));
                    s4.variants.push(make_var(
                        pos,
                        55.0,
                        FilterStatus::Pass,
                        b"ACGTACGT",
                        &[b"A"],
                        [GenotypeAllele::allele(1), GenotypeAllele::REF],
                        false,
                        None,
                    ));
                    // Duplicate-pos variant in s4 plus downstream SNP inside deletion span (compound het!)
                    s4.variants.push(make_var(
                        pos,
                        12.0,
                        FilterStatus::LowQual,
                        b"A",
                        &[b"G"],
                        [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        false,
                        None,
                    ));
                    s0.variants.push(make_var(
                        pos + 3,
                        48.0,
                        FilterStatus::Pass,
                        b"T",
                        &[b"C"],
                        [GenotypeAllele::allele(1), GenotypeAllele::REF],
                        true,
                        Some(pos),
                    ));
                    s4.variants.push(make_var(
                        pos + 3,
                        51.0,
                        FilterStatus::Pass,
                        b"T",
                        &[b"G"],
                        [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        false,
                        None,
                    ));
                }
                2 => {
                    // Short uncalled span in s3 reconciled with trailing RefBlock vs multi-base REF in s0
                    s0.variants.push(make_var(
                        pos,
                        65.0,
                        FilterStatus::Pass,
                        b"CGAGAGA",
                        &[b"C"],
                        [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                        false,
                        None,
                    ));
                    s3.variants.push(make_var(
                        pos,
                        2.0,
                        FilterStatus::NoCall,
                        b"C",
                        &[b"T"],
                        [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
                        false,
                        None,
                    ));
                    s3.ref_blocks
                        .push(RefBlock::new(pos + 1, pos + 20, 22, 33, 330, 30, 0));
                }
                3 => {
                    // Standard PASS SNP + LowQual/Other filter mixture
                    s5.variants.push(make_var(
                        pos,
                        41.5,
                        FilterStatus::Pass,
                        b"G",
                        &[b"A"],
                        [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        false,
                        None,
                    ));
                    s0.variants.push(make_var(
                        pos,
                        8.0,
                        FilterStatus::LowQual,
                        b"G",
                        &[b"C"],
                        [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        false,
                        None,
                    ));
                }
                _ => {
                    s0.variants.push(make_var(
                        pos,
                        52.0,
                        FilterStatus::Pass,
                        b"A",
                        &[b"G"],
                        [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        false,
                        None,
                    ));
                }
            }
            if !s0
                .ref_blocks
                .last()
                .is_some_and(|b| b.end >= pos.saturating_sub(1))
            {
                let start = s0.ref_blocks.last().map_or(1, |b| b.end + 1);
                if start < pos {
                    s0.ref_blocks
                        .push(RefBlock::new(start, pos - 1, 30, 50, 500, 45, 0));
                }
            }
        }
        // Also cover pos 95_000..=100_000 in s1 & s5 cleanly
        s1.ref_blocks
            .push(RefBlock::new(95_101, 100_000, 34, 48, 480, 45, 0));
        s5.ref_blocks
            .push(RefBlock::new(1, 90_000, 31, 44, 440, 42, 0));

        // Sort sample variant lists as produced by gVCF parsers
        let cohort = [s0, s1, s2, s3, s4, s5];
        let filter_cfg = FilterConfig {
            min_qual: 10.0,
            min_dp: 5,
            min_call_rate: 0.25,
            max_homopolymer_alleles: 2,
            min_aq: 5,
            spanning_deletions: true,
            ..FilterConfig::default()
        };

        let verify_ploidy = |contig_name: &str, ploidy_ctx: Option<&ContigPloidyContext>, samples: &[PackedWindowBuffer]| {
            for spanning_deletions in [true, false] {
                let mut cfg = filter_cfg;
                cfg.spanning_deletions = spanning_deletions;
                let indexed_window = unify_window_sites_with_carriers(
                    samples,
                    1,
                    100_000,
                    None,
                    ploidy_ctx,
                    cfg.spanning_deletions,
                );
                assert!(indexed_window.sites.len() > 100);

                let mut fast_records = Vec::new();
                let count_fast = for_each_genotyped_site_slice_indexed(
                    samples,
                    &indexed_window,
                    0,
                    indexed_window.sites.len(),
                    100_000,
                    ploidy_ctx,
                    &cfg,
                    &DefaultDeepVariantAggregator,
                    |rec| {
                        fast_records.push(rec.clone());
                        Ok(())
                    },
                )
                .unwrap();

                let mut general_records = Vec::new();
                let count_general = for_each_genotyped_site_with_context(
                    samples,
                    1,
                    100_000,
                    None,
                    ploidy_ctx,
                    &cfg,
                    &GeneralOnlyAggregator(DefaultDeepVariantAggregator),
                    |rec| {
                        general_records.push(rec.clone());
                        Ok(())
                    },
                )
                .unwrap();

                assert_eq!(count_fast, count_general);
                assert_eq!(fast_records.len(), general_records.len());

                let mut fast_bcf = Vec::new();
                let mut gen_bcf = Vec::new();
                let mut fast_vcf = Vec::new();
                let mut gen_vcf = Vec::new();
                for (idx, (f, g)) in fast_records.iter().zip(general_records.iter()).enumerate() {
                    assert_eq!(
                        f, g,
                        "MergedSiteRecord mismatch at site {idx} ({contig_name}, span={spanning_deletions})"
                    );
                    fast_bcf.clear();
                    gen_bcf.clear();
                    format_bcf_site_record(0, f, &mut fast_bcf);
                    format_bcf_site_record(0, g, &mut gen_bcf);
                    assert_eq!(
                        fast_bcf, gen_bcf,
                        "BCF bytes mismatch at site {idx} ({contig_name}, span={spanning_deletions})"
                    );
                    fast_vcf.clear();
                    gen_vcf.clear();
                    format_site_record(contig_name, f, &mut fast_vcf);
                    format_site_record(contig_name, g, &mut gen_vcf);
                    assert_eq!(
                        fast_vcf, gen_vcf,
                        "VCF bytes mismatch at site {idx} ({contig_name}, span={spanning_deletions})"
                    );
                }
            }
        };

        // 1. Autosomal diploid check
        verify_ploidy("chr1", None, &cohort);

        // 2. Sex chromosome (`chrX`) with PAR + male/female sex assignments
        let sample_names: Vec<String> = (0..6).map(|i| format!("S{i}")).collect();
        let mut sex_cfg = PloidyConfig::new();
        let mut par = TargetRegions::new();
        par.add_region_str("chrX:1-20000").unwrap();
        sex_cfg.custom_par_regions = Some(par);
        sex_cfg.set_sample_sex("S0", SampleSex::Female);
        sex_cfg.set_sample_sex("S1", SampleSex::Male);
        sex_cfg.set_sample_sex("S2", SampleSex::Male);
        sex_cfg.set_sample_sex("S3", SampleSex::Female);
        sex_cfg.set_sample_sex("S4", SampleSex::Male);
        sex_cfg.set_sample_sex("S5", SampleSex::Unknown);
        let ctx_x = ContigPloidyContext::new("chrX", &sample_names, &sex_cfg);
        verify_ploidy("chrX", Some(&ctx_x), &cohort);

        // 3. Haploid contig check (`chrM`) with native haploid records
        let mut hap_cohort = cohort.clone();
        for s in &mut hap_cohort {
            for b in &mut s.ref_blocks {
                b.flags |= REF_FLAG_HAPLOID;
            }
            for v in &mut s.variants {
                v.gt[1] = GenotypeAllele::NONE;
                v.phased = false;
                v.ps = None;
            }
        }
        let mut hap_cfg = PloidyConfig::new();
        hap_cfg.add_haploid_contigs_str("chrM");
        let ctx_m = ContigPloidyContext::new("chrM", &sample_names, &hap_cfg);
        verify_ploidy("chrM", Some(&ctx_m), &hap_cohort);
    }

    #[test]
    fn test_sample_columns_prefill_parity_including_widening() {
        use crate::writer::format_bcf_site_record;

        let make_merged = |cols: SampleColumns, num_alts: usize| MergedSiteRecord {
            site: UnifiedSite {
                pos: 1000,
                ref_allele: b"A".as_slice().into(),
                alt_alleles: (0..num_alts)
                    .map(|i| vec![b'C', b'A' + (i as u8)].into())
                    .collect(),
                uncalled_alts: compact_slice![],
                qual: 42.0,
            },
            filter: SiteFilter::PASS,
            info_ns: cols.len() as u32,
            info_an: (cols.len() as u32) * 2,
            info_ac: vec![1; num_alts],
            info_af: vec![0.1; num_alts],
            info_aq: vec![30; num_alts],
            info_dp: 100,
            rich_info: RichInfoFields::default(),
            samples: cols,
        };

        for &(num_alts, trigger_widen) in &[(1usize, false), (3usize, false), (1usize, true)] {
            let num_samples = 6;
            let mut ref_slow = SampleColumns::with_capacity(num_samples, num_alts);
            let mut prefilled = SampleColumns::with_capacity(num_samples, num_alts);
            // Warm `prefilled` with dirty previous-site data first to verify TileSlot reuse clearing
            prefilled.prepare_for_site(num_samples, num_alts, false);
            for s in 0..num_samples {
                prefilled.write_ref_at(
                    s,
                    &SampleGenotypeCall {
                        gt: [GenotypeAllele::MISSING, GenotypeAllele::NONE],
                        phased: true,
                        ft: Some(FilterStatus::RefCall),
                        gq: Some(9),
                        dp: Some(11),
                        min_dp: Some(7),
                        laa: Vec::new(),
                        ad: vec![1; 1 + num_alts],
                        vaf: vec![0.25; num_alts],
                        pl: vec![99; diploid_pl_count(1 + num_alts)],
                        ps: Some(500),
                        rnc: [NoCallReason::MissingData, NoCallReason::None],
                    },
                );
            }
            prefilled.prepare_for_site(num_samples, num_alts, true);

            let rb1 = RefBlock::new_full(
                1000,
                1050,
                28,
                24,
                60,
                600,
                50,
                0,
                FilterStatus::Pass,
                None,
            );
            let rb2 = RefBlock::new_full(
                1000,
                1050,
                12,
                8,
                30,
                300,
                15,
                0,
                FilterStatus::LowQual,
                None,
            );
            let call_var = SampleGenotypeCall {
                gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                phased: true,
                ft: Some(FilterStatus::Pass),
                gq: Some(45),
                dp: Some(32),
                min_dp: None,
                laa: Vec::new(),
                ad: if trigger_widen {
                    vec![10, 11, 2, 1]
                } else {
                    let mut ad = vec![16; 1 + num_alts];
                    ad[1] = 15;
                    ad
                },
                vaf: vec![0.48; num_alts],
                pl: if trigger_widen {
                    vec![200, 0, 150, 990, 990, 990]
                } else {
                    vec![180; diploid_pl_count(1 + num_alts)]
                },
                ps: Some(12345),
                rnc: [NoCallReason::None; 2],
            };
            let call_missing = SampleGenotypeCall::default();

            let mut agg = DefaultDeepVariantAggregator;
            let _ = &mut agg;
            let pl_count = diploid_pl_count(1 + num_alts);

            for s in 0..num_samples {
                let b = if s % 2 == 0 { &rb1 } else { &rb2 };
                match s {
                    0 | 1 | 4 => {
                        prefilled.write_prepared_autosomal_ref_at(
                            s,
                            PreparedAutosomalRef::from_block(b),
                            num_alts,
                        );
                        let mut pl = vec![b.pl_11; pl_count];
                        pl[0] = 0;
                        let mut idx = 1;
                        for k in 1..(1 + num_alts) {
                            pl[idx] = b.pl_01;
                            idx += 1 + k;
                        }
                        ref_slow.push_ref(&SampleGenotypeCall {
                            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                            phased: false,
                            ft: Some(b.filter_status()),
                            gq: Some(b.gq),
                            dp: Some(b.dp),
                            min_dp: Some(b.min_dp),
                            laa: Vec::new(),
                            ad: Vec::new(),
                            vaf: Vec::new(),
                            pl,
                            ps: None,
                            rnc: [NoCallReason::None; 2],
                        });
                    }
                    2 => {
                        prefilled.write_ref_at(s, &call_var);
                        ref_slow.push_ref(&call_var);
                    }
                    3 => {
                        prefilled.write_ref_at(s, &call_missing);
                        ref_slow.push_ref(&call_missing);
                    }
                    _ => {
                        prefilled.write_ref_at(s, &call_missing);
                        ref_slow.push_ref(&call_missing);
                    }
                }
            }

            if trigger_widen {
                assert!(!prefilled.ref_prefilled);
            }
            for s in 0..num_samples {
                assert_eq!(
                    prefilled.get(s),
                    ref_slow.get(s),
                    "sample {s} mismatch (num_alts={num_alts}, widen={trigger_widen})"
                );
            }

            let mut b1 = Vec::new();
            let mut b2 = Vec::new();
            format_bcf_site_record(0, &make_merged(prefilled, num_alts), &mut b1);
            format_bcf_site_record(0, &make_merged(ref_slow, num_alts), &mut b2);
            assert_eq!(
                b1, b2,
                "BCF bytes mismatch (num_alts={num_alts}, widen={trigger_widen})"
            );
        }
    }

    #[test]
    fn test_rnc_codes_all_reasons_and_opt_in_default_off() {
        use crate::ploidy::PloidyConfig;
        use crate::schema::{REF_FLAG_PARTIAL_GAP, VariantRecord};

        let make_variant = |pos: u32,
                            ref_b: &[u8],
                            alt_b: &[u8],
                            gt: [GenotypeAllele; 2],
                            dp: u16,
                            gq: u8,
                            filter: FilterStatus| VariantRecord {
            pos,
            qual: if gt[0].index().unwrap_or(0) > 0 || gt[1].index().unwrap_or(0) > 0 {
                50.0
            } else {
                0.0
            },
            filter,
            ref_allele: AlleleBytes::from_slice(ref_b),
            alt_alleles: compact_slice![AlleleBytes::from_slice(alt_b)],
            gt,
            phased: false,
            gq,
            dp,
            min_dp: None,
            ad: compact_slice![dp / 2, dp - dp / 2],
            vaf: compact_slice![0.5],
            pl: compact_slice![500, 0, 500],
            ps: None,
        };

        // Site at chrY:1000 (1-bp SNP A->G) across samples triggering different no-call reasons:
        // s0: caller PASS 0/1 (None -> "..")
        // s1: input uncalled ./. with DP=12 (InputUncalled -> "II")
        // s2: ref block DP=0 (LowDepth -> "DD")
        // s3: masked by min_sample_gq=30 (LowGq -> "QQ")
        // s4: no covering record (MissingData -> "MM")
        // s5: partial gap ref block (PartialCoverage -> "PP")
        // s6: spanning deletion upstream when spanning_deletions=false (SpanningDeletion -> "--")
        // s7: female (XX) on chrY (ZeroPloidy -> "Z")
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(make_variant(
            1000,
            b"A",
            b"G",
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            30,
            45,
            FilterStatus::Pass,
        ));

        let mut s1 = PackedWindowBuffer::new();
        s1.variants.push(make_variant(
            1000,
            b"A",
            b"G",
            [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            12,
            20,
            FilterStatus::LowQual,
        ));

        let mut s2 = PackedWindowBuffer::new();
        s2.ref_blocks.push(RefBlock::new_full(
            900,
            1100,
            0,
            0,
            10,
            100,
            10,
            crate::schema::REF_FLAG_MISSING_GT,
            FilterStatus::Pass,
            None,
        ));

        let mut s3 = PackedWindowBuffer::new();
        s3.ref_blocks.push(RefBlock::new_full(
            900,
            1100,
            25,
            25,
            15,
            150,
            15,
            0,
            FilterStatus::Pass,
            None,
        ));

        let s4 = PackedWindowBuffer::new();

        let mut s5 = PackedWindowBuffer::new();
        s5.ref_blocks.push(RefBlock::new_full(
            900,
            1100,
            25,
            25,
            40,
            400,
            40,
            crate::schema::REF_FLAG_MISSING_GT | REF_FLAG_PARTIAL_GAP,
            FilterStatus::Pass,
            None,
        ));

        let mut s6 = PackedWindowBuffer::new();
        s6.variants.push(make_variant(
            999,
            b"CA",
            b"C",
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            28,
            45,
            FilterStatus::Pass,
        ));

        let s7 = PackedWindowBuffer::new();

        let mut ploidy = PloidyConfig::new();
        ploidy.set_sample_sex("S7", crate::ploidy::SampleSex::Female);

        let sample_names: Vec<String> = (0..8).map(|i| format!("S{i}")).collect();
        let samples = vec![
            s0.clone(),
            s1.clone(),
            s2.clone(),
            s3.clone(),
            s4.clone(),
            s5.clone(),
            s6.clone(),
            s7.clone(),
        ];

        // 1) Opt-out (default emit_rnc = false): RNC tracking must stay off.
        let recs_off = genotype_window_with_config(
            &samples,
            1,
            2000,
            None,
            Some(("chrY", &sample_names, &ploidy)),
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        let site_1000_off = recs_off.iter().find(|r| r.site.pos == 1000).unwrap();
        assert!(!site_1000_off.samples.has_rnc);

        // 2) Opt-in (emit_rnc = true, min_sample_gq = 30, spanning_deletions = false):
        let cfg_on = FilterConfig {
            min_sample_gq: 30,
            emit_rnc: true,
            spanning_deletions: false,
            ..FilterConfig::default()
        };
        let recs_on = genotype_window_with_config(
            &samples,
            1,
            2000,
            None,
            Some(("chrY", &sample_names, &ploidy)),
            &cfg_on,
            &DefaultDeepVariantAggregator,
        );
        let site_1000 = recs_on.iter().find(|r| r.site.pos == 1000).unwrap();
        assert!(site_1000.samples.has_rnc);
        assert_eq!(
            site_1000.samples.rnc_pair(0),
            [NoCallReason::None, NoCallReason::None]
        );
        assert_eq!(
            site_1000.samples.rnc_pair(1),
            [NoCallReason::InputUncalled, NoCallReason::InputUncalled]
        );
        assert_eq!(
            site_1000.samples.rnc_pair(2),
            [NoCallReason::LowDepth, NoCallReason::LowDepth]
        );
        assert_eq!(
            site_1000.samples.rnc_pair(3),
            [NoCallReason::LowGq, NoCallReason::LowGq]
        );
        assert_eq!(
            site_1000.samples.rnc_pair(4),
            [NoCallReason::MissingData, NoCallReason::MissingData]
        );
        assert_eq!(
            site_1000.samples.rnc_pair(5),
            [NoCallReason::PartialCoverage, NoCallReason::PartialCoverage]
        );
        // With --no-spanning-deletions, s6 is masked to missing with RNC="--" rather than
        // falling back to a false 0/0 reference call over its upstream deletion.
        assert_eq!(
            site_1000.samples.get(6).gt,
            [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
        );
        assert_eq!(
            site_1000.samples.rnc_pair(6),
            [NoCallReason::SpanningDeletion, NoCallReason::SpanningDeletion]
        );
        assert_eq!(
            site_1000.samples.rnc_pair(7),
            [NoCallReason::ZeroPloidy, NoCallReason::None]
        );

        // 2b) Genuine multi-base deletion span (1500..=1502) with partial ref-block gap (1400..=1500 only)
        let mut del_carrier = PackedWindowBuffer::new();
        del_carrier.variants.push(make_variant(
            1500,
            b"ATG",
            b"A",
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            30,
            45,
            FilterStatus::Pass,
        ));
        let mut partial_gap = PackedWindowBuffer::new();
        partial_gap.ref_blocks.push(RefBlock::new_full(
            1400,
            1500,
            25,
            25,
            40,
            400,
            40,
            0,
            FilterStatus::Pass,
            None,
        ));
        let span_recs = genotype_window_with_config(
            &[del_carrier, partial_gap],
            1400,
            1600,
            None,
            None,
            &cfg_on,
            &DefaultDeepVariantAggregator,
        );
        let span_1500 = span_recs.iter().find(|r| r.site.pos == 1500).unwrap();
        assert_eq!(
            span_1500.samples.rnc_pair(1),
            [NoCallReason::PartialCoverage, NoCallReason::PartialCoverage]
        );

        // 3) Direct aggregator check for Conflict (C) and LostAllele (L) codes
        let agg = DefaultDeepVariantAggregator;
        let site = crate::unifier::UnifiedSite {
            pos: 1000,
            ref_allele: compact_slice![b'A'],
            alt_alleles: compact_slice![compact_slice![b'G']],
            uncalled_alts: compact_slice![],
            qual: 50.0,
        };
        // Variant with ALT="T" called as 0/1 -> unrepresented at cohort site A->G => LostAllele ('L')
        let var_lost = make_variant(
            1000,
            b"A",
            b"T",
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            20,
            40,
            FilterStatus::Pass,
        );
        let mut lost_call = SampleGenotypeCall::default();
        agg.fill_from_variant_record_with_ploidy(
            &site,
            &var_lost,
            EffectivePloidy::Diploid,
            &mut lost_call,
        );
        assert_eq!(
            lost_call.rnc,
            [NoCallReason::None, NoCallReason::LostAllele]
        );

        // Diploid variant projected into Haploid locus -> Conflict ('C')
        let var_conflict = make_variant(
            1000,
            b"A",
            b"G",
            [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            20,
            40,
            FilterStatus::Pass,
        );
        let mut conflict_call = SampleGenotypeCall::default();
        agg.fill_from_variant_record_with_ploidy(
            &site,
            &var_conflict,
            EffectivePloidy::Haploid,
            &mut conflict_call,
        );
        assert_eq!(
            conflict_call.rnc,
            [NoCallReason::Conflict, NoCallReason::None]
        );

        // Unrepresentable upstream spanning deletion at site without `*` -> SpanningDeletion ('-')
        let span_del = make_variant(
            999,
            b"CA",
            b"C",
            [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            28,
            45,
            FilterStatus::Pass,
        );
        let mut span_call = SampleGenotypeCall::default();
        agg.fill_from_spanning_variant_with_ploidy(
            &site,
            &span_del,
            EffectivePloidy::Diploid,
            &mut span_call,
        );
        assert_eq!(
            span_call.rnc,
            [
                NoCallReason::SpanningDeletion,
                NoCallReason::SpanningDeletion
            ]
        );
    }

    #[test]
    fn test_per_sample_masking_dp_gq_clears_phasing_and_fast_path() {
        use crate::schema::{REF_FLAG_HAPLOID, VariantRecord};

        // Test 1: Variant call with phasing & PS + 2 fast-path ref-block samples where one fails min_sample_dp
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 1000,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 20, // Fails min_sample_gq = 30 -> 'Q'
            dp: 25, // Passes min_sample_dp = 10
            min_dp: None,
            ad: compact_slice![12, 13],
            vaf: compact_slice![0.52],
            pl: compact_slice![200, 0, 220],
            ps: Some(1000),
        });

        // Fast-path candidate 1: DP=30, GQ=45 (passes both)
        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks.push(RefBlock::new_full(
            900,
            1100,
            30,
            30,
            45,
            450,
            45,
            0,
            FilterStatus::Pass,
            None,
        ));

        // Fast-path candidate 2: DP=8 (fails min_sample_dp = 10 -> must fall back from fast-path & mask to ./.)
        let mut s2 = PackedWindowBuffer::new();
        s2.ref_blocks.push(RefBlock::new_full(
            900,
            1100,
            8,
            8,
            45,
            450,
            45,
            0,
            FilterStatus::Pass,
            None,
        ));

        // Haploid carrier with DP=5 (fails min_sample_dp = 10 -> '.', RNC = "D")
        let mut s3 = PackedWindowBuffer::new();
        s3.ref_blocks.push(RefBlock::new_full(
            900,
            1100,
            5,
            5,
            40,
            0,
            0,
            REF_FLAG_HAPLOID,
            FilterStatus::Pass,
            None,
        ));

        let cfg = FilterConfig {
            min_sample_dp: 10,
            min_sample_gq: 30,
            emit_rnc: true,
            ..FilterConfig::default()
        };
        let recs = genotype_window_with_config(
            &[s0, s1, s2, s3],
            1,
            2000,
            None,
            None,
            &cfg,
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(recs.len(), 1);
        let r = &recs[0];

        // s0 masked by GQ -> ./., phased=false, ps=None, rnc="QQ"
        let c0 = r.samples.get(0);
        assert_eq!(c0.gt, [GenotypeAllele::MISSING, GenotypeAllele::MISSING]);
        assert!(!c0.phased);
        assert_eq!(c0.ps, None);
        assert_eq!(c0.rnc, [NoCallReason::LowGq, NoCallReason::LowGq]);
        assert!(!r.samples.has_ps);

        // s1 kept as 0/0
        let c1 = r.samples.get(1);
        assert_eq!(c1.gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(c1.rnc, [NoCallReason::None, NoCallReason::None]);

        // s2 masked by DP -> ./., rnc="DD"
        let c2 = r.samples.get(2);
        assert_eq!(c2.gt, [GenotypeAllele::MISSING, GenotypeAllele::MISSING]);
        assert_eq!(c2.rnc, [NoCallReason::LowDepth, NoCallReason::LowDepth]);

        // s3 haploid masked by DP -> ., rnc="D"
        let c3 = r.samples.get(3);
        assert_eq!(c3.gt, [GenotypeAllele::MISSING, GenotypeAllele::NONE]);
        assert_eq!(c3.rnc, [NoCallReason::LowDepth, NoCallReason::None]);

        // NS=1 (only s1 called), AN=2, AC=[0]
        assert_eq!(r.info_ns, 1);
        assert_eq!(r.info_an, 2);
        assert_eq!(r.info_ac.as_slice(), &[0]);

        // Sanity: PloidyConfig zero-ploidy sample isn't overwritten by masking
        let mut call_zero = SampleGenotypeCall {
            gt: [GenotypeAllele::MISSING, GenotypeAllele::NONE],
            rnc: [NoCallReason::ZeroPloidy, NoCallReason::None],
            ..SampleGenotypeCall::default()
        };
        apply_sample_masking(&mut call_zero, EffectivePloidy::Zero, &cfg);
        assert_eq!(
            call_zero.rnc,
            [NoCallReason::ZeroPloidy, NoCallReason::None]
        );
    }

    #[test]
    fn test_rich_info_metrics_maf_hwe_exchet_ab_counts_and_hp() {
        // 1) compute_maf unit cases
        assert_eq!(compute_maf(&[0], 0), 0.0);
        assert!((compute_maf(&[8], 10) - 0.2).abs() < 1e-6);
        assert!((compute_maf(&[6, 3], 10) - 0.3).abs() < 1e-6);

        // 2) exact_hwe_and_exchet analytical cases
        assert_eq!(exact_hwe_and_exchet(0, 0, 0), (1.0, 1.0));
        let (hwe_eq, _exc_eq) = exact_hwe_and_exchet(25, 50, 25);
        assert!(hwe_eq > 0.9, "expected HWE near 1.0, got {hwe_eq}");
        let (hwe_hom, exc_hom) = exact_hwe_and_exchet(50, 0, 50);
        assert!(hwe_hom < 1e-10);
        assert!((exc_hom - 1.0).abs() < 1e-6);
        let (hwe_het, exc_het) = exact_hwe_and_exchet(0, 100, 0);
        assert!(hwe_het < 1e-10);
        assert!(exc_het < 1e-10);

        // 3) Full site RichInfoAccum through genotype_window_with_config
        use crate::schema::VariantRecord;
        // 4 samples at chr1:1000 (1-bp homopolymer insertion AA vs A or AT -> let's test A -> AA homopolymer)
        // s0: diploid 0/1 PASS, AD=[10, 30] -> het AB = 0.75, pass_ac += 1
        // s1: diploid 1/1 RefCall (non-PASS), AD=[0, 20] -> ac_hom += 2, pass_ac unchanged
        // s2: haploid 1 PASS -> ac_hemi += 1, pass_ac += 1
        // s3: diploid ./. (missing) -> contributes to f_missing = 1/4 = 0.25
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 1000,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"AA")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 50,
            dp: 40,
            min_dp: None,
            ad: compact_slice![10, 30],
            vaf: compact_slice![0.75],
            pl: compact_slice![500, 0, 400],
            ps: None,
        });
        let mut s1 = PackedWindowBuffer::new();
        s1.variants.push(VariantRecord {
            pos: 1000,
            qual: 10.0,
            filter: FilterStatus::RefCall,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"AA")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            gq: 15,
            dp: 20,
            min_dp: None,
            ad: compact_slice![0, 20],
            vaf: compact_slice![1.0],
            pl: compact_slice![400, 50, 0],
            ps: None,
        });
        let mut s2 = PackedWindowBuffer::new();
        s2.variants.push(VariantRecord {
            pos: 1000,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"AA")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            phased: false,
            gq: 40,
            dp: 20,
            min_dp: None,
            ad: compact_slice![0, 20],
            vaf: compact_slice![1.0],
            pl: compact_slice![400, 0],
            ps: None,
        });
        let s3 = PackedWindowBuffer::new();

        let cfg = FilterConfig {
            extra_info: ExtraInfoFlags::ALL,
            ..FilterConfig::default()
        };
        let recs = genotype_window_with_config(
            &[s0, s1, s2, s3],
            1,
            2000,
            None,
            None,
            &cfg,
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(recs.len(), 1);
        let ri = &recs[0].rich_info;
        assert_eq!(ri.flags, ExtraInfoFlags::ALL);
        // AN = 2 + 2 + 1 = 5, AC = 1 + 2 + 1 = 4 -> AF = 0.8 -> MAF = 0.2
        assert!((ri.maf.unwrap() - 0.2).abs() < 1e-6);
        assert!((ri.f_missing.unwrap() - 0.25).abs() < 1e-6);
        assert_eq!(ri.ac_hom.as_slice(), &[2]);
        assert_eq!(ri.ac_het.as_slice(), &[1]);
        assert_eq!(ri.ac_hemi.as_slice(), &[1]);
        assert_eq!(ri.pass_ac.as_slice(), &[2]);
        assert!((ri.ab[0].unwrap() - 0.75).abs() < 1e-6);
        assert_eq!(ri.hwe.len(), 1);
        assert_eq!(ri.exc_het.len(), 1);
        assert_eq!(ri.hp, Some(1));

        // 4) Multiallelic per-ALT HWE / ExcHet: compound het 1/2 counts as het for both ALTs
        //    rather than hom_alt, and each ALT allele gets its own exact p-value (Number=A).
        //    9 diploid samples: 3x 0/0, 2x 0/1, 1x 1/1, 1x 0/2, 1x 1/2, 1x 2/2, plus 1 haploid 1.
        let make_gt_var = |gt: [GenotypeAllele; 2]| {
            let mut b = PackedWindowBuffer::new();
            b.variants.push(VariantRecord {
                pos: 1000,
                qual: 50.0,
                filter: FilterStatus::Pass,
                ref_allele: AlleleBytes::from_slice(b"A"),
                alt_alleles: compact_slice![
                    AlleleBytes::from_slice(b"G"),
                    AlleleBytes::from_slice(b"T")
                ],
                gt,
                phased: false,
                gq: 40,
                dp: 20,
                min_dp: None,
                ad: compact_slice![],
                vaf: compact_slice![],
                pl: compact_slice![],
                ps: None,
            });
            b
        };
        let multi_samples = vec![
            make_gt_var([GenotypeAllele::REF, GenotypeAllele::REF]),
            make_gt_var([GenotypeAllele::REF, GenotypeAllele::REF]),
            make_gt_var([GenotypeAllele::REF, GenotypeAllele::REF]),
            make_gt_var([GenotypeAllele::REF, GenotypeAllele::allele(1)]),
            make_gt_var([GenotypeAllele::REF, GenotypeAllele::allele(1)]),
            make_gt_var([GenotypeAllele::allele(1), GenotypeAllele::allele(1)]),
            make_gt_var([GenotypeAllele::REF, GenotypeAllele::allele(2)]),
            make_gt_var([GenotypeAllele::allele(1), GenotypeAllele::allele(2)]),
            make_gt_var([GenotypeAllele::allele(2), GenotypeAllele::allele(2)]),
            make_gt_var([GenotypeAllele::allele(1), GenotypeAllele::NONE]),
        ];
        let multi_recs = genotype_window_with_config(
            &multi_samples,
            1,
            2000,
            None,
            None,
            &cfg,
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(multi_recs.len(), 1);
        let mri = &multi_recs[0].rich_info;
        // ALT1 (G): 9 diploid samples -> n_hom_other=5 (3x 0/0 + 1x 0/2 + 1x 2/2), n_het=3 (2x 0/1 + 1x 1/2), n_hom=1 (1/1)
        // ALT2 (T): 9 diploid samples -> n_hom_other=6 (3x 0/0 + 2x 0/1 + 1x 1/1), n_het=2 (1x 0/2 + 1x 1/2), n_hom=1 (2/2)
        let (exp_hwe1, exp_exc1) = exact_hwe_and_exchet(5, 3, 1);
        let (exp_hwe2, exp_exc2) = exact_hwe_and_exchet(6, 2, 1);
        assert_eq!(mri.hwe.len(), 2);
        assert_eq!(mri.exc_het.len(), 2);
        assert!((mri.hwe[0] - exp_hwe1).abs() < 1e-6);
        assert!((mri.hwe[1] - exp_hwe2).abs() < 1e-6);
        assert!((mri.exc_het[0] - exp_exc1).abs() < 1e-6);
        assert!((mri.exc_het[1] - exp_exc2).abs() < 1e-6);
        assert_eq!(mri.ac_hom.as_slice(), &[2, 2]);
        assert_eq!(mri.ac_het.as_slice(), &[3, 2]);
        assert_eq!(mri.ac_hemi.as_slice(), &[1, 0]);
    }

    #[test]
    fn test_multiallelic_spanning_deletion_ad_vaf_and_pl() {
        // S0 has upstream multiallelic 1|2 at 34856194 (allele 1 deletes 34856201, allele 2 is non-deleting)
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 34_856_194,
            qual: 91.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"AAAAAAAAC"),
            alt_alleles: compact_slice![
                AlleleBytes::from_slice(b"A"),
                AlleleBytes::from_slice(b"AAACAAAAAAAC"),
            ],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: true,
            gq: 48,
            dp: 33,
            min_dp: None,
            ad: compact_slice![6, 11, 15, 0],
            vaf: compact_slice![0.333333, 0.454545, 0.0],
            pl: compact_slice![72, 36, 66, 30, 0, 58, 990, 990, 990, 990],
            ps: Some(34_825_202),
        });
        s0.ref_blocks
            .push(RefBlock::new(34_856_203, 34_856_250, 30, 50, 500, 50, 0));

        // S1 has upstream 1/2 where BOTH alleles delete 34856201, plus SNP at 34856201 in S2
        let mut s1 = PackedWindowBuffer::new();
        s1.variants.push(VariantRecord {
            pos: 34_856_194,
            qual: 80.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"AAAAAAAAC"),
            alt_alleles: compact_slice![
                AlleleBytes::from_slice(b"A"),
                AlleleBytes::from_slice(b"AA"),
            ],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: false,
            gq: 40,
            dp: 30,
            min_dp: None,
            ad: compact_slice![2, 14, 14, 0],
            vaf: compact_slice![0.4667, 0.4667, 0.0],
            pl: compact_slice![80, 45, 50, 40, 0, 48, 990, 990, 990, 990],
            ps: None,
        });
        s1.ref_blocks
            .push(RefBlock::new(34_856_203, 34_856_250, 30, 50, 500, 50, 0));

        let mut s2 = PackedWindowBuffer::new();
        s2.ref_blocks
            .push(RefBlock::new(34_856_190, 34_856_200, 30, 50, 500, 50, 0));
        s2.variants.push(VariantRecord {
            pos: 34_856_201,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"AAAAC")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 36,
            dp: 29,
            min_dp: None,
            ad: compact_slice![23, 5, 0],
            vaf: compact_slice![0.1724, 0.0],
            pl: compact_slice![15, 0, 23, 990, 990, 990],
            ps: None,
        });
        s2.ref_blocks
            .push(RefBlock::new(34_856_202, 34_856_250, 30, 50, 500, 50, 0));

        let merged = genotype_window_with_config(
            &[s0, s1, s2],
            34_856_000,
            34_856_300,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        let site_201 = merged.iter().find(|r| r.site.pos == 34_856_201).unwrap();
        assert_eq!(site_201.site.alt_alleles.len(), 2);
        assert_eq!(site_201.site.alt_alleles[1].as_slice(), b"*");

        // S0: GT=2|0, AD=[6+15=21, 0, 11], PL=[30, 990, 990, 0, 990, 66]
        let c0 = site_201.samples.get(0);
        assert_eq!(c0.gt, [GenotypeAllele::allele(2), GenotypeAllele::REF]);
        assert_eq!(c0.ad.as_slice(), &[21, 0, 11]);
        assert_eq!(c0.pl.as_slice(), &[30, 990, 990, 0, 990, 66]);

        // S1: GT=2/2, AD=[2, 0, 14+14=28], VAF[1]=0.9334, PL(2/2)=0
        let c1 = site_201.samples.get(1);
        assert_eq!(c1.gt, [GenotypeAllele::allele(2), GenotypeAllele::allele(2)]);
        assert_eq!(c1.ad.as_slice(), &[2, 0, 28]);
        assert!((c1.vaf[1] - 0.9334).abs() < 1e-4);
        assert_eq!(c1.pl[diploid_pl_index(2, 2)], 0);
        assert_eq!(c1.pl.iter().copied().min(), Some(0));
    }

    #[test]
    fn test_dv_sex_aware_non_par_chrx_and_par_straddle_genotyping() {
        use crate::ploidy::SampleSex;
        let mut ploidy_cfg = PloidyConfig::new();
        let mut par = crate::index::TargetRegions::new();
        par.add_region_str("chrX:10001-2781479").unwrap();
        ploidy_cfg.custom_par_regions = Some(par);
        ploidy_cfg.set_sample_sex("MALE_1", SampleSex::Male);
        ploidy_cfg.set_sample_sex("FEMALE_1", SampleSex::Female);

        // Male has:
        // - PAR-boundary-straddling diploid RefBlock 2781470..=2781500 (PL=0,42,659)
        // - Ambiguous non-PAR RefBlock 2781501..=2781926 (PL=0,990,0)
        // - Non-PAR homozygous diploid variant at 2781927 (1/1, PL=52,99,0,990,990,990)
        // - Non-PAR DeepVariant RefBlock 2781928..=2782000 (PL=0,9959,539)
        let mut male = PackedWindowBuffer::new();
        male.ref_blocks
            .push(RefBlock::new(2_781_470, 2_781_500, 25, 42, 659, 42, 0));
        male.ref_blocks
            .push(RefBlock::new(2_781_501, 2_781_926, 3, 990, 0, 0, 0));
        male.variants.push(VariantRecord {
            pos: 2_781_927,
            qual: 52.5,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            gq: 52,
            dp: 28,
            min_dp: None,
            ad: compact_slice![0, 28, 0],
            vaf: compact_slice![1.0, 0.0],
            pl: compact_slice![52, 99, 0, 990, 990, 990],
            ps: None,
        });
        male.ref_blocks
            .push(RefBlock::new(2_781_928, 2_782_000, 17, 9959, 539, 50, 0));

        // Female has:
        // - het variant at 2781479 (PAR1 end)
        // - het variant at 2781480 (non-PAR start, overlapped by male's PAR-straddling RefBlock)
        // - RefBlock across 2781481..=2781926
        // - het variant at 2781927
        // - het variant at 2781930 (overlapped by male's 2781928..=2782000 RefBlock)
        let mut female = PackedWindowBuffer::new();
        female.variants.push(VariantRecord {
            pos: 2_781_479,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 40,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![400, 0, 420, 450, 450, 900],
            ps: None,
        });
        female.variants.push(VariantRecord {
            pos: 2_781_480,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 40,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![400, 0, 420, 450, 450, 900],
            ps: None,
        });
        female
            .ref_blocks
            .push(RefBlock::new(2_781_481, 2_781_926, 30, 50, 500, 50, 0));
        female.variants.push(VariantRecord {
            pos: 2_781_927,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 42,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![420, 0, 440, 460, 460, 900],
            ps: None,
        });
        female
            .ref_blocks
            .push(RefBlock::new(2_781_928, 2_781_929, 30, 50, 500, 50, 0));
        female.variants.push(VariantRecord {
            pos: 2_781_930,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"T"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"C")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 40,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![400, 0, 420, 450, 450, 900],
            ps: None,
        });
        // Also place a female variant at 2781600 to probe male's ambiguous PL=0,990,0 RefBlock
        female.variants.insert(
            2,
            VariantRecord {
                pos: 2_781_600,
                qual: 45.0,
                filter: FilterStatus::Pass,
                ref_allele: AlleleBytes::from_slice(b"A"),
                alt_alleles: compact_slice![AlleleBytes::from_slice(b"C")],
                gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                phased: false,
                gq: 40,
                dp: 30,
                min_dp: None,
                ad: compact_slice![15, 15, 0],
                vaf: compact_slice![0.5, 0.0],
                pl: compact_slice![400, 0, 420, 450, 450, 900],
                ps: None,
            },
        );

        let sample_names = vec!["MALE_1".to_string(), "FEMALE_1".to_string()];
        let recs = genotype_window_with_config(
            &[male, female],
            2_781_000,
            2_782_100,
            None,
            Some(("chrX", &sample_names, &ploidy_cfg)),
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(recs.len(), 5);

        // 2781479 (PAR1 end): male is diploid 0/0, PL=[0,42,659]
        let m_par = recs[0].samples.get(0);
        assert_eq!(m_par.gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(m_par.pl.as_slice(), &[0, 42, 659]);

        // 2781480 (outside PAR1, covered by same male RefBlock): male must be HAPLOID 0, PL=[0,659]
        let m_nonpar = recs[1].samples.get(0);
        assert_eq!(m_nonpar.gt, [GenotypeAllele::REF, GenotypeAllele::NONE]);
        assert_eq!(m_nonpar.pl.as_slice(), &[0, 659]);

        // 2781600 (male ambiguous RefBlock PL=0,990,0): haploid 0, PL=[0,0] (not [0,990])
        let m_ambig = recs[2].samples.get(0);
        assert_eq!(m_ambig.gt, [GenotypeAllele::REF, GenotypeAllele::NONE]);
        assert_eq!(m_ambig.pl.as_slice(), &[0, 0]);

        // 2781927 (male 1/1 variant): haploid 1, PL=[52,0]
        let m_var = recs[3].samples.get(0);
        assert_eq!(m_var.gt, [GenotypeAllele::allele(1), GenotypeAllele::NONE]);
        assert_eq!(m_var.pl.as_slice(), &[52, 0]);

        // 2781930 (male RefBlock PL=0,9959,539): haploid 0, PL=[0,539]
        let m_rb = recs[4].samples.get(0);
        assert_eq!(m_rb.gt, [GenotypeAllele::REF, GenotypeAllele::NONE]);
        assert_eq!(m_rb.pl.as_slice(), &[0, 539]);
    }

    #[test]
    fn test_merge_compound_het_spanning_del_idempotent_and_multiallelic_phasing() {
        let site = UnifiedSite {
            pos: 34_856_201,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![
                AlleleBytes::from_slice(b"G"),
                AlleleBytes::from_slice(b"*"),
            ],
            uncalled_alts: compact_slice![],
            qual: 60.0,
        };
        let local_var = VariantRecord {
            pos: 34_856_201,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 40,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![400, 0, 420, 450, 450, 900],
            ps: Some(500),
        };

        // (a) Idempotency: existing `0/*` call must NOT become `*/*`
        let het_del_span = VariantRecord {
            pos: 34_856_194,
            qual: 80.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"AAAAAAAAC"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::REF],
            phased: true,
            gq: 45,
            dp: 32,
            min_dp: None,
            ad: compact_slice![16, 16, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![360, 0, 340, 390, 370, 800],
            ps: Some(500),
        };
        let mut already_star_call = SampleGenotypeCall {
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(2)],
            phased: false,
            ft: Some(FilterStatus::Pass),
            gq: Some(45),
            dp: Some(32),
            min_dp: None,
            laa: Vec::new(),
            ad: vec![16, 0, 16],
            vaf: vec![0.0, 0.5],
            pl: vec![360, 990, 990, 0, 990, 340],
            ps: None,
            rnc: [NoCallReason::None; 2],
        };
        let pl_before = already_star_call.pl.clone();
        merge_compound_het_spanning_del(
            &mut already_star_call,
            &site,
            &local_var,
            &het_del_span,
            EffectivePloidy::Diploid,
            EffectivePloidy::Diploid,
            false,
        );
        assert_eq!(
            already_star_call.gt,
            [GenotypeAllele::REF, GenotypeAllele::allele(2)]
        );
        assert_eq!(already_star_call.pl, pl_before);

        // (b) Multiallelic phased `1|2` upstream (allele 1 deletes 34856201, allele 2 is non-deleting)
        //     + local phased `0|1` on opposite hap -> preserves `*|1` (`2|1`) and `PS=500`
        let multiallelic_phased_span = VariantRecord {
            pos: 34_856_194,
            qual: 91.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"AAAAAAAAC"),
            alt_alleles: compact_slice![
                AlleleBytes::from_slice(b"A"),
                AlleleBytes::from_slice(b"AAACAAAAAAAC"),
            ],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: true,
            gq: 48,
            dp: 33,
            min_dp: None,
            ad: compact_slice![6, 11, 15, 0],
            vaf: compact_slice![0.3333, 0.4545, 0.0],
            pl: compact_slice![72, 36, 66, 30, 0, 58, 990, 990, 990, 990],
            ps: Some(500),
        };
        let mut trans_call = SampleGenotypeCall {
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            ft: Some(FilterStatus::Pass),
            gq: Some(40),
            dp: Some(30),
            min_dp: None,
            laa: Vec::new(),
            ad: vec![15, 15, 0],
            vaf: vec![0.5, 0.0],
            pl: vec![400, 0, 420, 450, 450, 900],
            ps: Some(500),
            rnc: [NoCallReason::None; 2],
        };
        merge_compound_het_spanning_del(
            &mut trans_call,
            &site,
            &local_var,
            &multiallelic_phased_span,
            EffectivePloidy::Diploid,
            EffectivePloidy::Diploid,
            false,
        );
        assert_eq!(trans_call.gt, [GenotypeAllele::allele(2), GenotypeAllele::allele(1)]);
        assert!(trans_call.phased);
        assert_eq!(trans_call.ps, Some(500));

        // (c) Cis conflict: `0|1` del on hap 1 + local `0|1` on hap 1 -> drops phase to `/` and clears PS
        let cis_span = VariantRecord {
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            ..het_del_span
        };
        let mut cis_call = SampleGenotypeCall {
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            ft: Some(FilterStatus::Pass),
            gq: Some(40),
            dp: Some(30),
            min_dp: None,
            laa: Vec::new(),
            ad: vec![15, 15, 0],
            vaf: vec![0.5, 0.0],
            pl: vec![400, 0, 420, 450, 450, 900],
            ps: Some(500),
            rnc: [NoCallReason::None; 2],
        };
        merge_compound_het_spanning_del(
            &mut cis_call,
            &site,
            &local_var,
            &cis_span,
            EffectivePloidy::Diploid,
            EffectivePloidy::Diploid,
            false,
        );
        assert_eq!(cis_call.gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]);
        assert!(!cis_call.phased);
        assert_eq!(cis_call.ps, None);
    }

    #[test]
    fn test_no_spanning_deletions_masks_carriers() {
        use crate::schema::AlleleBytes;
        // `--no-spanning-deletions` masks diploid (`0/1`, `1/1`) and haploid (`1`) deletion
        // carriers without a local called variant to `./.` / `.` with `RNC` `--` / `-`
        // across both dense and `--local-alleles` modes, while preserving local called variants.
        let mut dad_het = PackedWindowBuffer::new();
        dad_het.variants.push(VariantRecord {
            pos: 1000,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGTA"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 40,
            dp: 30,
            min_dp: Some(24),
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![450, 0, 450, 500, 500, 990],
            ps: None,
        });
        let mut dad_hom = PackedWindowBuffer::new();
        dad_hom.variants.push(VariantRecord {
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            gq: 50,
            pl: compact_slice![600, 60, 0, 600, 60, 990],
            ..dad_het.variants[0].clone()
        });
        let mut mom_snv = PackedWindowBuffer::new();
        mom_snv.variants.push(VariantRecord {
            pos: 1002,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            gq: 50,
            dp: 30,
            min_dp: None,
            ad: compact_slice![0, 30, 0],
            vaf: compact_slice![1.0, 0.0],
            pl: compact_slice![600, 60, 0, 600, 60, 990],
            ps: None,
        });
        let mut kid_comp = dad_het.clone();
        kid_comp.variants.push(mom_snv.variants[0].clone());
        let mut del_plus_het = dad_het.clone();
        del_plus_het.variants.push(VariantRecord {
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![450, 0, 450, 500, 500, 990],
            ..mom_snv.variants[0].clone()
        });
        let mut del_plus_refcall = dad_het.clone();
        del_plus_refcall.variants.push(VariantRecord {
            qual: 0.0,
            filter: FilterStatus::RefCall,
            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
            gq: 30,
            ad: compact_slice![28, 2, 0],
            vaf: compact_slice![0.07, 0.0],
            pl: compact_slice![0, 30, 300, 40, 310, 990],
            ..mom_snv.variants[0].clone()
        });
        let mut hap_del = PackedWindowBuffer::new();
        hap_del.variants.push(VariantRecord {
            gt: [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            pl: compact_slice![400, 0, 900],
            ..dad_het.variants[0].clone()
        });
        let trio = vec![
            dad_het,
            dad_hom,
            mom_snv,
            kid_comp,
            del_plus_het,
            del_plus_refcall,
            hap_del,
        ];

        for local_alleles in [false, true] {
            let masked_recs = genotype_window_with_config(
                &trio,
                1,
                2000,
                None,
                None,
                &FilterConfig {
                    spanning_deletions: false,
                    emit_rnc: true,
                    local_alleles,
                    ..FilterConfig::default()
                },
                &DefaultDeepVariantAggregator,
            );
            let m1002 = masked_recs.iter().find(|r| r.site.pos == 1002).unwrap();
            assert_eq!(m1002.site.alt_alleles.len(), 1);
            for idx in [0, 1, 5] {
                let s = m1002.samples.get(idx);
                assert_eq!(s.gt, [GenotypeAllele::MISSING, GenotypeAllele::MISSING]);
                assert_eq!(m1002.samples.rnc_pair(idx), [NoCallReason::SpanningDeletion, NoCallReason::SpanningDeletion]);
                assert_eq!(s.dp, Some(30));
                assert_eq!(s.min_dp, Some(24));
                assert_eq!(s.gq, None);
                assert_eq!(s.pl.as_slice(), if local_alleles { &[][..] } else { &[0, 0, 0][..] });
            }
            assert_eq!(m1002.samples.get(2).gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(1)]);
            assert_eq!(m1002.samples.get(3).gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(1)]);
            // Local 0/1 het SNV in a deletion carrier is retained without `*` merging.
            assert_eq!(m1002.samples.get(4).gt, [GenotypeAllele::REF, GenotypeAllele::allele(1)]);
            assert_eq!(m1002.samples.rnc_pair(4), [NoCallReason::None, NoCallReason::None]);
            // Haploid carrier is masked to `.` with `RNC=-`.
            let hap = m1002.samples.get(6);
            assert_eq!(hap.gt, [GenotypeAllele::MISSING, GenotypeAllele::NONE]);
            assert_eq!(m1002.samples.rnc_pair(6), [NoCallReason::SpanningDeletion, NoCallReason::None]);
            assert_eq!(hap.dp, Some(30));
            assert_eq!(hap.gq, None);
            assert_eq!(hap.pl.as_slice(), if local_alleles { &[][..] } else { &[0, 0][..] });
        }
    }

    #[test]
    fn test_hemizygous_hom_alt_spanning_del() {
        use crate::schema::AlleleBytes;

        let span_del = VariantRecord {
            pos: 1000,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGTA"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 40,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![450, 0, 450, 500, 500, 990],
            ps: Some(1000),
        };
        let local_snv = VariantRecord {
            pos: 1002,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: true,
            gq: 50,
            dp: 30,
            min_dp: None,
            ad: compact_slice![0, 30, 0],
            vaf: compact_slice![1.0, 0.0],
            pl: compact_slice![600, 60, 0, 600, 60, 990],
            ps: Some(1000),
        };
        let site = UnifiedSite {
            pos: 1002,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T"), AlleleBytes::from_slice(b"*")],
            uncalled_alts: compact_slice![],
            qual: 60.0,
        };

        // 1) Dense vs local_alleles parity for phased 1|1 under 0|1 upstream deletion (PS=1000 -> 1|2).
        let mut dense = SampleGenotypeCall {
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: true,
            ft: Some(FilterStatus::Pass),
            gq: Some(50),
            dp: Some(30),
            min_dp: None,
            laa: Vec::new(),
            ad: vec![0, 30, 0],
            vaf: vec![1.0, 0.0],
            pl: vec![600, 60, 0, 990, 990, 990],
            ps: Some(1000),
            rnc: [NoCallReason::None; 2],
        };
        let mut local = SampleGenotypeCall {
            laa: vec![1],
            ad: vec![0, 30],
            vaf: vec![1.0],
            pl: vec![600, 60, 0],
            ..dense.clone()
        };
        merge_compound_het_spanning_del(
            &mut dense, &site, &local_snv, &span_del, EffectivePloidy::Diploid, EffectivePloidy::Diploid, false,
        );
        merge_compound_het_spanning_del(
            &mut local, &site, &local_snv, &span_del, EffectivePloidy::Diploid, EffectivePloidy::Diploid, true,
        );
        assert_eq!(dense.gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]);
        assert!(dense.phased);
        assert_eq!(dense.ps, Some(1000));
        assert_eq!(dense.pl[diploid_pl_index(1, 2)], 0);
        assert!(dense.pl[diploid_pl_index(1, 1)] > 0);
        assert_eq!(local.gt, dense.gt);
        assert_eq!(local.phased, dense.phased);
        assert_eq!(local.ps, dense.ps);
        assert_eq!(local.laa.as_slice(), &[1, 2]);
        assert_eq!(local.ad, dense.ad);
        assert_eq!(local.vaf, dense.vaf);
        assert_eq!(local.pl, dense.pl);

        // 2) `local_alleles` with `*` before concrete ALT (`alt_alleles = ["*", "T"]`, 2/2 -> 1/2):
        //    exercises non-tail PL insertion and unphased canonicalization.
        let star_first_site = UnifiedSite {
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"*"), AlleleBytes::from_slice(b"T")],
            ..site.clone()
        };
        let mut star_first_local = SampleGenotypeCall {
            gt: [GenotypeAllele::allele(2), GenotypeAllele::allele(2)],
            phased: false,
            laa: vec![2],
            ad: vec![0, 30],
            vaf: vec![1.0],
            pl: vec![600, 60, 0],
            ps: None,
            ..dense.clone()
        };
        merge_compound_het_spanning_del(
            &mut star_first_local, &star_first_site, &local_snv, &span_del, EffectivePloidy::Diploid, EffectivePloidy::Diploid, true,
        );
        assert_eq!(star_first_local.gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]);
        assert_eq!(star_first_local.laa.as_slice(), &[1, 2]);
        assert_eq!(star_first_local.pl[diploid_pl_index(1, 2)], 0);

        // 3) Guard cases: homozygous 1/1 upstream deletion and haploid upstream deletion leave 1/1 untouched.
        for bad_span in [
            VariantRecord { gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)], ..span_del.clone() },
            VariantRecord { gt: [GenotypeAllele::allele(1), GenotypeAllele::NONE], ..span_del.clone() },
        ] {
            let mut unchanged = SampleGenotypeCall {
                gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                pl: vec![400, 40, 0, 990, 990, 990],
                ..SampleGenotypeCall::default()
            };
            merge_compound_het_spanning_del(
                &mut unchanged, &site, &local_snv, &bad_span, EffectivePloidy::Diploid, EffectivePloidy::Diploid, false,
            );
            assert_eq!(unchanged.gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(1)]);
        }

        // 4) End-to-end trio check: DAD_HET (0/1 del), MOM_SNV (1/1), KID_COMP (0/1 del + 1/1 SNV) -> 1/*.
        let mut dad_het = PackedWindowBuffer::new();
        dad_het.variants.push(VariantRecord { phased: false, ps: None, ..span_del });
        let mut mom_snv = PackedWindowBuffer::new();
        mom_snv.variants.push(VariantRecord { phased: false, ps: None, ..local_snv });
        let mut kid_comp = dad_het.clone();
        kid_comp.variants.push(mom_snv.variants[0].clone());
        let trio = vec![dad_het, mom_snv, kid_comp];
        for local_alleles in [false, true] {
            let recs = genotype_window_with_config(
                &trio,
                1,
                2000,
                None,
                None,
                &FilterConfig { local_alleles, ..FilterConfig::default() },
                &DefaultDeepVariantAggregator,
            );
            let s1002 = recs.iter().find(|r| r.site.pos == 1002).unwrap();
            assert_eq!(s1002.site.alt_alleles.len(), 2);
            assert_eq!(s1002.samples.get(0).gt, [GenotypeAllele::REF, GenotypeAllele::allele(2)]);
            assert_eq!(s1002.samples.get(1).gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(1)]);
            assert_eq!(s1002.samples.get(2).gt, [GenotypeAllele::allele(1), GenotypeAllele::allele(2)]);
        }
    }

    #[test]
    fn test_local_alleles_dense_parity_and_general_aggregator_equivalence() {
        use crate::schema::{AlleleBytes, REF_FLAG_HAPLOID, REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT};
        use crate::unifier::unify_window_sites_with_carriers;
        use crate::writer::{
            BcfStringMap, format_bcf_site_record_with_dict, format_site_record,
        };

        struct GeneralLocalAggregator(DefaultDeepVariantAggregator);
        impl FormatAggregator for GeneralLocalAggregator {
            fn fill_from_variant_record_with_ploidy(
                &self,
                site: &UnifiedSite,
                var: &VariantRecord,
                ploidy: EffectivePloidy,
                call: &mut SampleGenotypeCall,
            ) {
                self.0
                    .fill_from_variant_record_with_ploidy(site, var, ploidy, call);
            }
            fn fill_from_ref_block_with_ploidy(
                &self,
                site: &UnifiedSite,
                block: &RefBlock,
                ploidy: EffectivePloidy,
                call: &mut SampleGenotypeCall,
            ) {
                self.0
                    .fill_from_ref_block_with_ploidy(site, block, ploidy, call);
            }
            fn fill_from_missing_with_ploidy(
                &self,
                site: &UnifiedSite,
                ploidy: EffectivePloidy,
                call: &mut SampleGenotypeCall,
            ) {
                self.0.fill_from_missing_with_ploidy(site, ploidy, call);
            }
            fn fill_from_spanning_variant_with_ploidy(
                &self,
                site: &UnifiedSite,
                span_var: &VariantRecord,
                ploidy: EffectivePloidy,
                call: &mut SampleGenotypeCall,
            ) {
                self.0
                    .fill_from_spanning_variant_with_ploidy(site, span_var, ploidy, call);
            }
            fn allows_direct_ref_block_soa(&self) -> bool {
                false
            }
        }

        // 4 samples exercising:
        // - pos 100..104 spanning deletion in S0 + compound het SNV at 102 in S1 + 0/* in S2 + gap/missing in S3
        // - pos 200 multiallelic SNV + uncalled allele with AD > 0 + haploid call + short-uncalled span bridging
        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 100,
            qual: 85.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGTA"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 48,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![480, 0, 450, 500, 490, 990],
            ps: Some(100),
        });
        s0.ref_blocks
            .push(RefBlock::new(105, 199, 28, 50, 500, 50, 22));
        s0.variants.push(VariantRecord {
            pos: 200,
            qual: 70.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T"), AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 42,
            dp: 32,
            min_dp: None,
            ad: compact_slice![14, 15, 3, 0],
            vaf: compact_slice![0.4688, 0.0938, 0.0],
            pl: compact_slice![420, 0, 400, 380, 350, 900, 500, 480, 950, 990],
            ps: None,
        });

        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks
            .push(RefBlock::new(1, 99, 30, 45, 450, 45, 25));
        // Phased upstream del + phased local SNP on opposite hap -> compound het `*|1`
        s1.variants.push(VariantRecord {
            pos: 100,
            qual: 80.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ACGTA"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::REF],
            phased: true,
            gq: 45,
            dp: 32,
            min_dp: None,
            ad: compact_slice![16, 16, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![450, 0, 430, 500, 490, 990],
            ps: Some(100),
        });
        s1.variants.push(VariantRecord {
            pos: 102,
            qual: 75.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"G"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"T")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 40,
            dp: 30,
            min_dp: None,
            ad: compact_slice![15, 15, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![400, 0, 420, 450, 450, 900],
            ps: Some(100),
        });
        s1.ref_blocks
            .push(RefBlock::new(103, 199, 28, 45, 450, 45, 22));
        s1.variants.push(VariantRecord {
            pos: 200,
            qual: 65.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            gq: 55,
            dp: 28,
            min_dp: None,
            ad: compact_slice![0, 28, 0],
            vaf: compact_slice![1.0, 0.0],
            pl: compact_slice![700, 84, 0, 750, 90, 990],
            ps: None,
        });

        // S2: 0/0 RefCall bridging pos 100 (short uncalled span) + RefBlock covering pos 102 and 200
        let mut s2 = PackedWindowBuffer::new();
        s2.variants.push(VariantRecord {
            pos: 100,
            qual: 1.0,
            filter: FilterStatus::RefCall,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
            phased: false,
            gq: 35,
            dp: 25,
            min_dp: None,
            ad: compact_slice![25, 0, 0],
            vaf: compact_slice![0.0, 0.0],
            pl: compact_slice![0, 35, 350, 40, 380, 990],
            ps: None,
        });
        s2.ref_blocks
            .push(RefBlock::new(101, 250, 28, 45, 450, 45, 20));

        // S3: Haploid 0/1->1 alt at 200, missing at 100/102
        let mut s3 = PackedWindowBuffer::new();
        s3.ref_blocks.push(RefBlock::new_with_pl00(
            1,
            199,
            0,
            0,
            0,
            0,
            0,
            0,
            REF_FLAG_MISSING_GT | REF_FLAG_HAS_GQ,
            FilterStatus::Pass,
            None,
        ));
        s3.variants.push(VariantRecord {
            pos: 200,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"C"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            phased: false,
            gq: 38,
            dp: 20,
            min_dp: None,
            ad: compact_slice![0, 20, 0],
            vaf: compact_slice![1.0, 0.0],
            pl: compact_slice![400, 0, 990],
            ps: None,
        });
        // Wait: make haploid variant record `is_haploid()` explicit via REF_FLAG_HAPLOID? VariantRecord::is_haploid checks gt[1].is_none(), which is already true!
        let _ = REF_FLAG_HAPLOID;

        let samples = vec![s0, s1, s2, s3];
        let dense_cfg = FilterConfig {
            extra_info: ExtraInfoFlags::ALL,
            emit_rnc: true,
            local_alleles: false,
            ..FilterConfig::default()
        };
        let local_cfg = FilterConfig {
            local_alleles: true,
            ..dense_cfg
        };

        let mut dense_recs = Vec::new();
        for_each_genotyped_site_with_context(
            &samples,
            1,
            300,
            None,
            None,
            &dense_cfg,
            &DefaultDeepVariantAggregator,
            |rec| {
                dense_recs.push(rec.clone());
                Ok(())
            },
        )
        .unwrap();

        let indexed = unify_window_sites_with_carriers(
            &samples,
            1,
            300,
            None,
            None,
            local_cfg.spanning_deletions,
        );
        let mut local_fast_recs = Vec::new();
        for_each_genotyped_site_slice_indexed(
            &samples,
            &indexed,
            0,
            indexed.sites.len(),
            300,
            None,
            &local_cfg,
            &DefaultDeepVariantAggregator,
            |rec| {
                local_fast_recs.push(rec.clone());
                Ok(())
            },
        )
        .unwrap();

        let mut local_general_recs = Vec::new();
        for_each_genotyped_site_with_context(
            &samples,
            1,
            300,
            None,
            None,
            &local_cfg,
            &GeneralLocalAggregator(DefaultDeepVariantAggregator),
            |rec| {
                local_general_recs.push(rec.clone());
                Ok(())
            },
        )
        .unwrap();

        assert_eq!(dense_recs.len(), 3);
        assert_eq!(local_fast_recs.len(), 3);
        assert_eq!(local_general_recs.len(), 3);

        let dict = BcfStringMap::new_with_local_alleles(ExtraInfoFlags::ALL, true, true);
        for (i, ((d, lf), lg)) in dense_recs
            .iter()
            .zip(local_fast_recs.iter())
            .zip(local_general_recs.iter())
            .enumerate()
        {
            // Tiled fast path vs GeneralLocalAggregator bit-for-bit parity
            assert_eq!(lf, lg, "MergedSiteRecord mismatch at site {i}");
            let mut v_lf = Vec::new();
            let mut v_lg = Vec::new();
            format_site_record("chr1", lf, &mut v_lf);
            format_site_record("chr1", lg, &mut v_lg);
            assert_eq!(v_lf, v_lg, "VCF mismatch at site {i}");
            let mut b_lf = Vec::new();
            let mut b_lg = Vec::new();
            format_bcf_site_record_with_dict(0, lf, dict, &mut b_lf);
            format_bcf_site_record_with_dict(0, lg, dict, &mut b_lg);
            assert_eq!(b_lf, b_lg, "BCF mismatch at site {i}");

            // Dense vs Local INFO/site/sample parity
            assert_eq!(d.site, lf.site);
            assert_eq!(d.filter, lf.filter);
            assert_eq!(d.info_ns, lf.info_ns);
            assert_eq!(d.info_an, lf.info_an);
            assert_eq!(d.info_ac, lf.info_ac);
            assert_eq!(d.info_af, lf.info_af);
            assert_eq!(d.info_aq, lf.info_aq, "INFO/AQ mismatch at site {i}");
            assert_eq!(d.info_dp, lf.info_dp);
            assert_eq!(d.rich_info, lf.rich_info, "rich_info mismatch at site {i}");

            for s_idx in 0..samples.len() {
                let mut expected_local = d.samples.get(s_idx);
                localize_dense_call(&mut expected_local);
                assert_eq!(
                    lf.samples.get(s_idx),
                    expected_local,
                    "sample {s_idx} mismatch at site {i}"
                );
            }
        }
    }

    #[test]
    fn test_local_alleles_prepared_refblock_avoids_dense_pl_widening() {
        let mut samples = Vec::new();
        // 100 distinct insertion ALTs at pos=10 across 100 carrier samples, plus 4 refblock samples.
        for i in 0..100usize {
            let mut alt = vec![b'A'];
            alt.extend(std::iter::repeat_n(b'C', i + 1));
            let mut s = PackedWindowBuffer::new();
            s.variants.push(VariantRecord {
                pos: 10,
                qual: 40.0,
                filter: FilterStatus::Pass,
                ref_allele: AlleleBytes::from_slice(b"A"),
                alt_alleles: compact_slice![AlleleBytes::from_slice(&alt)],
                gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                phased: false,
                gq: 40,
                dp: 30,
                min_dp: None,
                ad: compact_slice![15, 15, 0],
                vaf: compact_slice![0.5, 0.0],
                pl: compact_slice![200, 0, 250, 990, 990, 990],
                ps: None,
            });
            samples.push(s);
        }
        for _ in 0..4 {
            let mut s = PackedWindowBuffer::new();
            s.ref_blocks
                .push(RefBlock::new(1, 50, 30, 40, 990, 255, 30));
            samples.push(s);
        }

        let local_cfg = FilterConfig {
            local_alleles: true,
            ..FilterConfig::default()
        };

        let mut unindexed_recs = Vec::new();
        for_each_genotyped_site_with_context(
            &samples,
            1,
            50,
            None,
            None,
            &local_cfg,
            &DefaultDeepVariantAggregator,
            |rec| {
                unindexed_recs.push(rec.clone());
                Ok(())
            },
        )
        .unwrap();

        let indexed = unify_window_sites_with_carriers(
            &samples,
            1,
            50,
            None,
            None,
            local_cfg.spanning_deletions,
        );
        let mut indexed_recs = Vec::new();
        for_each_genotyped_site_slice_indexed(
            &samples,
            &indexed,
            0,
            indexed.sites.len(),
            50,
            None,
            &local_cfg,
            &DefaultDeepVariantAggregator,
            |rec| {
                indexed_recs.push(rec.clone());
                Ok(())
            },
        )
        .unwrap();

        for recs in [&unindexed_recs, &indexed_recs] {
            assert_eq!(recs.len(), 1);
            let rec = &recs[0];
            assert_eq!(rec.site.alt_alleles.len(), 100);
            // Local PLs should remain capped at biallelic length 3 (never widened to diploid(101)=5151).
            assert!(
                rec.samples.pl_stride <= 3,
                "expected local pl_stride <= 3, got {}",
                rec.samples.pl_stride
            );
            assert!(rec.samples.pl_data.len() <= samples.len() * 3);
        }
        assert_eq!(unindexed_recs[0], indexed_recs[0]);
    }

    #[test]
    fn test_spanning_deletion_local_without_star_matches_dense_in_o1() {
        let agg = DefaultDeepVariantAggregator;

        // Build both a 2-ALT site (no `*`) and a 300-ALT site (no `*`).
        let site_2 = UnifiedSite {
            pos: 100,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"C"), AlleleBytes::from_slice(b"G")],
            uncalled_alts: CompactSlice::new(),
            qual: 30.0,
        };
        let mut alts_300 = CompactSlice::new();
        for i in 0..300usize {
            let mut alt = vec![b'A'];
            alt.extend(std::iter::repeat_n(b'T', i + 1));
            alts_300.push(AlleleBytes::from_slice(&alt));
        }
        let site_300 = UnifiedSite {
            pos: 100,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: alts_300,
            uncalled_alts: CompactSlice::new(),
            qual: 30.0,
        };

        // 1) Diploid het deletion (0/1 at upstream pos=98: ATGC -> A), AD & VAF present.
        let het_del = VariantRecord {
            pos: 98,
            qual: 35.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ATGC"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 32,
            dp: 24,
            min_dp: Some(20),
            ad: compact_slice![12, 12, 0],
            vaf: compact_slice![0.5, 0.0],
            pl: compact_slice![180, 0, 210, 990, 990, 990],
            ps: None,
        };
        // 2) Diploid hom deletion (1/1), empty AD/VAF.
        let hom_del = VariantRecord {
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            ad: CompactSlice::new(),
            vaf: CompactSlice::new(),
            pl: compact_slice![350, 25, 0, 990, 990, 990],
            ..het_del.clone()
        };
        // 3) Diploid multiallelic (1/2: alt 1 deletes pos=100, alt 2 is non-deleting SNV at pos=98).
        let multi_del = VariantRecord {
            pos: 98,
            qual: 40.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ATGC"),
            alt_alleles: compact_slice![
                AlleleBytes::from_slice(b"A"),
                AlleleBytes::from_slice(b"TTGC"),
            ],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(2)],
            phased: true,
            gq: 28,
            dp: 30,
            min_dp: None,
            ad: compact_slice![5, 10, 15, 0],
            vaf: compact_slice![0.33, 0.50, 0.0],
            pl: compact_slice![200, 110, 120, 40, 0, 50, 990, 990, 990, 990],
            ps: Some(98),
        };
        // 4) Haploid deletion (1), AD & VAF present.
        let hap_del = VariantRecord {
            pos: 98,
            qual: 35.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ATGC"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            phased: false,
            gq: 30,
            dp: 15,
            min_dp: None,
            ad: compact_slice![1, 14, 0],
            vaf: compact_slice![0.93, 0.0],
            pl: compact_slice![250, 0, 990, 990, 990, 990],
            ps: None,
        };

        let cases = [
            (&het_del, EffectivePloidy::Diploid),
            (&hom_del, EffectivePloidy::Diploid),
            (&multi_del, EffectivePloidy::Diploid),
            (&hap_del, EffectivePloidy::Haploid),
        ];

        for site in [&site_2, &site_300] {
            for (span_var, ploidy) in cases {
                let mut dense = SampleGenotypeCall::default();
                agg.fill_from_spanning_variant_with_ploidy(site, span_var, ploidy, &mut dense);
                localize_dense_call(&mut dense);

                let mut local = SampleGenotypeCall::default();
                agg.fill_from_spanning_variant_local_with_ploidy(site, span_var, ploidy, &mut local);

                assert_eq!(local, dense);
                assert!(local.rnc.contains(&NoCallReason::SpanningDeletion));
                assert!(
                    local.pl.capacity() <= 6,
                    "expected O(1) stack-only PL capacity <= 6, got {}",
                    local.pl.capacity()
                );
            }
        }
    }

    #[test]
    fn test_zero_ploidy_chr_y_female_spurious_nocall_and_refblock_stays_dot() {
        use crate::TargetRegions;
        use crate::ploidy::SampleSex;

        let mut s_male = PackedWindowBuffer::new();
        s_male.variants.push(VariantRecord {
            pos: 100,
            qual: 45.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"ATGC"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"A")],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            phased: false,
            gq: 42,
            dp: 25,
            min_dp: None,
            ad: compact_slice![0, 25, 0],
            vaf: compact_slice![1.0, 0.0],
            pl: compact_slice![300, 0],
            ps: None,
        });

        let mut s_female = PackedWindowBuffer::new();
        s_female.variants.push(VariantRecord {
            pos: 100,
            qual: 0.0,
            filter: FilterStatus::NoCall,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: compact_slice![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            phased: false,
            gq: 0,
            dp: 0,
            min_dp: None,
            ad: CompactSlice::new(),
            vaf: CompactSlice::new(),
            pl: compact_slice![0, 0, 0, 0, 0, 0],
            ps: None,
        });
        s_female
            .ref_blocks
            .push(RefBlock::new(101, 110, 20, 30, 300, 30, 18));

        let samples = vec![s_male, s_female];
        let sample_names = vec!["S_MALE".to_string(), "S_FEMALE".to_string()];
        let mut sex_cfg = PloidyConfig::new();
        sex_cfg.custom_par_regions = Some(TargetRegions::new());
        sex_cfg.set_sample_sex("S_MALE", SampleSex::Male);
        sex_cfg.set_sample_sex("S_FEMALE", SampleSex::Female);
        let ctx_y = ContigPloidyContext::new("chrY", &sample_names, &sex_cfg);

        for local_alleles in [false, true] {
            let cfg = FilterConfig {
                emit_rnc: true,
                extra_info: ExtraInfoFlags::ALL,
                local_alleles,
                ..FilterConfig::default()
            };

            let mut unindexed_recs = Vec::new();
            for_each_genotyped_site_with_context(
                &samples,
                1,
                200,
                None,
                Some(&ctx_y),
                &cfg,
                &DefaultDeepVariantAggregator,
                |rec| {
                    unindexed_recs.push(rec.clone());
                    Ok(())
                },
            )
            .unwrap();

            let indexed = unify_window_sites_with_carriers(
                &samples,
                1,
                200,
                None,
                Some(&ctx_y),
                cfg.spanning_deletions,
            );
            let mut indexed_recs = Vec::new();
            for_each_genotyped_site_slice_indexed(
                &samples,
                &indexed,
                0,
                indexed.sites.len(),
                200,
                Some(&ctx_y),
                &cfg,
                &DefaultDeepVariantAggregator,
                |rec| {
                    indexed_recs.push(rec.clone());
                    Ok(())
                },
            )
            .unwrap();

            for recs in [&unindexed_recs, &indexed_recs] {
                assert_eq!(recs.len(), 1);
                let rec = &recs[0];
                assert!(
                    rec.site.uncalled_alts.is_empty(),
                    "zero-ploidy sample should not contribute INFO/UNCALLED: {:?}",
                    rec.site.uncalled_alts
                );
                let female_call = rec.samples.get(1);
                assert_eq!(
                    female_call.gt,
                    [GenotypeAllele::MISSING, GenotypeAllele::NONE]
                );
                assert_eq!(
                    female_call.rnc,
                    [NoCallReason::ZeroPloidy, NoCallReason::None]
                );
                assert_eq!(female_call.gq, None);
                assert_eq!(female_call.dp, None);
                assert_eq!(female_call.min_dp, None);
                assert!(female_call.pl.is_empty());
                assert!(female_call.ad.is_empty());
                assert!(female_call.vaf.is_empty());
                assert!(female_call.laa.is_empty());
            }
            assert_eq!(unindexed_recs[0], indexed_recs[0]);
        }
    }
}
