use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result, bail};

use crate::index::{ContigInfo, TargetInterval, TargetRegions};

/// Biological sex / karyotype of a sample for sex-chromosome (`chrX` / `chrY`) ploidy determination.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum SampleSex {
    /// Sex not specified; preserves the sample gVCF record's native ploidy.
    #[default]
    Unknown,
    /// Karyotypic male (`XY`): haploid (`1`) on non-PAR `chrX` and non-PAR `chrY`, diploid (`2`) in PAR1/PAR2.
    Male,
    /// Karyotypic female (`XX`): diploid (`2`) across `chrX`, ploidy `0` (missing `.`) on `chrY`.
    Female,
}

impl SampleSex {
    /// Parses a sample sex token (`M`, `F`, `male`, `female`, `1`, `2`, `XY`, `XX`, `0`, `U`, `unknown`, `.`).
    pub fn from_token(token: &str) -> Result<Self> {
        match token.trim().to_ascii_uppercase().as_str() {
            "M" | "MALE" | "1" | "XY" => Ok(Self::Male),
            "F" | "FEMALE" | "2" | "XX" => Ok(Self::Female),
            "0" | "-9" | "U" | "UNK" | "UNKNOWN" | "." | "NA" | "N/A" | "OTHER" => {
                Ok(Self::Unknown)
            }
            other => bail!(
                "unrecognized sex code '{}' (expected M/F, male/female, XY/XX, or PLINK 1/2/0)",
                other
            ),
        }
    }
}

/// Effective ploidy of a sample at a genomic locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EffectivePloidy {
    /// Zero copies (e.g., female `XX` sample on `chrY`). Emits missing `.` with `AN += 0`.
    Zero,
    /// One copy (`0`, `1`, `.`, `PL` of length `K + 1`, `AN += 1` if called).
    Haploid,
    /// Two copies (`0/0`, `0/1`, `1/1`, `./.`, `PL` of length `(K+1)(K+2)/2`, `AN += 2` if called).
    Diploid,
}

impl EffectivePloidy {
    #[inline]
    pub const fn as_u8(self) -> u8 {
        match self {
            Self::Zero => 0,
            Self::Haploid => 1,
            Self::Diploid => 2,
        }
    }
}

/// Standard human reference genome build presets for `chrX` / `chrY` Pseudoautosomal Regions (`PAR1`, `PAR2`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenomeBuild {
    /// Human reference GRCh37 / hg19 / hs37d5 (`X` length 155,270,560 bp).
    Grch37,
    /// Human reference GRCh38 / hg38 / hs38DH (`chrX` length 156,040,895 bp).
    Grch38,
}

impl GenomeBuild {
    /// Parses a genome build string (`GRCh38`, `hg38`, `GRCh37`, `hg19`, `b37`, `hs37d5`, `hs38DH`).
    pub fn from_name(name: &str) -> Result<Self> {
        match name.trim().to_ascii_lowercase().as_str() {
            "grch38" | "hg38" | "hs38" | "hs38dh" | "38" => Ok(Self::Grch38),
            "grch37" | "hg19" | "b37" | "hs37" | "hs37d5" | "37" => Ok(Self::Grch37),
            other => bail!(
                "unsupported genome build '{}' (expected GRCh38/hg38 or GRCh37/hg19)",
                other
            ),
        }
    }

    /// Returns the 1-based inclusive `(PAR1, PAR2)` intervals for `contig` in this reference build.
    #[inline]
    pub fn par_intervals(self, contig: &str) -> Option<[TargetInterval; 2]> {
        if is_x_contig(contig) {
            match self {
                Self::Grch38 => Some([
                    TargetInterval::new(10_001, 2_781_479),
                    TargetInterval::new(155_701_383, 156_030_895),
                ]),
                Self::Grch37 => Some([
                    TargetInterval::new(60_001, 2_699_520),
                    TargetInterval::new(154_931_044, 155_260_560),
                ]),
            }
        } else if is_y_contig(contig) {
            match self {
                Self::Grch38 => Some([
                    TargetInterval::new(10_001, 2_781_479),
                    TargetInterval::new(56_887_903, 57_217_415),
                ]),
                Self::Grch37 => Some([
                    TargetInterval::new(10_001, 2_649_520),
                    TargetInterval::new(59_034_050, 59_363_566),
                ]),
            }
        } else {
            None
        }
    }

    /// Returns true if the 1-based span `[start_pos, end_pos]` on `contig` overlaps PAR1 or PAR2.
    #[inline]
    pub fn is_par(self, contig: &str, start_pos: u32, end_pos: u32) -> bool {
        if let Some(ivs) = self.par_intervals(contig) {
            ivs.iter().any(|iv| iv.overlaps(start_pos, end_pos))
        } else {
            false
        }
    }
}

/// Returns true if `contig` is a standard X chromosome identifier (`chrX`, `X`, `NC_000023.*`).
#[inline]
pub fn is_x_contig(contig: &str) -> bool {
    matches!(
        contig,
        "chrX" | "X" | "chrx" | "x" | "NC_000023.11" | "NC_000023.10"
    )
}

/// Returns true if `contig` is a standard Y chromosome identifier (`chrY`, `Y`, `NC_000024.*`).
#[inline]
pub fn is_y_contig(contig: &str) -> bool {
    matches!(
        contig,
        "chrY" | "Y" | "chry" | "y" | "NC_000024.10" | "NC_000024.9"
    )
}

/// Returns true if `contig` is a standard mitochondrial identifier (`chrM`, `MT`, `chrMT`, `M`, `NC_012920.1`).
#[inline]
pub fn is_mitochondrial_contig(contig: &str) -> bool {
    matches!(
        contig,
        "chrM" | "MT" | "chrMT" | "M" | "chrm" | "mt" | "NC_012920.1"
    )
}

/// Cohort-wide ploidy configuration governing haploid contigs (`chrM` / `MT`), sex chromosomes
/// (`chrX` / `chrY`), Pseudoautosomal Regions (`PAR1`, `PAR2`), and per-sample biological sex.
#[derive(Debug, Clone)]
pub struct PloidyConfig {
    /// Reference genome build for built-in PAR1/PAR2 coordinates (`GRCh38` or `GRCh37`).
    pub genome_build: Option<GenomeBuild>,
    /// Optional custom PAR intervals (from `--par-bed`), overriding built-in PAR coordinates when set.
    pub custom_par_regions: Option<TargetRegions>,
    /// Contigs that are strictly haploid across all samples (defaults to mitochondrial contigs).
    pub haploid_contigs: HashSet<String>,
    /// Map from sample name to biological sex (`Male`, `Female`, `Unknown`).
    pub sample_sex: HashMap<String, SampleSex>,
}

impl Default for PloidyConfig {
    fn default() -> Self {
        Self::new()
    }
}

impl PloidyConfig {
    /// Creates a new `PloidyConfig` with standard mitochondrial contigs (`chrM`, `MT`, `chrMT`, `M`, `NC_012920.1`)
    /// marked as haploid.
    pub fn new() -> Self {
        let mut haploid_contigs = HashSet::new();
        for c in ["chrM", "MT", "chrMT", "M", "NC_012920.1"] {
            haploid_contigs.insert(c.to_string());
        }
        Self {
            genome_build: None,
            custom_par_regions: None,
            haploid_contigs,
            sample_sex: HashMap::new(),
        }
    }

    /// Sets the reference genome build preset (`GRCh38` or `GRCh37`) for PAR1/PAR2 coordinates.
    pub fn with_genome_build(mut self, build: GenomeBuild) -> Self {
        self.genome_build = Some(build);
        self
    }

    /// Registers the biological sex for `sample_name`.
    pub fn set_sample_sex(&mut self, sample_name: impl Into<String>, sex: SampleSex) {
        self.sample_sex.insert(sample_name.into(), sex);
    }

    /// Returns the configured [`SampleSex`] for `sample_name` (or `SampleSex::Unknown` if not present).
    #[inline]
    pub fn get_sample_sex(&self, sample_name: &str) -> SampleSex {
        self.sample_sex
            .get(sample_name)
            .copied()
            .unwrap_or(SampleSex::Unknown)
    }

    /// Adds comma-separated contig names to the always-haploid contig set.
    pub fn add_haploid_contigs_str(&mut self, specs: &str) {
        for item in specs.split(',') {
            let trimmed = item.trim();
            if !trimmed.is_empty() {
                self.haploid_contigs.insert(trimmed.to_string());
            }
        }
    }

    /// Loads custom PAR intervals from a BED file (`0-based, half-open`) or region list file.
    pub fn load_par_bed_file(&mut self, path: &Path) -> Result<()> {
        let mut regions = self.custom_par_regions.take().unwrap_or_default();
        regions
            .add_bed_file(path)
            .with_context(|| format!("failed to load PAR BED file {}", path.display()))?;
        self.custom_par_regions = Some(regions);
        Ok(())
    }

    /// Loads sample sex assignments from a file.
    ///
    /// Supports both:
    /// 1. Two-column sex maps (`sample_id <tab/space/,> sex`, where `sex` is `M`/`F`/`1`/`2`/`male`/`female`).
    /// 2. Six-column PLINK `.ped` / `.fam` files (`FID IID PID MID SEX PHENO`, where column 2 is `IID` and column 5 is `SEX`).
    pub fn load_sex_map_file(&mut self, path: &Path) -> Result<()> {
        let file = File::open(path)
            .with_context(|| format!("failed to open sex map file {}", path.display()))?;
        self.load_sex_map_reader(BufReader::new(file))
            .with_context(|| format!("failed to parse sex map file {}", path.display()))
    }

    /// Loads sample sex assignments from any buffered reader.
    pub fn load_sex_map_reader<R: BufRead>(&mut self, reader: R) -> Result<()> {
        let mut saw_data_row = false;
        for (line_idx, line_res) in reader.lines().enumerate() {
            let line_num = line_idx + 1;
            let line = line_res?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }

            let fields: Vec<&str> = trimmed
                .split(|c: char| c.is_ascii_whitespace() || c == ',')
                .filter(|s| !s.is_empty())
                .collect();

            if fields.len() < 2 {
                bail!(
                    "line {}: expected at least 2 columns (sample and sex), got '{}'",
                    line_num,
                    trimmed
                );
            }

            // Skip optional header row (e.g. `sample\tsex` or `FID\tIID\tPID\tMID\tSEX`)
            if !saw_data_row
                && (fields[1].eq_ignore_ascii_case("sex")
                    || fields[1].eq_ignore_ascii_case("gender")
                    || (fields.len() >= 5 && fields[4].eq_ignore_ascii_case("sex")))
            {
                saw_data_row = true;
                continue;
            }
            saw_data_row = true;

            let (sample_id, sex_token) = if fields.len() >= 5 {
                // PLINK .ped / .fam format: FID IID PID MID SEX [PHENO...]
                (fields[1], fields[4])
            } else {
                // Standard 2-column format: SAMPLE SEX
                (fields[0], fields[1])
            };

            let sex = SampleSex::from_token(sex_token)
                .with_context(|| format!("line {} (sample '{}')", line_num, sample_id))?;
            self.sample_sex.insert(sample_id.to_string(), sex);
        }
        Ok(())
    }

    /// Returns a copy of this `PloidyConfig` with `genome_build` automatically inferred from
    /// the cohort's `##contig` header lengths if `genome_build` and `custom_par_regions` are both `None`.
    pub fn resolve_with_contigs(&self, contigs: &[ContigInfo]) -> Self {
        let mut resolved = self.clone();
        if resolved.genome_build.is_none() && resolved.custom_par_regions.is_none() {
            for c in contigs {
                if is_x_contig(&c.name) {
                    match c.length {
                        Some(156_040_895) => {
                            resolved.genome_build = Some(GenomeBuild::Grch38);
                            break;
                        }
                        Some(155_270_560) => {
                            resolved.genome_build = Some(GenomeBuild::Grch37);
                            break;
                        }
                        _ => {
                            if !resolved.sample_sex.is_empty() {
                                resolved.genome_build = Some(if c.name.starts_with("chr") {
                                    GenomeBuild::Grch38
                                } else {
                                    GenomeBuild::Grch37
                                });
                                break;
                            }
                        }
                    }
                }
            }
            if resolved.genome_build.is_none() && !resolved.sample_sex.is_empty() {
                let uses_chr_prefix = contigs.iter().any(|c| c.name.starts_with("chr"));
                resolved.genome_build = Some(if uses_chr_prefix {
                    GenomeBuild::Grch38
                } else {
                    GenomeBuild::Grch37
                });
            }
        }
        resolved
    }

    /// Returns true if `contig` is configured as an always-haploid contig (e.g., `chrM`, `MT`).
    #[inline]
    pub fn is_haploid_contig(&self, contig: &str) -> bool {
        is_mitochondrial_contig(contig) || self.haploid_contigs.contains(contig)
    }

    /// Returns true if `[start_pos, end_pos]` on `contig` overlaps a Pseudoautosomal Region (`PAR1`/`PAR2`).
    #[inline]
    pub fn is_par(&self, contig: &str, start_pos: u32, end_pos: u32) -> bool {
        if let Some(custom) = &self.custom_par_regions {
            return custom
                .contig_intervals(contig)
                .is_some_and(|ivs| ivs.iter().any(|iv| iv.overlaps(start_pos, end_pos)));
        }
        if let Some(build) = self.genome_build {
            return build.is_par(contig, start_pos, end_pos);
        }
        false
    }

    /// Returns true if explicit sex or PAR rules are active.
    #[inline]
    pub fn has_sex_or_par_rules(&self) -> bool {
        !self.sample_sex.is_empty()
            || self.genome_build.is_some()
            || self.custom_par_regions.is_some()
    }

    /// Computes the [`EffectivePloidy`] for `sample_name` on `contig` spanning `[start_pos, end_pos]`.
    ///
    /// Rules:
    /// 1. **Always-haploid contigs (`chrM`, `MT`, or `--haploid-contigs`)**: `EffectivePloidy::Haploid`.
    /// 2. **X chromosome (`chrX` / `X`)**:
    ///    - Inside PAR1/PAR2: `EffectivePloidy::Diploid` for both males and females.
    ///    - Outside PAR (non-PAR `chrX`):
    ///      - `Female` (`XX`): `EffectivePloidy::Diploid`
    ///      - `Male` (`XY`): `EffectivePloidy::Haploid`
    ///      - `Unknown`: preserves `record_is_haploid` (`Haploid` if the gVCF record is haploid, else `Diploid`).
    /// 3. **Y chromosome (`chrY` / `Y`)**:
    ///    - `Female` (`XX`): `EffectivePloidy::Zero` (suppresses spurious female `chrY` calls to `.` with `AN += 0`).
    ///    - `Male` (`XY`): `EffectivePloidy::Diploid` inside PAR1/PAR2, `EffectivePloidy::Haploid` outside PAR.
    ///    - `Unknown`: `EffectivePloidy::Diploid` inside PAR1/PAR2; outside PAR returns `Haploid` if
    ///      `record_is_haploid` or sex/PAR rules are active, otherwise `Diploid`.
    /// 4. **Autosomes**: preserves `record_is_haploid` (`Haploid` if the gVCF record is haploid, else `Diploid`).
    #[inline]
    pub fn effective_ploidy(
        &self,
        contig: &str,
        start_pos: u32,
        end_pos: u32,
        sample_name: &str,
        record_is_haploid: bool,
    ) -> EffectivePloidy {
        if self.is_haploid_contig(contig) {
            return EffectivePloidy::Haploid;
        }

        if is_x_contig(contig) {
            if self.is_par(contig, start_pos, end_pos) {
                return EffectivePloidy::Diploid;
            }
            return match self.get_sample_sex(sample_name) {
                SampleSex::Female => EffectivePloidy::Diploid,
                SampleSex::Male => EffectivePloidy::Haploid,
                SampleSex::Unknown => {
                    if record_is_haploid {
                        EffectivePloidy::Haploid
                    } else {
                        EffectivePloidy::Diploid
                    }
                }
            };
        }

        if is_y_contig(contig) {
            let sex = self.get_sample_sex(sample_name);
            if sex == SampleSex::Female {
                return EffectivePloidy::Zero;
            }
            if self.is_par(contig, start_pos, end_pos) {
                return EffectivePloidy::Diploid;
            }
            if sex == SampleSex::Male || record_is_haploid || self.has_sex_or_par_rules() {
                return EffectivePloidy::Haploid;
            }
            return EffectivePloidy::Diploid;
        }

        if record_is_haploid {
            EffectivePloidy::Haploid
        } else {
            EffectivePloidy::Diploid
        }
    }

    /// Pre-resolves ploidy rules and per-sample biological sex for a single `contig` across
    /// `sample_names` so inner Micro-Window genotyping loops require zero `HashMap`/`HashSet` lookups.
    pub fn for_contig(&self, contig: &str, sample_names: &[String]) -> ContigPloidyContext {
        ContigPloidyContext::new(contig, sample_names, self)
    }
}

/// Pre-classified contig type for fast inner-loop ploidy lookups.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContigPloidyKind {
    Autosomal,
    Haploid,
    SexX,
    SexY,
}

/// Per-contig pre-resolved ploidy context eliminating `HashMap` / `HashSet` string hashing
/// during Micro-Window site unification and genotyping.
#[derive(Debug, Clone)]
pub struct ContigPloidyContext {
    kind: ContigPloidyKind,
    has_sex_or_par_rules: bool,
    par_intervals: Vec<TargetInterval>,
    sample_sexes: Vec<SampleSex>,
}

impl ContigPloidyContext {
    pub fn new(contig: &str, sample_names: &[String], config: &PloidyConfig) -> Self {
        let kind = if config.is_haploid_contig(contig) {
            ContigPloidyKind::Haploid
        } else if is_x_contig(contig) {
            ContigPloidyKind::SexX
        } else if is_y_contig(contig) {
            ContigPloidyKind::SexY
        } else {
            ContigPloidyKind::Autosomal
        };

        let (par_intervals, sample_sexes) = match kind {
            ContigPloidyKind::SexX | ContigPloidyKind::SexY => {
                let pars = if let Some(custom) = &config.custom_par_regions {
                    custom
                        .contig_intervals(contig)
                        .map(|s| s.to_vec())
                        .unwrap_or_default()
                } else if let Some(build) = config.genome_build {
                    build
                        .par_intervals(contig)
                        .map(|arr| arr.to_vec())
                        .unwrap_or_default()
                } else {
                    Vec::new()
                };
                let sexes = sample_names
                    .iter()
                    .map(|name| config.get_sample_sex(name))
                    .collect();
                (pars, sexes)
            }
            ContigPloidyKind::Autosomal | ContigPloidyKind::Haploid => (Vec::new(), Vec::new()),
        };

        Self {
            kind,
            has_sex_or_par_rules: config.has_sex_or_par_rules(),
            par_intervals,
            sample_sexes,
        }
    }

    #[inline]
    pub fn kind(&self) -> ContigPloidyKind {
        self.kind
    }

    #[inline]
    fn is_par(&self, start_pos: u32, end_pos: u32) -> bool {
        self.par_intervals
            .iter()
            .any(|iv| iv.overlaps(start_pos, end_pos))
    }

    #[inline]
    fn sample_sex(&self, sample_idx: usize) -> SampleSex {
        self.sample_sexes
            .get(sample_idx)
            .copied()
            .unwrap_or(SampleSex::Unknown)
    }

    /// Computes [`EffectivePloidy`] for `sample_idx` over `[start_pos, end_pos]` in O(1) without hashing.
    #[inline]
    pub fn effective_ploidy_for_sample(
        &self,
        sample_idx: usize,
        start_pos: u32,
        end_pos: u32,
        record_is_haploid: bool,
    ) -> EffectivePloidy {
        match self.kind {
            ContigPloidyKind::Autosomal => {
                if record_is_haploid {
                    EffectivePloidy::Haploid
                } else {
                    EffectivePloidy::Diploid
                }
            }
            ContigPloidyKind::Haploid => EffectivePloidy::Haploid,
            ContigPloidyKind::SexX => {
                if self.is_par(start_pos, end_pos) {
                    return EffectivePloidy::Diploid;
                }
                match self.sample_sex(sample_idx) {
                    SampleSex::Female => EffectivePloidy::Diploid,
                    SampleSex::Male => EffectivePloidy::Haploid,
                    SampleSex::Unknown => {
                        if record_is_haploid {
                            EffectivePloidy::Haploid
                        } else {
                            EffectivePloidy::Diploid
                        }
                    }
                }
            }
            ContigPloidyKind::SexY => {
                let sex = self.sample_sex(sample_idx);
                if sex == SampleSex::Female {
                    return EffectivePloidy::Zero;
                }
                if self.is_par(start_pos, end_pos) {
                    return EffectivePloidy::Diploid;
                }
                if sex == SampleSex::Male || record_is_haploid || self.has_sex_or_par_rules {
                    return EffectivePloidy::Haploid;
                }
                EffectivePloidy::Diploid
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sex_map_and_ped_parsing() -> Result<()> {
        let input = "\
# Two-column and PED mixed test
sample\tsex
HG001\tF
HG002\tM
FAM1\tHG003\t0\t0\t1\t2
FAM1\tHG004\t0\t0\t2\t1
HG005,unknown
";
        let mut cfg = PloidyConfig::new();
        cfg.load_sex_map_reader(input.as_bytes())?;
        assert_eq!(cfg.get_sample_sex("HG001"), SampleSex::Female);
        assert_eq!(cfg.get_sample_sex("HG002"), SampleSex::Male);
        assert_eq!(cfg.get_sample_sex("HG003"), SampleSex::Male);
        assert_eq!(cfg.get_sample_sex("HG004"), SampleSex::Female);
        assert_eq!(cfg.get_sample_sex("HG005"), SampleSex::Unknown);
        assert_eq!(cfg.get_sample_sex("UNLISTED"), SampleSex::Unknown);
        Ok(())
    }

    #[test]
    fn test_grch38_par_and_effective_ploidy() {
        let mut cfg = PloidyConfig::new().with_genome_build(GenomeBuild::Grch38);
        cfg.set_sample_sex("MALE_1", SampleSex::Male);
        cfg.set_sample_sex("FEMALE_1", SampleSex::Female);

        // 1. chrX PAR1 (10,001..=2,781,479): both Male and Female are Diploid
        assert_eq!(
            cfg.effective_ploidy("chrX", 500_000, 500_000, "MALE_1", false),
            EffectivePloidy::Diploid
        );
        assert_eq!(
            cfg.effective_ploidy("chrX", 500_000, 500_000, "FEMALE_1", false),
            EffectivePloidy::Diploid
        );

        // 2. chrX non-PAR (e.g. 50,000,000): Male is Haploid, Female is Diploid
        assert_eq!(
            cfg.effective_ploidy("chrX", 50_000_000, 50_000_000, "MALE_1", false),
            EffectivePloidy::Haploid
        );
        assert_eq!(
            cfg.effective_ploidy("chrX", 50_000_000, 50_000_000, "FEMALE_1", false),
            EffectivePloidy::Diploid
        );

        // 3. chrX PAR2 (155,701,383..=156,030,895): Male is Diploid again
        assert_eq!(
            cfg.effective_ploidy("chrX", 155_800_000, 155_800_000, "MALE_1", false),
            EffectivePloidy::Diploid
        );

        // 4. chrY non-PAR (e.g. 15,000,000): Male is Haploid, Female is Zero
        assert_eq!(
            cfg.effective_ploidy("chrY", 15_000_000, 15_000_000, "MALE_1", false),
            EffectivePloidy::Haploid
        );
        assert_eq!(
            cfg.effective_ploidy("chrY", 15_000_000, 15_000_000, "FEMALE_1", false),
            EffectivePloidy::Zero
        );

        // 5. chrM: both Male and Female are Haploid
        assert_eq!(
            cfg.effective_ploidy("chrM", 1_000, 1_000, "MALE_1", false),
            EffectivePloidy::Haploid
        );
        assert_eq!(
            cfg.effective_ploidy("chrM", 1_000, 1_000, "FEMALE_1", false),
            EffectivePloidy::Haploid
        );
    }
}
