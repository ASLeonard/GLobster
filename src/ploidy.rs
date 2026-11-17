use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result, bail};

use crate::index::{TargetInterval, TargetRegions};
use crate::schema::{PackedWindowBuffer, RefBlock};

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

/// Cohort-wide ploidy configuration governing explicitly configured haploid contigs,
/// sex chromosomes (`chrX` / `chrY`), Pseudoautosomal Regions (`--par-bed`), and per-sample biological sex.
#[derive(Debug, Clone)]
pub struct PloidyConfig {
    /// Custom PAR intervals (from `--par-bed`). No built-in PAR coordinates are assumed.
    pub custom_par_regions: Option<TargetRegions>,
    /// Contigs explicitly configured as strictly haploid across all samples (empty by default).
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
    /// Creates a new `PloidyConfig` with no assumed haploid contigs, PAR intervals, or sample sexes.
    pub fn new() -> Self {
        Self {
            custom_par_regions: None,
            haploid_contigs: HashSet::new(),
            sample_sex: HashMap::new(),
        }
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

    /// Returns true if `contig` is explicitly configured as an always-haploid contig (`--haploid-contigs`).
    #[inline]
    pub fn is_haploid_contig(&self, contig: &str) -> bool {
        self.haploid_contigs.contains(contig)
    }

    /// Returns true if `[start_pos, end_pos]` on `contig` overlaps a Pseudoautosomal Region (`--par-bed`).
    #[inline]
    pub fn is_par(&self, contig: &str, start_pos: u32, end_pos: u32) -> bool {
        if let Some(custom) = &self.custom_par_regions {
            return custom
                .contig_intervals(contig)
                .is_some_and(|ivs| ivs.iter().any(|iv| iv.overlaps(start_pos, end_pos)));
        }
        false
    }

    /// Returns true if explicit sex or PAR rules are active.
    #[inline]
    pub fn has_sex_or_par_rules(&self) -> bool {
        !self.sample_sex.is_empty() || self.custom_par_regions.is_some()
    }

    /// Computes the [`EffectivePloidy`] for `sample_name` on `contig` spanning `[start_pos, end_pos]`.
    ///
    /// Rules:
    /// 1. **Configured always-haploid contigs (`--haploid-contigs`)**: `EffectivePloidy::Haploid`.
    /// 2. **X chromosome (`chrX` / `X`)**:
    ///    - Inside configured PAR (`--par-bed`): `EffectivePloidy::Diploid` for both males and females.
    ///    - Outside PAR (non-PAR `chrX`):
    ///      - `Female` (`XX`): `EffectivePloidy::Diploid`
    ///      - `Male` (`XY`): `EffectivePloidy::Haploid`
    ///      - `Unknown`: preserves `record_is_haploid` (`Haploid` if the gVCF record is haploid, else `Diploid`).
    /// 3. **Y chromosome (`chrY` / `Y`)**:
    ///    - `Female` (`XX`): `EffectivePloidy::Zero` (suppresses female `chrY` records to `.` with `AN += 0`).
    ///    - `Male` (`XY`): `EffectivePloidy::Diploid` inside configured PAR, `EffectivePloidy::Haploid` outside PAR.
    ///    - `Unknown`: `EffectivePloidy::Diploid` inside configured PAR; outside PAR preserves `record_is_haploid`.
    /// 4. **All other contigs**: preserves `record_is_haploid` (`Haploid` if the gVCF record is haploid, else `Diploid`).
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
            if sex == SampleSex::Male || record_is_haploid {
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

    /// Validates that sample records in `window` on `contig` match the configured haploid ploidy.
    ///
    /// Fails when `--haploid-contigs` or `--sex-map` (for male non-PAR `X`/`Y` regions) is configured
    /// but the upstream gVCF contains diploid records in those haploid regions.
    pub fn validate_sample_window(
        &self,
        contig: &str,
        sample_name: &str,
        window: &PackedWindowBuffer,
    ) -> Result<()> {
        if self.is_haploid_contig(contig) {
            if let Some(v) = window.variants.iter().find(|v| !v.is_haploid()) {
                bail!(
                    "sample '{}' has diploid variant record at {}:{} on configured haploid contig '{}' \
                     (upstream gVCF must be called with haploid ploidy when --haploid-contigs is used)",
                    sample_name,
                    contig,
                    v.pos,
                    contig
                );
            }
            if let Some(b) = window
                .ref_blocks
                .iter()
                .find(|b| is_non_empty_diploid_ref_block(b))
            {
                bail!(
                    "sample '{}' has diploid reference block at {}:{}-{} on configured haploid contig '{}' \
                     (upstream gVCF must be called with haploid ploidy when --haploid-contigs is used)",
                    sample_name,
                    contig,
                    b.start,
                    b.end,
                    contig
                );
            }
        }

        if (is_x_contig(contig) || is_y_contig(contig))
            && self.get_sample_sex(sample_name) == SampleSex::Male
        {
            if let Some(v) = window
                .variants
                .iter()
                .find(|v| !self.is_par(contig, v.pos, v.end_pos()) && !v.is_haploid())
            {
                bail!(
                    "male sample '{}' has diploid variant record at {}:{} outside PAR \
                     (upstream gVCF was not called sex-aware or --par-bed is missing/incomplete)",
                    sample_name,
                    contig,
                    v.pos
                );
            }
            if let Some(b) = window.ref_blocks.iter().find(|b| {
                !self.is_par(contig, b.start, b.end) && is_non_empty_diploid_ref_block(b)
            }) {
                bail!(
                    "male sample '{}' has diploid reference block at {}:{}-{} outside PAR \
                     (upstream gVCF was not called sex-aware or --par-bed is missing/incomplete)",
                    sample_name,
                    contig,
                    b.start,
                    b.end
                );
            }
        }

        Ok(())
    }

    /// Pre-resolves ploidy rules and per-sample biological sex for a single `contig` across
    /// `sample_names` so inner Micro-Window genotyping loops require zero `HashMap`/`HashSet` lookups.
    pub fn for_contig(&self, contig: &str, sample_names: &[String]) -> ContigPloidyContext {
        ContigPloidyContext::new(contig, sample_names, self)
    }
}

#[inline]
fn is_non_empty_diploid_ref_block(b: &RefBlock) -> bool {
    !b.is_haploid() && (b.dp > 0 || b.min_dp > 0 || b.pl_00 > 0 || b.pl_01 > 0 || b.pl_11 > 0)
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
                let pars = config
                    .custom_par_regions
                    .as_ref()
                    .and_then(|custom| custom.contig_intervals(contig))
                    .map(|s| s.to_vec())
                    .unwrap_or_default();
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
                if sex == SampleSex::Male || record_is_haploid {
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
    use crate::schema::{AlleleBytes, FilterStatus, GenotypeAllele, REF_FLAG_HAPLOID, VariantRecord};
    use smallvec::smallvec;
    use std::fs;
    use tempfile::tempdir;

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
    fn test_custom_par_empty_defaults_and_effective_ploidy() -> Result<()> {
        let default_cfg = PloidyConfig::new();
        assert!(!default_cfg.is_haploid_contig("chrM"));
        assert!(!default_cfg.is_haploid_contig("MT"));
        assert!(!default_cfg.is_par("chrX", 500_000, 500_000));
        assert_eq!(
            default_cfg.effective_ploidy("chrM", 1_000, 1_000, "S1", false),
            EffectivePloidy::Diploid
        );
        assert_eq!(
            default_cfg.effective_ploidy("chrM", 1_000, 1_000, "S1", true),
            EffectivePloidy::Haploid
        );
        assert_eq!(
            default_cfg.effective_ploidy("chrY", 15_000_000, 15_000_000, "S1", false),
            EffectivePloidy::Diploid
        );

        let dir = tempdir()?;
        let par_bed = dir.path().join("par.bed");
        fs::write(
            &par_bed,
            "chrX\t10000\t2781479\nchrX\t155701382\t156030895\n",
        )?;

        let mut cfg = PloidyConfig::new();
        cfg.load_par_bed_file(&par_bed)?;
        cfg.add_haploid_contigs_str("chrM");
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

        // 4. chrY non-PAR (e.g. 15,000,000): Male is Haploid, Female is Zero, Unknown preserves record ploidy
        assert_eq!(
            cfg.effective_ploidy("chrY", 15_000_000, 15_000_000, "MALE_1", false),
            EffectivePloidy::Haploid
        );
        assert_eq!(
            cfg.effective_ploidy("chrY", 15_000_000, 15_000_000, "FEMALE_1", false),
            EffectivePloidy::Zero
        );
        assert_eq!(
            cfg.effective_ploidy("chrY", 15_000_000, 15_000_000, "UNLISTED", false),
            EffectivePloidy::Diploid
        );

        // 5. chrM (explicitly configured) is Haploid; MT (not configured) preserves native ploidy
        assert_eq!(
            cfg.effective_ploidy("chrM", 1_000, 1_000, "MALE_1", false),
            EffectivePloidy::Haploid
        );
        assert_eq!(
            cfg.effective_ploidy("MT", 1_000, 1_000, "FEMALE_1", false),
            EffectivePloidy::Diploid
        );

        Ok(())
    }

    #[test]
    fn test_validate_sample_window_rejects_diploid_records_in_haploid_regions() -> Result<()> {
        let dir = tempdir()?;
        let par_bed = dir.path().join("par.bed");
        fs::write(&par_bed, "chrX\t10000\t2781479\n")?;

        let mut cfg = PloidyConfig::new();
        cfg.load_par_bed_file(&par_bed)?;
        cfg.add_haploid_contigs_str("chrM");
        cfg.set_sample_sex("MALE_1", SampleSex::Male);
        cfg.set_sample_sex("FEMALE_1", SampleSex::Female);

        let diploid_var = VariantRecord {
            pos: 5_000_000,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 40,
            dp: 20,
            min_dp: None,
            ad: smallvec![10, 10, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![400, 0, 400, 450, 450, 900],
            ps: None,
        };
        let haploid_var = VariantRecord {
            gt: [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            pl: smallvec![400, 0, 900],
            ..diploid_var.clone()
        };

        // Diploid variant on male non-PAR chrX fails; inside PAR succeeds
        let mut male_nonpar_buf = PackedWindowBuffer::new();
        male_nonpar_buf.variants.push(diploid_var.clone());
        assert!(cfg.validate_sample_window("chrX", "MALE_1", &male_nonpar_buf).is_err());

        let mut male_par_buf = PackedWindowBuffer::new();
        let mut par_var = diploid_var.clone();
        par_var.pos = 500_000;
        male_par_buf.variants.push(par_var);
        cfg.validate_sample_window("chrX", "MALE_1", &male_par_buf)?;

        // Native haploid variant and haploid RefBlock on male non-PAR chrX succeed
        let mut male_hap_buf = PackedWindowBuffer::new();
        male_hap_buf.variants.push(haploid_var);
        male_hap_buf
            .ref_blocks
            .push(RefBlock::new(5_000_001, 5_000_100, 20, 40, 40, 40, REF_FLAG_HAPLOID));
        cfg.validate_sample_window("chrX", "MALE_1", &male_hap_buf)?;

        // Non-empty diploid RefBlock on male non-PAR chrY fails, whereas zero-depth block passes
        let mut male_y_diploid_rb = PackedWindowBuffer::new();
        male_y_diploid_rb
            .ref_blocks
            .push(RefBlock::new(10_000_000, 10_001_000, 10, 30, 300, 30, 0));
        assert!(cfg.validate_sample_window("chrY", "MALE_1", &male_y_diploid_rb).is_err());

        let mut male_y_empty_rb = PackedWindowBuffer::new();
        male_y_empty_rb
            .ref_blocks
            .push(RefBlock::new(1, 25_000, 0, 0, 0, 1, 0));
        cfg.validate_sample_window("chrY", "MALE_1", &male_y_empty_rb)?;

        // Female diploid records on chrX and chrY succeed (chrY is zero-ploidy, not haploid)
        cfg.validate_sample_window("chrX", "FEMALE_1", &male_nonpar_buf)?;
        cfg.validate_sample_window("chrY", "FEMALE_1", &male_y_diploid_rb)?;

        // Configured haploid contig chrM rejects diploid variant or non-empty diploid RefBlock
        let mut chrm_diploid_var = PackedWindowBuffer::new();
        chrm_diploid_var.variants.push(diploid_var);
        assert!(cfg.validate_sample_window("chrM", "FEMALE_1", &chrm_diploid_var).is_err());

        let mut chrm_diploid_rb = PackedWindowBuffer::new();
        chrm_diploid_rb
            .ref_blocks
            .push(RefBlock::new(1, 1000, 50, 40, 400, 40, 0));
        assert!(cfg.validate_sample_window("chrM", "FEMALE_1", &chrm_diploid_rb).is_err());

        Ok(())
    }
}
