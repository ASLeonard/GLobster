use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result, bail};
use clap::{Parser, ValueEnum};
use globster::export::{ExportGvcfConfig, run_export_gvcf_pipeline};
use globster::genotyper::{ExtraInfoFlags, FilterConfig, VariantIdMode};
use globster::index::TargetRegions;
use globster::ploidy::PloidyConfig;
use globster::store::{
    DEFAULT_STORE_BATCH_SIZE, DEFAULT_STORE_COMPRESSION_LEVEL, StoreOptions, StoreReader,
};
use globster::writer::{DEFAULT_BGZF_COMPRESSION_LEVEL, OutputIndexFormat};
use globster::{IoConfig, IoMode, MergeConfig, run_merge_pipeline};

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum CliIoMode {
    Auto,
    Stream,
    Indexed,
}

impl From<CliIoMode> for IoMode {
    fn from(mode: CliIoMode) -> Self {
        match mode {
            CliIoMode::Auto => IoMode::Auto,
            CliIoMode::Stream => IoMode::Stream,
            CliIoMode::Indexed => IoMode::Indexed,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum CliVariantIdMode {
    Allele,
    None,
    Hash,
    Sequential,
}

impl From<CliVariantIdMode> for VariantIdMode {
    fn from(mode: CliVariantIdMode) -> Self {
        match mode {
            CliVariantIdMode::Allele => VariantIdMode::Allele,
            CliVariantIdMode::None => VariantIdMode::None,
            CliVariantIdMode::Hash => VariantIdMode::Hash,
            CliVariantIdMode::Sequential => VariantIdMode::Sequential,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CliMemoryBudget {
    Auto,
    Bytes(u64),
}

fn parse_memory_budget(raw: &str) -> std::result::Result<CliMemoryBudget, String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return Err(String::from("memory budget cannot be empty"));
    }
    if trimmed.eq_ignore_ascii_case("auto") {
        return Ok(CliMemoryBudget::Auto);
    }
    let split_idx = trimmed
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(trimmed.len());
    if split_idx == 0 {
        return Err(format!(
            "invalid memory budget '{raw}' (expected e.g. '64G', '32GiB', '4096M', '64', or 'auto')"
        ));
    }
    let (num_str, suffix) = trimmed.split_at(split_idx);
    let val: u64 = num_str
        .parse()
        .map_err(|_| format!("invalid numeric value in memory budget '{raw}'"))?;
    if val == 0 {
        return Err(String::from("memory budget must be greater than 0"));
    }
    let mult: u64 = match suffix.trim().to_ascii_lowercase().as_str() {
        "" | "g" | "gb" | "gib" => 1024 * 1024 * 1024,
        "k" | "kb" | "kib" => 1024,
        "m" | "mb" | "mib" => 1024 * 1024,
        "t" | "tb" | "tib" => 1024u64 * 1024 * 1024 * 1024,
        other => {
            return Err(format!(
                "unsupported memory budget unit '{other}' in '{raw}' (expected K/M/G/T, KB/MB/GB/TB, KiB/MiB/GiB/TiB, bare GiB integer, or 'auto')"
            ));
        }
    };
    val.checked_mul(mult)
        .map(CliMemoryBudget::Bytes)
        .ok_or_else(|| format!("memory budget '{raw}' overflows u64 bytes"))
}

/// GLobster: High-performance, low-memory DeepVariant gVCF to population VCF merger.
#[derive(Debug, Parser)]
#[command(name = "globster", version, about)]
struct Cli {
    /// Input indexed single-sample DeepVariant `.g.vcf.gz` files (must have `.tbi` or `.csi` indexes).
    #[arg(value_name = "GVCF")]
    inputs: Vec<PathBuf>,

    /// Optional text file containing one input `.g.vcf.gz` path per line (recommended for 1,000+ samples).
    #[arg(short = 'L', long = "file-list", value_name = "FILE")]
    file_list: Option<PathBuf>,

    /// Output population VCF/BCF file path (`.vcf.gz` / `.bgz` for BGZF-compressed VCF, `.bcf` for BCF2; pass `--compression-level 0` for uncompressed BGZF).
    #[arg(short = 'o', long = "output", value_name = "PATH", required_unless_present = "write_gvcfs")]
    output: Option<PathBuf>,

    /// Optional existing indexed population VCF/BCF (`.vcf.gz`, `.bgz`, or `.bcf`) for incremental `N+M` cohort updates.
    #[arg(long = "pvcf", visible_alias = "pVCF", value_name = "PATH")]
    pvcf: Option<PathBuf>,

    /// Allow non-gVCF single-sample VCF inputs missing '<*>' / '<NON_REF>' symbolic alleles (non-carrier sites without reference blocks become './.' and inflate AF).
    #[arg(long = "allow-vcf")]
    allow_vcf: bool,

    /// Restrict merge to comma-separated target genomic regions (e.g., `chr1`, `chr1:1000-2000`, `chr1:1000,chr2:500-900`).
    #[arg(short = 'r', long = "regions", value_name = "REGIONS")]
    regions: Option<String>,

    /// Restrict merge to target genomic regions listed in a BED file (0-based half-open) or region list file.
    #[arg(short = 'R', long = "regions-file", value_name = "FILE")]
    regions_file: Option<PathBuf>,

    /// Sample sex map file (`sample\tsex` with `M`/`F`/`1`/`2`) or 6-column PLINK `.ped`/`.fam` file for `chrX`/`chrY` ploidy (requires sex-aware upstream gVCFs).
    #[arg(
        short = 'S',
        long = "sex-map",
        visible_alias = "ped",
        value_name = "FILE"
    )]
    sex_map: Option<PathBuf>,

    /// Custom BED file (0-based half-open) defining Pseudoautosomal Regions (`PAR1`, `PAR2`) on `chrX`/`chrY`.
    #[arg(long = "par-bed", value_name = "FILE")]
    par_bed: Option<PathBuf>,

    /// Comma-separated list of contigs that are always haploid across all samples (none by default; requires haploid upstream gVCF records).
    #[arg(long = "haploid-contigs", value_name = "CONTIGS")]
    haploid_contigs: Option<String>,

    /// Minimum cohort site QUAL score required for PASS (sites below this are marked LowQual in FILTER).
    #[arg(long = "min-qual", default_value_t = 0.0, value_name = "FLOAT")]
    min_qual: f32,

    /// Minimum combined cohort read depth (INFO/DP) required for PASS (sites below this are marked LowDP in FILTER).
    #[arg(long = "min-dp", default_value_t = 0, value_name = "INT")]
    min_dp: u32,

    /// Minimum fraction (0.0-1.0) of eligible samples with called genotypes (INFO/NS) required for PASS (marked LowCallRate).
    #[arg(long = "min-call-rate", default_value_t = 0.0, value_name = "FLOAT")]
    min_call_rate: f32,

    /// Minimum number of called single-base homopolymer indel ALT alleles of the same 1-bp motif that triggers FILTER=Homopolymer (0 = disabled; note: fixed allele-count cutoffs scale with cohort size).
    #[arg(
        long = "max-homopolymer-alleles",
        default_value_t = 0,
        value_name = "N"
    )]
    max_homopolymer_alleles: usize,

    /// Minimum maximum per-allele Phred quality (INFO/AQ) required for PASS (0 = disabled).
    #[arg(long = "min-aq", default_value_t = 0, value_name = "INT")]
    min_aq: u32,

    /// Disable symbolic spanning deletion (`*`) allele emission; deletion-overlapped samples without a local called variant are masked to missing (`./.` or `.`, with `RNC` `--`/`-` if `--rnc` is enabled).
    #[arg(long = "no-spanning-deletions")]
    no_spanning_deletions: bool,

    /// Mask individual sample genotypes with sample DP below this threshold to missing (`./.` or `.`) (0 = disabled).
    #[arg(long = "min-sample-dp", default_value_t = 0, value_name = "INT")]
    min_sample_dp: u32,

    /// Mask individual sample genotypes with sample GQ below this threshold to missing (`./.` or `.`) (0 = disabled).
    #[arg(long = "min-sample-gq", default_value_t = 0, value_name = "INT")]
    min_sample_gq: u32,

    /// Emit conditional per-sample FORMAT/RNC reason-for-no-call codes on sites with at least one no-call reason.
    #[arg(long = "rnc")]
    rnc: bool,

    /// Comma-separated optional site-level INFO annotations (`NONE`, `ALL`, `MAF`, `F_MISSING`, `AC_Hom`, `AC_Het`, `AC_Hemi`, `HWE`, `ExcHet`, `AB`, `PASS_AC`, `HP`).
    #[arg(long = "info", default_value = "NONE", value_name = "FIELDS")]
    info: String,

    /// Variant ID format (`allele` = `<CHROM>_<POS>_<REF>_<ALT>` joined by `;` on multiallelics, `none` = `.`, `hash` = deterministic `v_<20 base36>`, `sequential` = `1,2,3,...`).
    #[arg(long = "id-mode", value_enum, default_value_t = CliVariantIdMode::Allele)]
    id_mode: CliVariantIdMode,

    /// Emit VCF v4.5 Local Alleles (FORMAT/LAA, LAD, LVAF, LPL) instead of dense AD/VAF/PL (default: off, emits VCF v4.2; VCF v4.5 requires compatible downstream tools such as bcftools 1.20+ or PLINK2).
    #[arg(long = "local-alleles")]
    local_alleles: bool,

    /// Write a CSI (`.csi`) index instead of the default Tabix (`.tbi`) index for `.vcf.gz` output.
    #[arg(long = "csi", conflicts_with = "no_index")]
    csi: bool,

    /// Disable on-the-fly `.tbi`/`.csi` index generation for `.vcf.gz` / `.bcf` output.
    #[arg(long = "no-index")]
    no_index: bool,

    /// Number of worker threads for parallel sample ingest, genotyping, and BGZF compression (default: all logical cores).
    #[arg(short = 't', long = "threads", value_name = "N")]
    threads: Option<usize>,

    /// Genomic Macro-Region size in base pairs (default: 33,554,432 bp).
    #[arg(long = "macro-region-size", default_value_t = 33_554_432)]
    macro_region_size: u32,

    /// Genomic Micro-Window size in base pairs (default: 131,072 bp; scales down only if --memory-budget is set; pins to --store native tile size when omitted unless a tighter --memory-budget forces a smaller window on read-only --store).
    #[arg(long = "window-size", value_name = "BP")]
    window_size: Option<u32>,

    /// Optional total process memory budget (e.g., `64G`, `32GiB`, `16384M`, bare GiB integer, or `auto` for cgroup/host RAM) to cap window, batch, and ring buffer footprints.
    #[arg(long = "memory-budget", value_name = "SIZE|auto", value_parser = parse_memory_budget)]
    memory_budget: Option<CliMemoryBudget>,

    /// Print detailed per-batch progress (contig coordinates, active windows, phase timings, and running site totals) to stderr.
    #[arg(short = 'v', long = "verbose")]
    verbose: bool,

    /// Input reading strategy: `auto` (ring stream in VCF order for whole-genome and --regions if monotonic, else warn + indexed), `stream`, or `indexed`.
    #[arg(long = "io-mode", value_enum, default_value_t = CliIoMode::Auto)]
    io_mode: CliIoMode,

    /// Per-sample sequential read buffer size in KiB (default: 4096 KiB in stream mode, scaled down only if --memory-budget is set, or 64 KiB in indexed mode).
    #[arg(long = "read-buffer-kb", value_name = "KIB")]
    read_buffer_kb: Option<usize>,

    /// Enable adaptive streaming I/O concurrency (scales background readers above `min(threads, samples)` on sustained throughput gains; default: off).
    #[arg(long = "adaptive-io", conflicts_with = "no_adaptive_io")]
    adaptive_io: bool,

    /// Explicitly pin background streaming readers to `min(threads, samples)` (default; retained for compatibility).
    #[arg(long = "no-adaptive-io")]
    no_adaptive_io: bool,

    /// Per-sample async read-ahead ring buffer depth in blocks (0 = fallback to indexed mode; default: 1 block in stream mode, scaled down only if --memory-budget is set).
    #[arg(long = "read-ahead-blocks", value_name = "N")]
    read_ahead_blocks: Option<usize>,

    /// BGZF output compression level (0 = uncompressed, 1 = fastest, 4 = fast default, 6 = zlib default, up to 9).
    #[arg(
        long = "compression-level",
        visible_alias = "compress-level",
        default_value_t = DEFAULT_BGZF_COMPRESSION_LEVEL,
        value_name = "LEVEL",
        value_parser = clap::value_parser!(u8).range(0..=9)
    )]
    compression_level: u8,

    /// Existing `.glst` binary gVCF store file (`--store`) to read existing samples from.
    #[arg(long = "store", value_name = "FILE")]
    store: Option<PathBuf>,

    /// Output `.glst` binary gVCF store file (`--write-store`) to create or append during merge/update.
    #[arg(long = "write-store", value_name = "FILE")]
    write_store: Option<PathBuf>,

    /// Number of samples grouped per `.glst` sample batch (default: 256).
    #[arg(long = "store-batch-size", default_value_t = DEFAULT_STORE_BATCH_SIZE, value_name = "N")]
    store_batch_size: usize,

    /// Compression level for `.glst` store payloads (0 = uncompressed raw, 1..=9 = DEFLATE, default: 2).
    #[arg(
        long = "store-compression-level",
        default_value_t = DEFAULT_STORE_COMPRESSION_LEVEL,
        value_name = "LEVEL",
        value_parser = clap::value_parser!(u8).range(0..=9)
    )]
    store_compression_level: u8,

    /// Omit verbatim raw VCF header templates from `.glst` store headers (keeps only structured provenance/contigs).
    #[arg(long = "store-no-raw-headers")]
    store_no_raw_headers: bool,

    /// Write the `.glst` master tile directory to a separate `.glidx` sidecar file instead of embedding at EOF.
    #[arg(long = "store-external-index")]
    store_external_index: bool,

    /// Export per-sample `.g.vcf.gz` (+ `.tbi`/`.csi`) files from a `--store` `.glst` archive into this directory.
    #[arg(long = "write-gvcfs", visible_alias = "write-gVCFs", value_name = "DIR")]
    write_gvcfs: Option<PathBuf>,

    /// Reference FASTA (`.fa`/`.fasta` with `.fai`, or BGZF `.fa.gz` with `.fai` + `.gzi`).
    /// Strongly recommended for cohort merging (`-o`, `--store`, `--write-store`) to left-align
    /// indels and tandem repeats in memory before site clustering (`.glst` stores always archive
    /// raw input records), and for `--write-gvcfs` (`REF=N` fallback on `<*>` blocks when omitted).
    /// Incompatible with `--pVCF` (use `--store` + `--write-store` for normalized `N+M` waves).
    #[arg(long = "fasta", value_name = "FILE")]
    fasta: Option<PathBuf>,

    /// Comma-separated list of sample names to export with `--write-gvcfs` (default: all samples in `--store`).
    #[arg(long = "samples", value_name = "SAMPLES")]
    samples: Option<String>,

    /// Text file with one sample name per line (`#` comments allowed) to export with `--write-gvcfs`.
    #[arg(long = "samples-file", value_name = "FILE")]
    samples_file: Option<PathBuf>,
}

fn read_nonempty_lines(path: &Path, flag_name: &str) -> Result<Vec<String>> {
    let content = fs::read_to_string(path)
        .with_context(|| format!("failed to read {flag_name} {}", path.display()))?;
    Ok(content
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(ToOwned::to_owned)
        .collect())
}

fn collect_export_samples(cli: &Cli) -> Result<Option<Vec<String>>> {
    if cli.samples.is_none() && cli.samples_file.is_none() {
        return Ok(None);
    }
    let mut names = Vec::new();
    let mut seen = HashSet::new();

    if let Some(raw) = &cli.samples {
        for part in raw.split(',') {
            let trimmed = part.trim();
            if trimmed.is_empty() {
                bail!("empty sample name in --samples");
            }
            if !seen.insert(trimmed.to_string()) {
                bail!("duplicate sample name '{trimmed}' in --samples / --samples-file");
            }
            names.push(trimmed.to_string());
        }
    }
    if let Some(path) = &cli.samples_file {
        for trimmed in read_nonempty_lines(path, "--samples-file")? {
            if !seen.insert(trimmed.clone()) {
                bail!("duplicate sample name '{trimmed}' in --samples / --samples-file");
            }
            names.push(trimmed);
        }
    }
    if names.is_empty() {
        bail!("no sample names found in --samples / --samples-file");
    }
    Ok(Some(names))
}

fn validate_cli_mode(cli: &Cli) -> Result<()> {
    if cli.write_gvcfs.is_some() {
        if cli.store.is_none() {
            bail!("--write-gvcfs requires --store <FILE>");
        }
        if cli.output.is_some() {
            bail!("--output / -o cannot be used with --write-gvcfs");
        }
        if !cli.inputs.is_empty() || cli.file_list.is_some() {
            bail!("positional GVCF inputs and --file-list cannot be used with --write-gvcfs");
        }
        if cli.pvcf.is_some() {
            bail!("--pvcf cannot be used with --write-gvcfs");
        }
        if cli.allow_vcf {
            bail!("--allow-vcf cannot be used with --write-gvcfs");
        }
        if cli.write_store.is_some() {
            bail!("--write-store cannot be used with --write-gvcfs");
        }
        if cli.sex_map.is_some() || cli.par_bed.is_some() || cli.haploid_contigs.is_some() {
            bail!("--sex-map, --par-bed, and --haploid-contigs cannot be used with --write-gvcfs");
        }
        if cli.min_qual != 0.0
            || cli.min_dp != 0
            || cli.min_call_rate != 0.0
            || cli.max_homopolymer_alleles != 0
            || cli.min_aq != 0
            || cli.no_spanning_deletions
            || cli.min_sample_dp != 0
            || cli.min_sample_gq != 0
            || cli.rnc
            || !cli.info.eq_ignore_ascii_case("NONE")
            || cli.local_alleles
            || cli.id_mode != CliVariantIdMode::Allele
        {
            bail!("merge genotyping/filtering flags cannot be used with --write-gvcfs");
        }
        if cli.window_size.is_some() {
            bail!(
                "--window-size cannot be used with --write-gvcfs (export reads the .glst store's native tile size)"
            );
        }
        if cli.io_mode != CliIoMode::Auto
            || cli.read_buffer_kb.is_some()
            || cli.adaptive_io
            || cli.no_adaptive_io
            || cli.read_ahead_blocks.is_some()
        {
            bail!(
                "gVCF streaming I/O flags (--io-mode, --read-buffer-kb, --adaptive-io, --no-adaptive-io, --read-ahead-blocks) cannot be used with --write-gvcfs"
            );
        }
        if cli.store_no_raw_headers
            || cli.store_external_index
            || cli.store_batch_size != DEFAULT_STORE_BATCH_SIZE
            || cli.store_compression_level != DEFAULT_STORE_COMPRESSION_LEVEL
        {
            bail!(
                "store creation flags (--store-batch-size, --store-compression-level, --store-no-raw-headers, --store-external-index) only apply when writing a .glst store"
            );
        }
    } else {
        if cli.samples.is_some() {
            bail!("--samples is only valid with --write-gvcfs");
        }
        if cli.samples_file.is_some() {
            bail!("--samples-file is only valid with --write-gvcfs");
        }
        if cli.pvcf.is_some() && cli.fasta.is_some() {
            bail!(
                "--pvcf / --pVCF cannot be combined with --fasta: incremental pVCF updates cannot reliably left-align raw right-anchored indels across macro-region boundaries or arbitrary repeat tracts; use --store <FILE> --fasta <FILE> (with --write-store <FILE> to append new gVCFs) instead"
            );
        }
    }
    Ok(())
}

fn collect_input_paths(cli: &Cli) -> Result<Vec<PathBuf>> {
    let mut paths = cli.inputs.clone();
    if let Some(list_path) = &cli.file_list {
        for line in read_nonempty_lines(list_path, "--file-list")? {
            paths.push(PathBuf::from(line));
        }
    }
    if paths.is_empty() && cli.store.is_none() {
        bail!(
            "no input .g.vcf.gz files or --store provided (pass positional GVCF paths, --file-list, or --store)"
        );
    }
    Ok(paths)
}

fn collect_target_regions(cli: &Cli) -> Result<Option<TargetRegions>> {
    if cli.regions.is_none() && cli.regions_file.is_none() {
        return Ok(None);
    }
    let mut targets = TargetRegions::new();
    if let Some(specs) = &cli.regions {
        targets.add_region_str(specs)?;
    }
    if let Some(path) = &cli.regions_file {
        targets.add_bed_file(path)?;
    }
    if targets.is_empty() {
        bail!("no valid target intervals found in --regions / --regions-file");
    }
    Ok(Some(targets))
}

fn build_ploidy_config(cli: &Cli) -> Result<PloidyConfig> {
    let mut cfg = PloidyConfig::new();
    if let Some(par_path) = &cli.par_bed {
        cfg.load_par_bed_file(par_path)?;
    }
    if let Some(sex_path) = &cli.sex_map {
        cfg.load_sex_map_file(sex_path)?;
    }
    if let Some(contigs) = &cli.haploid_contigs {
        cfg.add_haploid_contigs_str(contigs);
    }
    Ok(cfg)
}

fn build_filter_config(cli: &Cli) -> Result<FilterConfig> {
    if cli.min_qual < 0.0 || !cli.min_qual.is_finite() {
        bail!(
            "--min-qual must be a non-negative finite number (got {})",
            cli.min_qual
        );
    }
    if !(0.0..=1.0).contains(&cli.min_call_rate) || !cli.min_call_rate.is_finite() {
        bail!(
            "--min-call-rate must be between 0.0 and 1.0 inclusive (got {})",
            cli.min_call_rate
        );
    }
    let extra_info = ExtraInfoFlags::from_cli_str(&cli.info)?;
    Ok(FilterConfig {
        min_qual: cli.min_qual,
        min_dp: cli.min_dp,
        min_call_rate: cli.min_call_rate,
        max_homopolymer_alleles: cli.max_homopolymer_alleles,
        min_aq: cli.min_aq,
        spanning_deletions: !cli.no_spanning_deletions,
        min_sample_dp: cli.min_sample_dp,
        min_sample_gq: cli.min_sample_gq,
        emit_rnc: cli.rnc,
        extra_info,
        id_mode: cli.id_mode.into(),
        local_alleles: cli.local_alleles,
    })
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    validate_cli_mode(&cli)?;

    if let Some(threads) = cli.threads
        && threads > 0
    {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .thread_name(|_| String::from("globster-wrk"))
            .build_global()
            .context("failed to initialize global Rayon thread pool")?;
    }

    let target_regions = collect_target_regions(&cli)?;
    let index_format = if cli.no_index {
        OutputIndexFormat::None
    } else if cli.csi {
        OutputIndexFormat::Csi
    } else {
        OutputIndexFormat::Tbi
    };
    let memory_budget_bytes = match cli.memory_budget {
        None => None,
        Some(CliMemoryBudget::Auto) => globster::detect_memory_limit_bytes(),
        Some(CliMemoryBudget::Bytes(b)) => Some(b),
    };

    if let Some(output_dir) = &cli.write_gvcfs {
        let samples = collect_export_samples(&cli)?;
        let export_cfg = ExportGvcfConfig {
            store_path: cli.store.clone().context("missing --store")?,
            output_dir: output_dir.clone(),
            fasta_path: cli.fasta.clone(),
            samples,
            target_regions,
            index_format,
            compression_level: cli.compression_level,
            macro_region_size: cli.macro_region_size,
            memory_budget_bytes,
            verbose: cli.verbose,
        };
        let start = Instant::now();
        let stats = run_export_gvcf_pipeline(&export_cfg)?;
        let elapsed = start.elapsed();
        eprintln!(
            "[globster] Exported {} sample gVCFs across {} contigs ({} ref blocks, {} variant records) into {} in {:.2}s",
            stats.num_samples,
            stats.num_contigs,
            stats.total_ref_blocks,
            stats.total_variants,
            output_dir.display(),
            elapsed.as_secs_f64(),
        );
        return Ok(());
    }

    let output_vcf = cli.output.clone().context("missing -o / --output")?;
    let input_gvcfs = collect_input_paths(&cli)?;
    let ploidy_config = build_ploidy_config(&cli)?;
    let filter_config = build_filter_config(&cli)?;
    let window_size = resolve_window_size(
        cli.window_size,
        cli.pvcf.as_deref(),
        cli.store.as_deref(),
        cli.write_store.as_deref(),
        input_gvcfs.len(),
        memory_budget_bytes,
    )?;
    let store_options = StoreOptions {
        batch_size: cli.store_batch_size,
        compression_level: cli.store_compression_level,
        include_raw_headers: !cli.store_no_raw_headers,
        external_index: cli.store_external_index,
    };
    let config = MergeConfig {
        input_gvcfs,
        output_vcf: output_vcf.clone(),
        base_pvcf: cli.pvcf.clone(),
        input_store: cli.store.clone(),
        write_store: cli.write_store.clone(),
        store_options,
        index_format,
        target_regions,
        ploidy_config,
        filter_config,
        macro_region_size: cli.macro_region_size,
        window_size,
        memory_budget_bytes,
        allow_vcf: cli.allow_vcf,
        fasta_path: cli.fasta.clone(),
        verbose: cli.verbose,
        io_config: IoConfig {
            mode: cli.io_mode.into(),
            read_buffer_kb: cli.read_buffer_kb,
            adaptive_io: cli.adaptive_io && !cli.no_adaptive_io,
            read_ahead_blocks: cli.read_ahead_blocks,
            compression_level: cli.compression_level,
        },
    };

    let start = Instant::now();
    let stats = run_merge_pipeline(&config)?;
    let elapsed = start.elapsed();

    if cli.fasta.is_none() && cli.pvcf.is_none() {
        eprintln!(
            "[globster] Note: --fasta <FILE> was not provided; passing an indexed reference FASTA is strongly recommended to left-align indels and tandem repeats across samples (.glst stores always archive raw input records)."
        );
    }

    let index_note = match &stats.output_index_path {
        Some(idx) => format!(" (index: {})", idx.display()),
        None => String::new(),
    };
    let io_note = if stats.total_pread_calls > 0 {
        format!(
            " | io: {:.1} MiB, {} reads, {} seeks, pread_sum {:.2}s",
            stats.total_pread_bytes as f64 / (1024.0 * 1024.0),
            stats.total_pread_calls,
            stats.total_seeks,
            stats.total_pread_secs,
        )
    } else {
        String::new()
    };
    eprintln!(
        "[globster] Merged {} samples across {} contigs ({} macro-regions, {} variant sites) into {}{} in {:.2}s (meta {:.2}s | ingest {:.2}s | genotype+bgzf {:.2}s | write+index {:.2}s){}",
        stats.num_samples,
        stats.num_contigs,
        stats.num_macro_regions,
        stats.total_variant_sites,
        output_vcf.display(),
        index_note,
        elapsed.as_secs_f64(),
        stats.metadata_load_secs,
        stats.ingest_parse_secs,
        stats.genotype_encode_secs,
        stats.write_index_secs,
        io_note,
    );

    Ok(())
}

/// Resolves the processing/store window size, pinning to the existing store's `tile_size()`
/// whenever `--window-size` is omitted and either appending via `--write-store` or reading
/// `--store` without a tighter `--memory-budget`.
fn resolve_window_size(
    cli_window_size: Option<u32>,
    pvcf: Option<&Path>,
    store: Option<&Path>,
    write_store: Option<&Path>,
    num_input_gvcfs: usize,
    memory_budget_bytes: Option<u64>,
) -> Result<u32> {
    if let Some(w) = cli_window_size {
        return Ok(w);
    }
    if let Some(store_path) = store {
        let sr = StoreReader::open(store_path)?;
        let tile_size = sr.tile_size();
        if write_store.is_some() || memory_budget_bytes.is_none() {
            return Ok(tile_size);
        }
        let sizing_samples = if let Some(pvcf_path) = pvcf {
            globster::pvcf::BasePvcfDataset::sample_count(pvcf_path)?
                .saturating_add(num_input_gvcfs)
        } else {
            sr.num_samples().saturating_add(num_input_gvcfs)
        };
        let budget_win =
            globster::auto_window_size_with_budget(sizing_samples, memory_budget_bytes);
        return Ok(tile_size.min(budget_win));
    }
    if let Some(store_path) = pvcf.and(write_store).filter(|p| p.is_file()) {
        return Ok(StoreReader::open(store_path)?.tile_size());
    }
    let sizing_samples = if memory_budget_bytes.is_some() {
        if let Some(pvcf_path) = pvcf {
            globster::pvcf::BasePvcfDataset::sample_count(pvcf_path)?
                .saturating_add(num_input_gvcfs)
        } else {
            num_input_gvcfs
        }
    } else {
        num_input_gvcfs
    };
    Ok(globster::auto_window_size_with_budget(
        sizing_samples,
        memory_budget_bytes,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    #[test]
    fn test_cli_file_list_parsing() -> Result<()> {
        let dir = tempdir()?;
        let list_path = dir.path().join("samples.txt");
        fs::write(
            &list_path,
            "# cohort list\n/tmp/a.g.vcf.gz\n\n/tmp/b.g.vcf.gz\n",
        )?;

        let cli = Cli::parse_from([
            "globster",
            "--file-list",
            list_path.to_str().unwrap(),
            "-o",
            "out.vcf.gz",
        ]);
        let inputs = collect_input_paths(&cli)?;
        assert_eq!(
            inputs,
            vec![
                PathBuf::from("/tmp/a.g.vcf.gz"),
                PathBuf::from("/tmp/b.g.vcf.gz")
            ]
        );
        Ok(())
    }

    #[test]
    fn test_cli_target_regions_parsing() -> Result<()> {
        let dir = tempdir()?;
        let bed_path = dir.path().join("targets.bed");
        fs::write(&bed_path, "chr1\t999\t2000\n")?;

        let cli = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-r",
            "chr2:5000-6000",
            "-R",
            bed_path.to_str().unwrap(),
            "-o",
            "out.bcf",
        ]);
        let targets = collect_target_regions(&cli)?.expect("expected targets");
        assert!(targets.contains_contig("chr1"));
        assert!(targets.contains_contig("chr2"));
        assert!(!targets.contains_contig("chr3"));
        Ok(())
    }

    #[test]
    fn test_cli_ploidy_config_parsing() -> Result<()> {
        use globster::ploidy::SampleSex;

        let dir = tempdir()?;
        let sex_path = dir.path().join("cohort.sex");
        let par_path = dir.path().join("par.bed");
        fs::write(&sex_path, "HG001\tF\nHG002\tM\n")?;
        fs::write(&par_path, "chrX\t10000\t2781479\n")?;

        let cli = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "--sex-map",
            sex_path.to_str().unwrap(),
            "--par-bed",
            par_path.to_str().unwrap(),
            "--haploid-contigs",
            "chrEBV",
            "-o",
            "out.vcf.gz",
        ]);
        let ploidy = build_ploidy_config(&cli)?;
        assert_eq!(ploidy.get_sample_sex("HG001"), SampleSex::Female);
        assert_eq!(ploidy.get_sample_sex("HG002"), SampleSex::Male);
        assert!(ploidy.is_par("chrX", 500_000, 500_000));
        assert!(!ploidy.is_par("chrX", 5_000_000, 5_000_000));
        assert!(!ploidy.is_haploid_contig("chrM"));
        assert!(!ploidy.is_haploid_contig("MT"));
        assert!(ploidy.is_haploid_contig("chrEBV"));
        Ok(())
    }

    #[test]
    fn test_cli_filter_config_parsing() -> Result<()> {
        let cli = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "--min-qual",
            "25.5",
            "--min-dp",
            "20",
            "--min-call-rate",
            "0.9",
            "--max-homopolymer-alleles",
            "3",
            "--min-aq",
            "10",
            "-o",
            "out.vcf.gz",
        ]);
        let filter_cfg = build_filter_config(&cli)?;
        assert_eq!(
            filter_cfg,
            FilterConfig {
                min_qual: 25.5,
                min_dp: 20,
                min_call_rate: 0.9,
                max_homopolymer_alleles: 3,
                min_aq: 10,
                spanning_deletions: true,
                ..FilterConfig::default()
            }
        );

        let cli_opts = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "--min-sample-dp",
            "12",
            "--min-sample-gq",
            "20",
            "--rnc",
            "--info",
            "MAF,HWE,HP",
            "--local-alleles",
            "-o",
            "out.vcf.gz",
        ]);
        let filter_opts = build_filter_config(&cli_opts)?;
        assert_eq!(filter_opts.min_sample_dp, 12);
        assert_eq!(filter_opts.min_sample_gq, 20);
        assert!(filter_opts.emit_rnc);
        assert!(filter_opts.local_alleles);
        assert!(filter_opts.extra_info.contains(ExtraInfoFlags::MAF));
        assert!(filter_opts.extra_info.contains(ExtraInfoFlags::HWE));
        assert!(filter_opts.extra_info.contains(ExtraInfoFlags::HP));
        assert!(!filter_opts.extra_info.contains(ExtraInfoFlags::AB));

        let cli_bad_info = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "--info",
            "NO_SUCH_FIELD",
            "-o",
            "out.vcf.gz",
        ]);
        assert!(build_filter_config(&cli_bad_info).is_err());

        let cli_no_span = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "--no-spanning-deletions",
            "-o",
            "out.vcf.gz",
        ]);
        assert!(!build_filter_config(&cli_no_span)?.spanning_deletions);

        let cli_default_id = Cli::parse_from(["globster", "/tmp/a.g.vcf.gz", "-o", "out.vcf.gz"]);
        assert_eq!(
            build_filter_config(&cli_default_id)?.id_mode,
            VariantIdMode::Allele
        );
        for (arg, expected) in [
            ("none", VariantIdMode::None),
            ("allele", VariantIdMode::Allele),
            ("hash", VariantIdMode::Hash),
            ("sequential", VariantIdMode::Sequential),
        ] {
            let cli_id = Cli::parse_from([
                "globster",
                "/tmp/a.g.vcf.gz",
                "--id-mode",
                arg,
                "-o",
                "out.vcf.gz",
            ]);
            assert_eq!(build_filter_config(&cli_id)?.id_mode, expected);
        }
        Ok(())
    }

    #[test]
    fn test_cli_pvcf_flag_and_alias_parsing() {
        let cli_lower = Cli::parse_from([
            "globster",
            "--pvcf",
            "/tmp/cohort_n.vcf.gz",
            "/tmp/new_sample.g.vcf.gz",
            "-o",
            "/tmp/cohort_n1.vcf.gz",
        ]);
        assert_eq!(cli_lower.pvcf, Some(PathBuf::from("/tmp/cohort_n.vcf.gz")));

        let cli_alias = Cli::parse_from([
            "globster",
            "--pVCF",
            "/tmp/cohort_n.bcf",
            "/tmp/new_sample.g.vcf.gz",
            "-o",
            "/tmp/cohort_n1.bcf",
        ]);
        assert_eq!(cli_alias.pvcf, Some(PathBuf::from("/tmp/cohort_n.bcf")));
        assert!(!cli_alias.verbose);

        let cli_conflict = Cli::parse_from([
            "globster",
            "--pVCF",
            "/tmp/cohort_n.bcf",
            "--fasta",
            "/tmp/ref.fa",
            "/tmp/new_sample.g.vcf.gz",
            "-o",
            "/tmp/out.bcf",
        ]);
        let err = validate_cli_mode(&cli_conflict)
            .expect_err("expected --pVCF + --fasta to be rejected");
        assert!(err.to_string().contains("--pvcf / --pVCF cannot be combined with --fasta"));
        assert!(err.to_string().contains("--store"));
    }

    #[test]
    fn test_cli_verbose_flag_parsing() {
        let cli_short = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-o",
            "out.vcf.gz",
            "-v",
        ]);
        assert!(cli_short.verbose);

        let cli_long = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-o",
            "out.vcf.gz",
            "--verbose",
        ]);
        assert!(cli_long.verbose);
    }

    #[test]
    fn test_cli_io_redesign_flags_parsing() {
        let cli_default = Cli::parse_from(["globster", "/tmp/a.g.vcf.gz", "-o", "out.vcf.gz"]);
        assert_eq!(cli_default.io_mode, CliIoMode::Auto);
        assert_eq!(cli_default.read_buffer_kb, None);
        assert!(!cli_default.adaptive_io);
        assert!(!cli_default.no_adaptive_io);
        assert_eq!(cli_default.read_ahead_blocks, None);
        assert_eq!(cli_default.compression_level, 4);
        assert_eq!(cli_default.window_size, None);
        assert_eq!(cli_default.memory_budget, None);

        let cli_custom = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-o",
            "out.bcf",
            "--window-size",
            "50000",
            "--io-mode",
            "indexed",
            "--read-buffer-kb",
            "2048",
            "--no-adaptive-io",
            "--read-ahead-blocks",
            "8",
            "--compression-level",
            "1",
        ]);
        assert_eq!(cli_custom.io_mode, CliIoMode::Indexed);
        assert_eq!(cli_custom.read_buffer_kb, Some(2048));
        assert!(cli_custom.no_adaptive_io);
        assert_eq!(cli_custom.read_ahead_blocks, Some(8));
        assert_eq!(cli_custom.compression_level, 1);
        assert_eq!(cli_custom.window_size, Some(50_000));

        let cli_alias = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-o",
            "out.bcf",
            "--compress-level",
            "6",
        ]);
        assert_eq!(cli_alias.compression_level, 6);

        let cli_adaptive =
            Cli::parse_from(["globster", "/tmp/a.g.vcf.gz", "-o", "out.bcf", "--adaptive-io"]);
        assert!(cli_adaptive.adaptive_io);
        assert!(!cli_adaptive.no_adaptive_io);
        assert!(
            Cli::try_parse_from([
                "globster",
                "/tmp/a.g.vcf.gz",
                "-o",
                "out.bcf",
                "--adaptive-io",
                "--no-adaptive-io",
            ])
            .is_err()
        );

        for removed in [
            vec!["globster", "/tmp/a.g.vcf.gz", "-o", "out.bcf", "--io-threads", "8"],
            vec![
                "globster",
                "/tmp/a.g.vcf.gz",
                "-o",
                "out.bcf",
                "--compute-threads",
                "8",
            ],
            vec![
                "globster",
                "/tmp/a.g.vcf.gz",
                "-o",
                "out.bcf",
                "--io-concurrency",
                "8",
            ],
            vec![
                "globster",
                "/tmp/a.g.vcf.gz",
                "-o",
                "out.bcf",
                "--output-sync-file-range",
            ],
            vec![
                "globster",
                "/tmp/a.g.vcf.gz",
                "-o",
                "out.bcf",
                "--no-output-sync-file-range",
            ],
            vec![
                "globster",
                "/tmp/a.g.vcf.gz",
                "-o",
                "out.bcf",
                "--input-fadvise-random",
            ],
            vec!["globster", "/tmp/a.g.vcf.gz", "-o", "out.bcf", "--memtable-mb", "0"],
            vec![
                "globster",
                "/tmp/a.g.vcf.gz",
                "-o",
                "out.bcf",
                "--bgzf-decoder",
                "sirocco",
            ],
            vec![
                "globster",
                "/tmp/a.g.vcf.gz",
                "-o",
                "out.bcf",
                "--prefetch-batches",
                "2",
            ],
            vec!["globster", "/tmp/a.g.vcf.gz", "-o", "out.bcf", "--no-async-writer"],
        ] {
            assert!(
                Cli::try_parse_from(&removed).is_err(),
                "removed flag should be rejected: {removed:?}"
            );
        }

        assert!(Cli::try_parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-o",
            "out.bcf",
            "--compression-level",
            "10",
        ])
        .is_err());
    }

    #[test]
    fn test_cli_memory_budget_parsing() {
        const KIB: u64 = 1024;
        const MIB: u64 = 1024 * KIB;
        const GIB: u64 = 1024 * MIB;
        const TIB: u64 = 1024 * GIB;

        assert_eq!(parse_memory_budget("auto").unwrap(), CliMemoryBudget::Auto);
        assert_eq!(parse_memory_budget("AUTO").unwrap(), CliMemoryBudget::Auto);
        assert_eq!(
            parse_memory_budget("64").unwrap(),
            CliMemoryBudget::Bytes(64 * GIB)
        );
        assert_eq!(
            parse_memory_budget("32G").unwrap(),
            CliMemoryBudget::Bytes(32 * GIB)
        );
        assert_eq!(
            parse_memory_budget("32GiB").unwrap(),
            CliMemoryBudget::Bytes(32 * GIB)
        );
        assert_eq!(
            parse_memory_budget("16384M").unwrap(),
            CliMemoryBudget::Bytes(16384 * MIB)
        );
        assert_eq!(
            parse_memory_budget("512KiB").unwrap(),
            CliMemoryBudget::Bytes(512 * KIB)
        );
        assert_eq!(
            parse_memory_budget("1T").unwrap(),
            CliMemoryBudget::Bytes(TIB)
        );

        assert!(parse_memory_budget("0").is_err());
        assert!(parse_memory_budget("0G").is_err());
        assert!(parse_memory_budget("abc").is_err());
        assert!(parse_memory_budget("").is_err());
        assert!(parse_memory_budget("999999999999T").is_err());

        let cli = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-o",
            "out.bcf",
            "--memory-budget",
            "64G",
        ]);
        assert_eq!(cli.memory_budget, Some(CliMemoryBudget::Bytes(64 * GIB)));

        let cli_auto = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-o",
            "out.bcf",
            "--memory-budget",
            "auto",
        ]);
        assert_eq!(cli_auto.memory_budget, Some(CliMemoryBudget::Auto));
    }

    #[test]
    fn test_resolve_window_size_pins_to_existing_store_tile_size() {
        use globster::index::{ContigInfo, SampleCallerProvenance};
        use globster::store::{StoreSampleInput, StoreWriter};

        let dir = tempfile::tempdir().unwrap();
        let store_path = dir.path().join("cohort.glst");
        let dummy_pvcf = dir.path().join("base.bcf");
        fs::write(&dummy_pvcf, b"").unwrap();
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(1_000_000),
        }];
        let samples = vec![StoreSampleInput {
            sample_name: "S1".to_string(),
            provenance: SampleCallerProvenance::default(),
            raw_header_lines: None,
        }];
        let w = StoreWriter::create(&store_path, &contigs, &samples, 100_000, StoreOptions::default())
            .unwrap();
        w.finish().unwrap();

        let tight_budget = Some(16 * 1024 * 1024 * 1024);
        let roomier_budget = Some(64 * 1024 * 1024 * 1024);
        // Without write_store, 1 + 900 samples under a 16 GiB budget shrinks to 65_536.
        assert_eq!(
            resolve_window_size(None, None, Some(&store_path), None, 900, tight_budget).unwrap(),
            65_536
        );
        // Read-only --store with no memory budget pins to the existing store's 100_000 tile_size.
        assert_eq!(
            resolve_window_size(None, None, Some(&store_path), None, 900, None).unwrap(),
            100_000
        );
        // Read-only --store under a 64 GiB budget (budget_win = 131_072 >= 100_000) also pins to 100_000.
        assert_eq!(
            resolve_window_size(None, None, Some(&store_path), None, 900, roomier_budget).unwrap(),
            100_000
        );
        // Appending with --store + --write-store pins to the existing store's 100_000 tile_size.
        assert_eq!(
            resolve_window_size(
                None,
                None,
                Some(&store_path),
                Some(&store_path),
                900,
                tight_budget
            )
            .unwrap(),
            100_000
        );
        // Appending via --pvcf + existing --write-store also pins to 100_000.
        assert_eq!(
            resolve_window_size(
                None,
                Some(&dummy_pvcf),
                None,
                Some(&store_path),
                900,
                tight_budget
            )
            .unwrap(),
            100_000
        );
        // Explicit --window-size still overrides.
        assert_eq!(
            resolve_window_size(
                Some(50_000),
                None,
                Some(&store_path),
                Some(&store_path),
                900,
                tight_budget
            )
            .unwrap(),
            50_000
        );
    }

    #[test]
    fn test_cli_export_gvcfs_parsing_and_validation() -> Result<()> {
        let dir = tempdir()?;
        let samples_file = dir.path().join("samples.txt");
        fs::write(&samples_file, "# list\nS2\n\nS3\n")?;

        let cli_ok = Cli::parse_from([
            "globster",
            "--store",
            "cohort.glst",
            "--write-gvcfs",
            "out_gvcfs",
            "--fasta",
            "ref.fa",
            "--samples",
            "S1",
            "--samples-file",
            samples_file.to_str().unwrap(),
        ]);
        validate_cli_mode(&cli_ok)?;
        assert_eq!(
            collect_export_samples(&cli_ok)?,
            Some(vec!["S1".into(), "S2".into(), "S3".into()])
        );

        let cli_alias = Cli::parse_from([
            "globster",
            "--store",
            "cohort.glst",
            "--write-gVCFs",
            "out_gvcfs",
            "--fasta",
            "ref.fa",
        ]);
        validate_cli_mode(&cli_alias)?;
        assert_eq!(collect_export_samples(&cli_alias)?, None);

        // Omitting --fasta is allowed (warns and falls back to REF=N), while missing --store fails
        let cli_no_fa = Cli::parse_from([
            "globster",
            "--store",
            "cohort.glst",
            "--write-gvcfs",
            "out_gvcfs",
        ]);
        assert!(validate_cli_mode(&cli_no_fa).is_ok());

        let cli_no_store = Cli::parse_from([
            "globster",
            "--write-gvcfs",
            "out_gvcfs",
            "--fasta",
            "ref.fa",
        ]);
        assert!(validate_cli_mode(&cli_no_store).is_err());

        // Merge-only flags rejected with --write-gvcfs
        let cli_conflict_o = Cli::parse_from([
            "globster",
            "--store",
            "cohort.glst",
            "--write-gvcfs",
            "out_gvcfs",
            "--fasta",
            "ref.fa",
            "-o",
            "out.vcf.gz",
        ]);
        assert!(validate_cli_mode(&cli_conflict_o).is_err());

        let cli_conflict_qual = Cli::parse_from([
            "globster",
            "--store",
            "cohort.glst",
            "--write-gvcfs",
            "out_gvcfs",
            "--fasta",
            "ref.fa",
            "--min-qual",
            "10",
        ]);
        assert!(validate_cli_mode(&cli_conflict_qual).is_err());

        // `--fasta` is allowed in both merge mode (left-alignment) and `--write-gvcfs`.
        let cli_merge_with_fasta = Cli::parse_from([
            "globster",
            "a.g.vcf.gz",
            "-o",
            "out.vcf.gz",
            "--fasta",
            "ref.fa",
        ]);
        assert!(validate_cli_mode(&cli_merge_with_fasta).is_ok());

        // Export-only sample selection flags remain rejected in merge mode.
        let cli_merge_with_samples = Cli::parse_from([
            "globster",
            "a.g.vcf.gz",
            "-o",
            "out.vcf.gz",
            "--samples",
            "S1",
        ]);
        assert!(validate_cli_mode(&cli_merge_with_samples).is_err());

        for extra_flags in [
            vec!["--window-size", "50000"],
            vec!["--id-mode", "none"],
            vec!["--io-mode", "stream"],
            vec!["--read-buffer-kb", "128"],
            vec!["--adaptive-io"],
            vec!["--store-batch-size", "64"],
            vec!["--store-compression-level", "5"],
        ] {
            let mut argv = vec!["globster", "--store", "cohort.glst", "--write-gvcfs", "out_gvcfs"];
            argv.extend_from_slice(&extra_flags);
            let cli_bad = Cli::parse_from(argv);
            assert!(
                validate_cli_mode(&cli_bad).is_err(),
                "expected {extra_flags:?} to be rejected with --write-gvcfs"
            );
        }

        Ok(())
    }
}
