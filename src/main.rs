use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{Context, Result, bail};
use clap::{Parser, ValueEnum};
use globster::genotyper::{ExtraInfoFlags, FilterConfig, VariantIdMode};
use globster::index::TargetRegions;
use globster::ploidy::PloidyConfig;
use globster::writer::{DEFAULT_BGZF_COMPRESSION_LEVEL, OutputIndexFormat};
use globster::{BgzfDecoder, IoConfig, IoMode, MergeConfig, run_merge_pipeline};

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
enum CliBgzfDecoder {
    Libdeflate,
    Sirocco,
}

impl Default for CliBgzfDecoder {
    fn default() -> Self {
        match BgzfDecoder::default() {
            BgzfDecoder::Libdeflate => Self::Libdeflate,
            BgzfDecoder::Sirocco => Self::Sirocco,
        }
    }
}

impl From<CliBgzfDecoder> for BgzfDecoder {
    fn from(dec: CliBgzfDecoder) -> Self {
        match dec {
            CliBgzfDecoder::Libdeflate => BgzfDecoder::Libdeflate,
            CliBgzfDecoder::Sirocco => BgzfDecoder::Sirocco,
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

    /// Output population VCF/BCF file path (`.vcf.gz` / `.bgz` for BGZF-compressed VCF, `.bcf` for BCF2, `.vcf` for uncompressed).
    #[arg(short = 'o', long = "output", value_name = "PATH")]
    output: PathBuf,

    /// Optional existing indexed population VCF/BCF (`.vcf.gz`, `.bgz`, or `.bcf`) for incremental `N+M` cohort updates.
    #[arg(long = "pvcf", visible_alias = "pVCF", value_name = "PATH")]
    pvcf: Option<PathBuf>,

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

    /// Minimum number of single-base homopolymer indel alleles (across ALT and INFO/UNCALLED) of the same 1-bp motif that triggers FILTER=Homopolymer (0 = disabled).
    #[arg(
        long = "max-homopolymer-alleles",
        default_value_t = 2,
        value_name = "N"
    )]
    max_homopolymer_alleles: usize,

    /// Minimum maximum per-allele Phred quality (INFO/AQ) required for PASS (0 = disabled).
    #[arg(long = "min-aq", default_value_t = 0, value_name = "INT")]
    min_aq: u32,

    /// Disable symbolic spanning deletion (`*`) allele emission at sites overlapped by upstream deletions.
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

    /// Write a CSI (`.csi`) index instead of the default Tabix (`.tbi`) index for `.vcf.gz` output.
    #[arg(long = "csi", conflicts_with = "no_index")]
    csi: bool,

    /// Disable on-the-fly `.tbi`/`.csi` index generation for `.vcf.gz` / `.bcf` output.
    #[arg(long = "no-index")]
    no_index: bool,

    /// Number of worker threads for parallel sample ingest, genotyping, and BGZF compression (default: all logical cores).
    #[arg(short = 't', long = "threads", value_name = "N")]
    threads: Option<usize>,

    /// Genomic Macro-Region size in base pairs (default: 30,000,000 bp).
    #[arg(long = "macro-region-size", default_value_t = 30_000_000)]
    macro_region_size: u32,

    /// Genomic Micro-Window size in base pairs (default: 100,000 bp; scales down only if --memory-budget is set).
    #[arg(long = "window-size", value_name = "BP")]
    window_size: Option<u32>,

    /// Maximum SurrealKV in-memory memtable size in MiB per Macro-Region (default: auto, scaled for 12..32 windows/batch by thread count & cohort size; 0 forces SurrealKV).
    #[arg(long = "memtable-mb", value_name = "MIB")]
    memtable_mb: Option<usize>,

    /// Optional total process memory budget (e.g., `64G`, `32GiB`, `16384M`, bare GiB integer, or `auto` for cgroup/host RAM) to cap window, memtable, and ring buffer footprints.
    #[arg(long = "memory-budget", value_name = "SIZE|auto", value_parser = parse_memory_budget)]
    memory_budget: Option<CliMemoryBudget>,

    /// Print detailed per-batch progress (contig coordinates, active windows, phase timings, and running site totals) to stderr.
    #[arg(short = 'v', long = "verbose")]
    verbose: bool,

    /// Input reading strategy: `auto` (stream whole-genome if monotonic, else indexed), `stream`, or `indexed`.
    #[arg(long = "io-mode", value_enum, default_value_t = CliIoMode::Auto)]
    io_mode: CliIoMode,

    /// BGZF input decompression backend (`libdeflate` or `sirocco`).
    #[arg(
        long = "bgzf-decoder",
        value_enum,
        default_value_t = CliBgzfDecoder::default(),
        hide = true
    )]
    bgzf_decoder: CliBgzfDecoder,

    /// Per-sample sequential read buffer size in KiB (default: 2048 KiB in stream mode, scaled down only if --memory-budget is set, or 64 KiB in indexed mode).
    #[arg(long = "read-buffer-kb", value_name = "KIB")]
    read_buffer_kb: Option<usize>,

    /// Enable opt-in adaptive streaming I/O concurrency (starts at `-t` readers and lazily scales up while throughput improves).
    #[arg(long = "adaptive-io")]
    adaptive_io: bool,

    /// Per-sample async read-ahead ring buffer depth in blocks (0 = disabled/synchronous; default: 2 blocks in stream mode, scaled down only if --memory-budget is set).
    #[arg(long = "read-ahead-blocks", value_name = "N")]
    read_ahead_blocks: Option<usize>,

    /// Number of future batches to prefetch on a background I/O thread (0 = inline, 1 = double-buffered).
    #[arg(long = "prefetch-batches", default_value_t = 1, value_name = "N", hide = true)]
    prefetch_batches: usize,

    /// Disable background writer thread offloading for Phase 3 output writing and indexing.
    #[arg(long = "no-async-writer", hide = true)]
    no_async_writer: bool,

    /// BGZF output compression level (0 = uncompressed, 1 = fastest, 4 = fast default, 6 = zlib default, up to 12).
    #[arg(
        long = "compression-level",
        visible_alias = "compress-level",
        default_value_t = DEFAULT_BGZF_COMPRESSION_LEVEL,
        value_name = "LEVEL",
        value_parser = clap::value_parser!(u8).range(0..=12)
    )]
    compression_level: u8,
}

fn collect_input_paths(cli: &Cli) -> Result<Vec<PathBuf>> {
    let mut paths = cli.inputs.clone();
    if let Some(list_path) = &cli.file_list {
        let content = fs::read_to_string(list_path)
            .with_context(|| format!("failed to read --file-list {}", list_path.display()))?;
        for line in content.lines() {
            let trimmed = line.trim();
            if !trimmed.is_empty() && !trimmed.starts_with('#') {
                paths.push(PathBuf::from(trimmed));
            }
        }
    }
    if paths.is_empty() {
        bail!("no input .g.vcf.gz files provided (pass positional GVCF paths or --file-list)");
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
    })
}

#[cfg(target_os = "linux")]
const NO_MEMFD_EXEC_ENV: &str = "GLOBSTER_NO_MEMFD_EXEC";
#[cfg(target_os = "linux")]
const MEMFD_REEXECED_ENV: &str = "GLOBSTER_MEMFD_REEXECED";

#[cfg(any(target_os = "linux", test))]
fn is_network_or_parallel_fs_magic(f_type: u64) -> bool {
    matches!(
        f_type,
        0x0bd0_0bd0 // Lustre (LL_SUPER_MAGIC)
            | 0x6969 // NFS (NFS_SUPER_MAGIC)
            | 0x4750_4653 // GPFS / Spectrum Scale
            | 0x1983_0326 // BeeGFS
            | 0x00c3_6400 // CephFS
            | 0xaad7_aaea // PanFS
    )
}

#[cfg(target_os = "linux")]
fn maybe_reexec_via_memfd() {
    use std::ffi::CString;
    use std::io;
    use std::os::unix::ffi::OsStrExt;
    use std::os::unix::io::{AsRawFd, FromRawFd};

    let disabled = std::env::var(NO_MEMFD_EXEC_ENV)
        .map(|v| !v.is_empty() && v != "0" && !v.eq_ignore_ascii_case("false"))
        .unwrap_or(false);
    if disabled || std::env::var_os(MEMFD_REEXECED_ENV).is_some() {
        return;
    }

    let mut exe_file = match fs::File::open("/proc/self/exe") {
        Ok(f) => f,
        Err(_) => return,
    };

    let mut st: libc::statfs = unsafe { std::mem::zeroed() };
    let rc = unsafe { libc::fstatfs(exe_file.as_raw_fd(), &mut st) };
    if rc != 0 || !is_network_or_parallel_fs_magic(st.f_type as u64) {
        return;
    }

    let raw_rw = unsafe { libc::memfd_create(c"globster".as_ptr(), libc::MFD_CLOEXEC) };
    if raw_rw < 0 {
        return;
    }
    let mut rw_file = unsafe { fs::File::from_raw_fd(raw_rw) };
    if io::copy(&mut exe_file, &mut rw_file).is_err() {
        return;
    }
    drop(exe_file);

    // Reopen read-only via /proc/self/fd before closing rw_file so execveat never sees ETXTBSY.
    let ro_file = match fs::File::open(format!("/proc/self/fd/{}", rw_file.as_raw_fd())) {
        Ok(f) => f,
        Err(_) => return,
    };
    drop(rw_file);

    let mut argv: Vec<CString> = Vec::new();
    for arg in std::env::args_os() {
        match CString::new(arg.as_bytes()) {
            Ok(s) => argv.push(s),
            Err(_) => return,
        }
    }
    if argv.is_empty() {
        return;
    }
    let mut argv_ptrs: Vec<*const libc::c_char> = argv.iter().map(|s| s.as_ptr()).collect();
    argv_ptrs.push(std::ptr::null());

    let mut envp: Vec<CString> = Vec::new();
    for (k, v) in std::env::vars_os() {
        if k == MEMFD_REEXECED_ENV {
            continue;
        }
        let mut kv = Vec::with_capacity(k.as_bytes().len() + 1 + v.as_bytes().len());
        kv.extend_from_slice(k.as_bytes());
        kv.push(b'=');
        kv.extend_from_slice(v.as_bytes());
        match CString::new(kv) {
            Ok(s) => envp.push(s),
            Err(_) => return,
        }
    }
    let marker = format!("{MEMFD_REEXECED_ENV}=1");
    let Ok(marker_c) = CString::new(marker) else {
        return;
    };
    envp.push(marker_c);
    let mut envp_ptrs: Vec<*const libc::c_char> = envp.iter().map(|s| s.as_ptr()).collect();
    envp_ptrs.push(std::ptr::null());

    unsafe {
        libc::syscall(
            libc::SYS_execveat,
            ro_file.as_raw_fd(),
            c"".as_ptr(),
            argv_ptrs.as_ptr(),
            envp_ptrs.as_ptr(),
            libc::AT_EMPTY_PATH,
        );
    }
}

#[cfg(not(target_os = "linux"))]
fn maybe_reexec_via_memfd() {}

fn main() -> Result<()> {
    let cli = Cli::parse();
    maybe_reexec_via_memfd();
    #[cfg(target_os = "linux")]
    if cli.verbose && std::env::var_os(MEMFD_REEXECED_ENV).is_some() {
        eprintln!(
            "[globster] Executing binary from anonymous memfd (avoiding network FS code-page eviction)"
        );
    }

    if let Some(threads) = cli.threads {
        if threads > 0 {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .thread_name(|_| String::from("globster-wrk"))
                .build_global()
                .context("failed to initialize global Rayon thread pool")?;
        }
    }

    let input_gvcfs = collect_input_paths(&cli)?;
    let target_regions = collect_target_regions(&cli)?;
    let ploidy_config = build_ploidy_config(&cli)?;
    let filter_config = build_filter_config(&cli)?;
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
    let num_threads = rayon::current_num_threads().max(1);
    let window_size = cli.window_size.unwrap_or_else(|| {
        globster::auto_window_size_with_budget(input_gvcfs.len(), memory_budget_bytes)
    });
    let max_memtable_mb = cli.memtable_mb.unwrap_or_else(|| {
        globster::auto_memtable_mb_with_budget(
            input_gvcfs.len(),
            window_size,
            num_threads,
            memory_budget_bytes,
        )
    });
    let config = MergeConfig {
        input_gvcfs,
        output_vcf: cli.output.clone(),
        base_pvcf: cli.pvcf.clone(),
        index_format,
        target_regions,
        ploidy_config,
        filter_config,
        macro_region_size: cli.macro_region_size,
        window_size,
        max_memtable_mb,
        memory_budget_bytes,
        verbose: cli.verbose,
        io_config: IoConfig {
            mode: cli.io_mode.into(),
            read_buffer_kb: cli.read_buffer_kb,
            adaptive_io: cli.adaptive_io,
            read_ahead_blocks: cli.read_ahead_blocks,
            prefetch_batches: cli.prefetch_batches,
            async_writer: !cli.no_async_writer,
            compression_level: cli.compression_level,
            output_sync_file_range: false,
            input_fadvise_random: false,
            bgzf_decoder: cli.bgzf_decoder.into(),
        },
    };

    let start = Instant::now();
    let stats = run_merge_pipeline(&config)?;
    let elapsed = start.elapsed();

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
        cli.output.display(),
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
            "-o",
            "out.vcf.gz",
        ]);
        let filter_opts = build_filter_config(&cli_opts)?;
        assert_eq!(filter_opts.min_sample_dp, 12);
        assert_eq!(filter_opts.min_sample_gq, 20);
        assert!(filter_opts.emit_rnc);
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
        assert_eq!(cli_default.bgzf_decoder, CliBgzfDecoder::default());
        assert_eq!(cli_default.read_buffer_kb, None);
        assert!(!cli_default.adaptive_io);
        assert_eq!(cli_default.read_ahead_blocks, None);
        assert_eq!(cli_default.prefetch_batches, 1);
        assert!(!cli_default.no_async_writer);
        assert_eq!(cli_default.compression_level, 4);
        assert_eq!(cli_default.window_size, None);
        assert_eq!(cli_default.memtable_mb, None);
        assert_eq!(cli_default.memory_budget, None);

        let cli_custom = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-o",
            "out.bcf",
            "--window-size",
            "50000",
            "--memtable-mb",
            "0",
            "--io-mode",
            "indexed",
            "--bgzf-decoder",
            "sirocco",
            "--read-buffer-kb",
            "2048",
            "--adaptive-io",
            "--read-ahead-blocks",
            "8",
            "--prefetch-batches",
            "2",
            "--no-async-writer",
            "--compression-level",
            "1",
        ]);
        assert_eq!(cli_custom.io_mode, CliIoMode::Indexed);
        assert_eq!(cli_custom.bgzf_decoder, CliBgzfDecoder::Sirocco);
        assert_eq!(cli_custom.read_buffer_kb, Some(2048));
        assert!(cli_custom.adaptive_io);
        assert_eq!(cli_custom.read_ahead_blocks, Some(8));
        assert_eq!(cli_custom.prefetch_batches, 2);
        assert!(cli_custom.no_async_writer);
        assert_eq!(cli_custom.compression_level, 1);
        assert_eq!(cli_custom.window_size, Some(50_000));
        assert_eq!(cli_custom.memtable_mb, Some(0));

        let cli_alias = Cli::parse_from([
            "globster",
            "/tmp/a.g.vcf.gz",
            "-o",
            "out.bcf",
            "--compress-level",
            "6",
        ]);
        assert_eq!(cli_alias.compression_level, 6);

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
            "13",
        ])
        .is_err());
    }

    #[test]
    fn test_is_network_or_parallel_fs_magic() {
        assert!(is_network_or_parallel_fs_magic(0x0bd0_0bd0)); // Lustre
        assert!(is_network_or_parallel_fs_magic(0x6969)); // NFS
        assert!(is_network_or_parallel_fs_magic(0x4750_4653)); // GPFS
        assert!(is_network_or_parallel_fs_magic(0x1983_0326)); // BeeGFS
        assert!(is_network_or_parallel_fs_magic(0x00c3_6400)); // CephFS
        assert!(is_network_or_parallel_fs_magic(0xaad7_aaea)); // PanFS

        assert!(!is_network_or_parallel_fs_magic(0x0102_1994)); // tmpfs
        assert!(!is_network_or_parallel_fs_magic(0xef53)); // ext4
        assert!(!is_network_or_parallel_fs_magic(0x5846_5342)); // XFS
        assert!(!is_network_or_parallel_fs_magic(0x9123_683e)); // btrfs
        assert!(!is_network_or_parallel_fs_magic(0));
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
}
