use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{Context, Result, bail};
use clap::Parser;
use globster::writer::OutputIndexFormat;
use globster::{MergeConfig, run_merge_pipeline};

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

    /// Output population VCF file path (`.vcf.gz` / `.bgz` for BGZF-compressed, `.vcf` for uncompressed).
    #[arg(short = 'o', long = "output", value_name = "PATH")]
    output: PathBuf,

    /// Write a CSI (`.csi`) index instead of the default Tabix (`.tbi`) index for `.vcf.gz` output.
    #[arg(long = "csi", conflicts_with = "no_index")]
    csi: bool,

    /// Disable on-the-fly `.tbi`/`.csi` index generation for `.vcf.gz` output.
    #[arg(long = "no-index")]
    no_index: bool,

    /// Number of worker threads for parallel sample ingest, genotyping, and BGZF compression (default: all logical cores).
    #[arg(short = 't', long = "threads", value_name = "N")]
    threads: Option<usize>,

    /// Genomic Macro-Region size in base pairs (default: 30,000,000 bp).
    #[arg(long = "macro-region-size", default_value_t = 30_000_000)]
    macro_region_size: u32,

    /// Genomic Micro-Window size in base pairs (default: 100,000 bp).
    #[arg(long = "window-size", default_value_t = 100_000)]
    window_size: u32,

    /// Maximum SurrealKV in-memory memtable size in MiB per Macro-Region (default: 256 MiB).
    #[arg(long = "memtable-mb", default_value_t = 256)]
    memtable_mb: usize,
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

fn main() -> Result<()> {
    let cli = Cli::parse();

    if let Some(threads) = cli.threads {
        if threads > 0 {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build_global()
                .context("failed to initialize global Rayon thread pool")?;
        }
    }

    let input_gvcfs = collect_input_paths(&cli)?;
    let index_format = if cli.no_index {
        OutputIndexFormat::None
    } else if cli.csi {
        OutputIndexFormat::Csi
    } else {
        OutputIndexFormat::Tbi
    };
    let config = MergeConfig {
        input_gvcfs,
        output_vcf: cli.output.clone(),
        index_format,
        macro_region_size: cli.macro_region_size,
        window_size: cli.window_size,
        max_memtable_mb: cli.memtable_mb,
    };

    let start = Instant::now();
    let stats = run_merge_pipeline(&config)?;
    let elapsed = start.elapsed();

    let index_note = match &stats.output_index_path {
        Some(idx) => format!(" (index: {})", idx.display()),
        None => String::new(),
    };
    eprintln!(
        "[globster] Merged {} samples across {} contigs ({} macro-regions, {} variant sites) into {}{} in {:.2}s",
        stats.num_samples,
        stats.num_contigs,
        stats.num_macro_regions,
        stats.total_variant_sites,
        cli.output.display(),
        index_note,
        elapsed.as_secs_f64()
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
        fs::write(&list_path, "# cohort list\n/tmp/a.g.vcf.gz\n\n/tmp/b.g.vcf.gz\n")?;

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
}
