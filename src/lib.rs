pub mod genotyper;
pub mod index;
pub mod parser;
pub mod pl;
pub mod ploidy;
pub mod pvcf;
pub mod schema;
pub mod store;
pub mod unifier;
pub mod writer;

use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Instant;

use anyhow::{Context, Result, anyhow, bail};
use mimalloc::MiMalloc;
use rayon::prelude::*;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

use crate::genotyper::{
    DefaultDeepVariantAggregator, FilterConfig, MergedSiteRecord, genotype_window_with_config,
};
use crate::index::MacroRegion;
use crate::index::{
    ContigInfo, IoCounters, ReadLimiter, RingPrefetcher, SampleDataset, SampleStreamState,
    TargetInterval, TargetRegions, load_cohort_metadata, load_cohort_metadata_with_options,
    overlaps_sorted_intervals, plan_macro_regions_with_targets, read_sample_intervals,
    read_sample_macro_region, read_sample_sub_region_with_options,
};
use crate::ploidy::{ContigPloidyContext, PloidyConfig};
use crate::pvcf::{
    BasePvcfDataset, classify_window_dirty_intervals, read_pvcf_macro_region,
    synthesize_existing_sample_window_buffer, update_clean_sites_with_new_samples,
};
use crate::schema::PackedWindowBuffer;
use crate::store::RegionStore;
use crate::unifier::unify_window_sites_with_carriers;
use crate::writer::{
    CohortVcfWriter, DEFAULT_BGZF_COMPRESSION_LEVEL, EncodedWindowChunk, OutputIndexFormat,
    WriterBatchTiming, adaptive_site_par_chunk_size, bgzf_compression_level,
    encode_indexed_window_records_for_format_with_level, encode_site_slice_indexed_for_format,
    genotype_and_encode_window_for_format_with_level,
};

/// Maximum coordinate supported by the Tabix (`.tbi`) linear/binning index ($2^{29}$ bp).
pub const TABIX_MAX_CONTIG_LEN: u32 = 1 << 29;

/// Input reading strategy for Phase 1 cohort gVCF ingestion.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum IoMode {
    /// Automatically use persistent sequential BGZF streaming for whole-genome passes with
    /// monotonically ordered contigs, and `.tbi`/`.csi` indexed reads otherwise.
    #[default]
    Auto,
    /// Prefer persistent sequential BGZF streaming (falls back to indexed if `-r`/`-R` is set
    /// or samples have non-monotonic contig orders).
    Stream,
    /// Force per-batch `.tbi`/`.csi` indexed reads.
    Indexed,
}

/// Configurable I/O, buffering, concurrency, and pipeline-overlap parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IoConfig {
    /// Input reading strategy (`Auto`, `Stream`, or `Indexed`).
    pub mode: IoMode,
    /// Per-sample sequential read buffer size in KiB (`None` = auto: up to 2048 KiB in stream mode,
    /// scaled within a 1024 MiB cohort budget; 64 KiB in indexed mode).
    pub read_buffer_kb: Option<usize>,
    /// Maximum concurrent in-flight OS read syscalls (`None` = auto: up to `32` in ring stream
    /// mode, up to `16` in non-ring stream mode, unlimited in indexed mode; `Some(0)` = unlimited).
    pub io_concurrency: Option<usize>,
    /// Number of Rayon worker threads reserved for Stage 1 I/O + BGZF decompression when
    /// split pools are active (`None` = share global pool with ring prefetch, or `3/4` of threads otherwise).
    pub io_threads: Option<usize>,
    /// Number of Rayon worker threads reserved for Stage 2 genotyping/encoding when
    /// split pools are active (`None` = share global pool with ring prefetch, or `3/4` of threads otherwise).
    pub compute_threads: Option<usize>,
    /// Per-sample asynchronous read-ahead ring buffer depth in blocks of `read_buffer_kb`
    /// (`None` = auto: up to `4` blocks within a 2048 MiB cohort budget in stream mode; `Some(0)` = disabled).
    pub read_ahead_blocks: Option<usize>,
    /// Number of batches to prefetch concurrently in Stage 1 (`0` = inline/synchronous, `1` = double-buffered).
    pub prefetch_batches: usize,
    /// Whether to offload Phase 3 output writing and indexing onto a background writer thread.
    pub async_writer: bool,
    /// BGZF output compression level (`0` = uncompressed, `1` = fastest, `4` = fast default, `6` = zlib default, up to `12`).
    pub compression_level: u8,
    /// Whether the output writer initiates `sync_file_range(SYNC_FILE_RANGE_WRITE)` every 32 MiB on Linux.
    pub output_sync_file_range: bool,
    /// Whether to advise `POSIX_FADV_RANDOM` on cached streaming input file handles on Linux.
    pub input_fadvise_random: bool,
}

impl Default for IoConfig {
    fn default() -> Self {
        Self {
            mode: IoMode::Auto,
            read_buffer_kb: None,
            io_concurrency: None,
            io_threads: None,
            compute_threads: None,
            read_ahead_blocks: None,
            prefetch_batches: 1,
            async_writer: true,
            compression_level: DEFAULT_BGZF_COMPRESSION_LEVEL,
            output_sync_file_range: false,
            input_fadvise_random: false,
        }
    }
}

/// Configuration for the `GLobster` DeepVariant gVCF-to-pVCF merge pipeline.
#[derive(Debug, Clone)]
pub struct MergeConfig {
    /// Paths to indexed single-sample DeepVariant `.g.vcf.gz` files.
    pub input_gvcfs: Vec<PathBuf>,
    /// Output population VCF path (`.vcf.gz` / `.bgz` for BGZF-compressed, or `.vcf` for plain text).
    pub output_vcf: PathBuf,
    /// Optional path to an existing indexed population VCF/BCF (`.vcf.gz`, `.bgz`, or `.bcf`)
    /// for incremental `N+M` cohort updates.
    pub base_pvcf: Option<PathBuf>,
    /// On-the-fly index format to write alongside `.vcf.gz` output (default: `Tbi`).
    pub index_format: OutputIndexFormat,
    /// Optional target genomic regions (`-r` / `-R`) to restrict merging.
    pub target_regions: Option<TargetRegions>,
    /// Ploidy, sex chromosome (`chrX`/`chrY`), PAR (`PAR1`/`PAR2`), and haploid contig configuration.
    pub ploidy_config: PloidyConfig,
    /// Site-level `FILTER` (`PASS` / `<REASON>`) quality control thresholds.
    pub filter_config: FilterConfig,
    /// Genomic Macro-Region size in base pairs (default: 30,000,000 bp).
    pub macro_region_size: u32,
    /// Genomic Micro-Window size in base pairs (default: 100,000 bp).
    pub window_size: u32,
    /// Maximum `SurrealKV` in-memory `vart` memtable size in MiB per Macro-Region (default: 256 MiB).
    pub max_memtable_mb: usize,
    /// Emit detailed per-batch progress and phase timing updates to `stderr`.
    pub verbose: bool,
    /// I/O reading mode, read-buffer size, read concurrency cap, and pipeline overlap settings.
    pub io_config: IoConfig,
}

impl Default for MergeConfig {
    fn default() -> Self {
        Self {
            input_gvcfs: Vec::new(),
            output_vcf: PathBuf::from("merged.vcf.gz"),
            base_pvcf: None,
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 30_000_000,
            window_size: 100_000,
            max_memtable_mb: 256,
            verbose: false,
            io_config: IoConfig::default(),
        }
    }
}

/// Summary statistics returned upon completing a cohort merge.
#[derive(Debug, Clone, PartialEq)]
pub struct MergeStats {
    pub num_samples: usize,
    pub num_contigs: usize,
    pub num_macro_regions: usize,
    pub total_variant_sites: usize,
    pub output_index_path: Option<PathBuf>,
    pub metadata_load_secs: f64,
    pub ingest_parse_secs: f64,
    pub genotype_encode_secs: f64,
    pub write_index_secs: f64,
    pub total_pread_calls: u64,
    pub total_pread_bytes: u64,
    pub total_seeks: u64,
    pub total_pread_secs: f64,
}

const SUB_REGION_WINDOWS: u32 = 32;
const EST_BYTES_PER_SAMPLE_WINDOW: usize = 256 * 1024;
const AUTO_WINDOW_DEFAULT: u32 = 100_000;

/// Estimates per-sample per-window memory consumption proportionally to `window_size`
/// (with a `256 KiB` baseline at `100_000 bp` and a `16 KiB` floor).
#[inline]
pub fn est_bytes_per_sample_window(window_size: u32) -> usize {
    let scaled = (EST_BYTES_PER_SAMPLE_WINDOW as u64)
        .saturating_mul(window_size.max(1) as u64)
        / u64::from(AUTO_WINDOW_DEFAULT);
    scaled.max(16 * 1024) as usize
}

/// Automatically chooses `--window-size` for large cohorts when the user does not override it:
/// `100_000 bp` (`< 500` samples), `50_000 bp` (`500..1500` samples), `25_000 bp` (`>= 1500` samples).
#[inline]
pub fn auto_window_size_for_cohort(num_samples: usize) -> u32 {
    if num_samples < 500 {
        100_000
    } else if num_samples < 1500 {
        50_000
    } else {
        25_000
    }
}

/// Pure helper computing auto `--memtable-mb` given `num_samples`, `window_size`, and an optional
/// Linux cgroup memory limit in bytes.
#[inline]
pub fn auto_memtable_mb_with_limit(
    num_samples: usize,
    window_size: u32,
    cgroup_limit_bytes: Option<u64>,
) -> usize {
    let two_win_bytes = num_samples
        .max(1)
        .saturating_mul(est_bytes_per_sample_window(window_size))
        .saturating_mul(2);
    let mut mb = if two_win_bytes <= 256 * 1024 * 1024 {
        256
    } else {
        let raw_mb = two_win_bytes.div_ceil(1024 * 1024);
        raw_mb.div_ceil(64).saturating_mul(64).clamp(256, 2048)
    };
    if let Some(limit_bytes) = cgroup_limit_bytes {
        let cap_mb = ((limit_bytes / (1024 * 1024)) as usize / 8).max(64);
        mb = mb.min(cap_mb);
    }
    mb
}

/// Automatically chooses `--memtable-mb` so cohorts of `1,000+` samples stay in-memory instead
/// of silently spilling to SurrealKV, while preserving `256 MiB` for cohorts `<= 500` samples.
#[inline]
pub fn auto_memtable_mb_for_cohort(num_samples: usize, window_size: u32) -> usize {
    #[cfg(target_os = "linux")]
    let limit = read_linux_cgroup_memory_limit_bytes();
    #[cfg(not(target_os = "linux"))]
    let limit = None;
    auto_memtable_mb_with_limit(num_samples, window_size, limit)
}

#[inline]
fn trim_allocator_memory() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    unsafe {
        let _ = libc::malloc_trim(0);
    }
}

#[inline]
fn trim_allocator_memory_startup() {
    unsafe extern "C" {
        fn mi_collect(force: bool);
    }
    rayon::broadcast(|_| unsafe {
        mi_collect(true);
    });
    unsafe {
        mi_collect(true);
    }
    trim_allocator_memory();
}

#[cfg(target_os = "linux")]
fn read_linux_cgroup_memory() -> Option<(u64, Option<u64>)> {
    let cgroup = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    for line in cgroup.lines() {
        if let Some(rel) = line.strip_prefix("0::") {
            let rel = rel.trim();
            let base = if rel.is_empty() || rel == "/" {
                PathBuf::from("/sys/fs/cgroup")
            } else {
                PathBuf::from("/sys/fs/cgroup").join(rel.trim_start_matches('/'))
            };
            for dir in [&base, &PathBuf::from("/sys/fs/cgroup")] {
                if let Some(cur) = std::fs::read_to_string(dir.join("memory.current"))
                    .ok()
                    .and_then(|s| s.trim().parse::<u64>().ok())
                {
                    let peak = std::fs::read_to_string(dir.join("memory.peak"))
                        .ok()
                        .and_then(|s| s.trim().parse::<u64>().ok());
                    return Some((cur, peak));
                }
            }
        }
    }
    for line in cgroup.lines() {
        let mut parts = line.splitn(3, ':');
        let _id = parts.next();
        let controllers = parts.next().unwrap_or("");
        let rel = parts.next().unwrap_or("").trim();
        if controllers.split(',').any(|c| c == "memory") {
            let base = if rel.is_empty() || rel == "/" {
                PathBuf::from("/sys/fs/cgroup/memory")
            } else {
                PathBuf::from("/sys/fs/cgroup/memory").join(rel.trim_start_matches('/'))
            };
            for dir in [&base, &PathBuf::from("/sys/fs/cgroup/memory")] {
                if let Some(cur) = std::fs::read_to_string(dir.join("memory.usage_in_bytes"))
                    .ok()
                    .and_then(|s| s.trim().parse::<u64>().ok())
                {
                    let peak = std::fs::read_to_string(dir.join("memory.max_usage_in_bytes"))
                        .ok()
                        .and_then(|s| s.trim().parse::<u64>().ok());
                    return Some((cur, peak));
                }
            }
        }
    }
    None
}

#[cfg(target_os = "linux")]
fn read_linux_cgroup_memory_limit_bytes() -> Option<u64> {
    const UNLIMITED_SENTINEL: u64 = 1u64 << 60;
    let cgroup = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    for line in cgroup.lines() {
        if let Some(rel) = line.strip_prefix("0::") {
            let rel = rel.trim();
            let base = if rel.is_empty() || rel == "/" {
                PathBuf::from("/sys/fs/cgroup")
            } else {
                PathBuf::from("/sys/fs/cgroup").join(rel.trim_start_matches('/'))
            };
            for dir in [&base, &PathBuf::from("/sys/fs/cgroup")] {
                if let Ok(s) = std::fs::read_to_string(dir.join("memory.max")) {
                    let trimmed = s.trim();
                    if trimmed != "max"
                        && let Ok(v) = trimmed.parse::<u64>()
                        && v < UNLIMITED_SENTINEL
                    {
                        return Some(v);
                    }
                }
            }
        }
    }
    for line in cgroup.lines() {
        let mut parts = line.splitn(3, ':');
        let _id = parts.next();
        let controllers = parts.next().unwrap_or("");
        let rel = parts.next().unwrap_or("").trim();
        if controllers.split(',').any(|c| c == "memory") {
            let base = if rel.is_empty() || rel == "/" {
                PathBuf::from("/sys/fs/cgroup/memory")
            } else {
                PathBuf::from("/sys/fs/cgroup/memory").join(rel.trim_start_matches('/'))
            };
            for dir in [&base, &PathBuf::from("/sys/fs/cgroup/memory")] {
                if let Ok(s) = std::fs::read_to_string(dir.join("memory.limit_in_bytes"))
                    && let Ok(v) = s.trim().parse::<u64>()
                    && v < UNLIMITED_SENTINEL
                {
                    return Some(v);
                }
            }
        }
    }
    None
}

fn format_memory_usage() -> String {
    #[cfg(target_os = "linux")]
    {
        if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
            let mut vm_rss_kb: Option<u64> = None;
            let mut rss_anon_kb: Option<u64> = None;
            let mut vm_hwm_kb: Option<u64> = None;
            for line in status.lines() {
                if let Some(rest) = line.strip_prefix("VmRSS:") {
                    vm_rss_kb = rest
                        .split_whitespace()
                        .next()
                        .and_then(|s| s.parse::<u64>().ok());
                } else if let Some(rest) = line.strip_prefix("RssAnon:") {
                    rss_anon_kb = rest
                        .split_whitespace()
                        .next()
                        .and_then(|s| s.parse::<u64>().ok());
                } else if let Some(rest) = line.strip_prefix("VmHWM:") {
                    vm_hwm_kb = rest
                        .split_whitespace()
                        .next()
                        .and_then(|s| s.parse::<u64>().ok());
                }
                if vm_rss_kb.is_some() && rss_anon_kb.is_some() && vm_hwm_kb.is_some() {
                    break;
                }
            }
            let cg = read_linux_cgroup_memory();
            let mut details = Vec::new();
            if let Some(anon) = rss_anon_kb {
                details.push(format!("anon={:.0}", anon as f64 / 1024.0));
            }
            if let Some(hwm) = vm_hwm_kb {
                details.push(format!("peak={:.0}", hwm as f64 / 1024.0));
            }
            if let Some((cur, peak)) = cg {
                let cur_mib = cur as f64 / (1024.0 * 1024.0);
                if let Some(p) = peak {
                    details.push(format!(
                        "cg={:.0}/{:.0}",
                        cur_mib,
                        p as f64 / (1024.0 * 1024.0)
                    ));
                } else {
                    details.push(format!("cg={:.0}", cur_mib));
                }
            }
            if let Some(rss) = vm_rss_kb {
                if details.is_empty() {
                    return format!(", rss={:.0} MiB", rss as f64 / 1024.0);
                }
                return format!(
                    ", rss={:.0} MiB ({} MiB)",
                    rss as f64 / 1024.0,
                    details.join(", ")
                );
            }
            if !details.is_empty() {
                return format!(", mem=({} MiB)", details.join(", "));
            }
        }
    }

    #[cfg(not(target_os = "linux"))]
    {
        unsafe extern "C" {
            fn mi_process_info(
                elapsed_msecs: *mut usize,
                user_msecs: *mut usize,
                system_msecs: *mut usize,
                current_rss: *mut usize,
                peak_rss: *mut usize,
                current_commit: *mut usize,
                peak_commit: *mut usize,
                page_faults: *mut usize,
            );
        }
        let mut elapsed = 0usize;
        let mut user = 0usize;
        let mut sys = 0usize;
        let mut current_rss = 0usize;
        let mut peak_rss = 0usize;
        let mut current_commit = 0usize;
        let mut peak_commit = 0usize;
        let mut page_faults = 0usize;
        unsafe {
            mi_process_info(
                &mut elapsed,
                &mut user,
                &mut sys,
                &mut current_rss,
                &mut peak_rss,
                &mut current_commit,
                &mut peak_commit,
                &mut page_faults,
            );
        }
        if current_rss > 0 && peak_rss > 0 {
            return format!(
                ", rss={:.0} MiB (peak={:.0} MiB)",
                current_rss as f64 / (1024.0 * 1024.0),
                peak_rss as f64 / (1024.0 * 1024.0)
            );
        }
        if peak_rss > 0 {
            return format!(", peak={:.0} MiB", peak_rss as f64 / (1024.0 * 1024.0));
        }
    }

    #[cfg(unix)]
    {
        let mut usage: libc::rusage = unsafe { std::mem::zeroed() };
        if unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut usage) } == 0 {
            #[cfg(target_os = "macos")]
            let peak_mib = (usage.ru_maxrss as f64) / (1024.0 * 1024.0);
            #[cfg(not(target_os = "macos"))]
            let peak_mib = (usage.ru_maxrss as f64) / 1024.0;
            return format!(", peak={:.0} MiB", peak_mib);
        }
    }

    String::new()
}

struct MemLogCache {
    last_refresh: Option<Instant>,
    cached: String,
}

impl MemLogCache {
    fn new() -> Self {
        Self {
            last_refresh: None,
            cached: String::new(),
        }
    }

    fn get(&mut self, force: bool) -> &str {
        let should_refresh = force
            || self
                .last_refresh
                .is_none_or(|t| t.elapsed() >= std::time::Duration::from_secs(1));
        if should_refresh {
            self.cached = format_memory_usage();
            self.last_refresh = Some(Instant::now());
        }
        &self.cached
    }
}

fn describe_batch_regions(batch_regions: &[MacroRegion]) -> String {
    let Some(first) = batch_regions.first() else {
        return "(empty)".to_string();
    };
    let last = batch_regions.last().unwrap();
    let total_windows: usize = batch_regions
        .iter()
        .map(|r| {
            let (sw, ew) = r.window_id_range();
            (ew - sw + 1) as usize
        })
        .sum();
    if batch_regions.len() == 1 || batch_regions.iter().all(|r| r.contig_id == first.contig_id) {
        format!(
            "{}:{}-{} ({} windows)",
            first.contig_name, first.start, last.end, total_windows
        )
    } else {
        let mut contig_count = 0usize;
        let mut prev_contig = None;
        for r in batch_regions {
            if prev_contig != Some(r.contig_id) {
                contig_count += 1;
                prev_contig = Some(r.contig_id);
            }
        }
        format!(
            "{}..{} ({} contigs, {} windows)",
            first.contig_name, last.contig_name, contig_count, total_windows
        )
    }
}

struct WindowSlot {
    batch_contig_idx: usize,
    contig_id: u16,
    contig_name: String,
    win_id: u32,
    win_start: u32,
    win_end: u32,
    win_targets: Option<Vec<TargetInterval>>,
    overlaps_targets: bool,
}

struct IngestTask<'a> {
    sample: &'a SampleDataset,
    sample_idx: usize,
    contig_id: u16,
    contig_name: &'a str,
    window_size: u32,
    sub_start: u32,
    sub_end: u32,
    target_intervals: Option<&'a [TargetInterval]>,
    region_slot_base: usize,
    region_start_win: u32,
}

fn split_regions_for_batch_budget(
    macro_regions: &[MacroRegion],
    max_batch_windows: usize,
) -> Vec<MacroRegion> {
    let mut coalesced: Vec<MacroRegion> = Vec::with_capacity(macro_regions.len());
    for region in macro_regions {
        if let Some(prev) = coalesced.last_mut()
            && prev.contig_id == region.contig_id
            && prev.window_size == region.window_size
            && prev.end.saturating_add(1) == region.start
            && prev.target_intervals.is_some() == region.target_intervals.is_some()
        {
            prev.end = region.end;
            if let (Some(prev_ivs), Some(next_ivs)) =
                (&mut prev.target_intervals, &region.target_intervals)
            {
                for iv in next_ivs {
                    if let Some(last) = prev_ivs.last_mut()
                        && last.end.saturating_add(1) >= iv.start
                    {
                        last.end = last.end.max(iv.end);
                    } else {
                        prev_ivs.push(*iv);
                    }
                }
            }
        } else {
            coalesced.push(region.clone());
        }
    }

    let step_windows = max_batch_windows.max(1) as u32;
    let mut out = Vec::with_capacity(coalesced.len());
    for region in coalesced {
        let (start_win, end_win) = region.window_id_range();
        let num_win = end_win - start_win + 1;
        if num_win <= step_windows {
            out.push(region);
            continue;
        }
        let mut cur_win = start_win;
        while cur_win <= end_win {
            let chunk_end_win = cur_win.saturating_add(step_windows - 1).min(end_win);
            let (sub_start, _) = region.window_bounds(cur_win);
            let (_, sub_end) = region.window_bounds(chunk_end_win);
            let sub_targets = region.target_intervals.as_ref().map(|ivs| {
                ivs.iter()
                    .filter(|iv| iv.overlaps(sub_start, sub_end))
                    .map(|iv| TargetInterval {
                        start: iv.start.max(sub_start),
                        end: iv.end.min(sub_end),
                    })
                    .collect::<Vec<_>>()
            });
            if sub_targets.as_ref().is_none_or(|ivs| !ivs.is_empty()) {
                out.push(MacroRegion {
                    contig_id: region.contig_id,
                    contig_name: region.contig_name.clone(),
                    start: sub_start,
                    end: sub_end,
                    window_size: region.window_size,
                    target_intervals: sub_targets,
                });
            }
            if chunk_end_win == end_win {
                break;
            }
            cur_win = chunk_end_win + 1;
        }
    }
    out
}

fn build_macro_batches<'a>(
    macro_regions: &'a [MacroRegion],
    max_batch_windows: usize,
) -> Vec<&'a [MacroRegion]> {
    let mut batches = Vec::new();
    let mut start_idx = 0usize;
    let mut cur_windows = 0usize;

    for (i, region) in macro_regions.iter().enumerate() {
        let (sw, ew) = region.window_id_range();
        let r_windows = (ew - sw + 1) as usize;
        if cur_windows > 0 && cur_windows + r_windows > max_batch_windows {
            batches.push(&macro_regions[start_idx..i]);
            start_idx = i;
            cur_windows = 0;
        }
        cur_windows += r_windows;
    }
    if start_idx < macro_regions.len() {
        batches.push(&macro_regions[start_idx..]);
    }
    batches
}

fn build_batch_slots_and_tasks<'a>(
    batch_regions: &'a [MacroRegion],
    samples: &'a [SampleDataset],
    sample_names: &[String],
    ploidy_config: &PloidyConfig,
    split_large_regions: bool,
) -> (
    Vec<WindowSlot>,
    Vec<ContigPloidyContext>,
    Vec<IngestTask<'a>>,
) {
    let mut slots = Vec::new();
    let mut ploidy_contexts = Vec::new();
    let mut tasks = Vec::new();
    let mut last_contig_id: Option<u16> = None;

    for region in batch_regions {
        let batch_contig_idx = if last_contig_id == Some(region.contig_id) {
            ploidy_contexts.len() - 1
        } else {
            last_contig_id = Some(region.contig_id);
            ploidy_contexts.push(ContigPloidyContext::new(
                &region.contig_name,
                sample_names,
                ploidy_config,
            ));
            ploidy_contexts.len() - 1
        };

        let (start_win, end_win) = region.window_id_range();
        let region_slot_base = slots.len();

        for win_id in start_win..=end_win {
            let (win_start, win_end) = region.window_bounds(win_id);
            let overlaps_targets = region.window_overlaps_targets(win_id);
            let win_targets = if overlaps_targets {
                region.window_target_intervals(win_id)
            } else {
                None
            };
            slots.push(WindowSlot {
                batch_contig_idx,
                contig_id: region.contig_id,
                contig_name: region.contig_name.clone(),
                win_id,
                win_start,
                win_end,
                win_targets,
                overlaps_targets,
            });
        }

        let num_win = end_win - start_win + 1;
        let step = if split_large_regions && num_win > SUB_REGION_WINDOWS {
            SUB_REGION_WINDOWS
        } else {
            num_win
        };

        let mut chunk_start_win = start_win;
        while chunk_start_win <= end_win {
            let chunk_end_win = chunk_start_win.saturating_add(step - 1).min(end_win);
            let (sub_start, _) = region.window_bounds(chunk_start_win);
            let (_, sub_end) = region.window_bounds(chunk_end_win);

            let chunk_overlaps = region
                .target_intervals
                .as_ref()
                .is_none_or(|ivs| ivs.iter().any(|iv| iv.overlaps(sub_start, sub_end)));
            if chunk_overlaps {
                for (sample_idx, sample) in samples.iter().enumerate() {
                    tasks.push(IngestTask {
                        sample,
                        sample_idx,
                        contig_id: region.contig_id,
                        contig_name: &region.contig_name,
                        window_size: region.window_size,
                        sub_start,
                        sub_end,
                        target_intervals: region.target_intervals.as_deref(),
                        region_slot_base,
                        region_start_win: start_win,
                    });
                }
            }
            if chunk_end_win == end_win {
                break;
            }
            chunk_start_win = chunk_end_win + 1;
        }
    }

    (slots, ploidy_contexts, tasks)
}

struct BatchRegionPlan<'a> {
    region_slot_base: usize,
    region_start_win: u32,
    contig_name: &'a str,
    target_rank: usize,
    start: u32,
    end: u32,
    window_size: u32,
}

struct BatchIngestStats {
    ingest_wall_secs: f64,
    counters: IoCounters,
    task_total_ns_sum: u64,
    task_p50_ms: f64,
    task_p95_ms: f64,
    task_max_ms: f64,
    slowest_sample_name: String,
    slowest_sample_stall_ms: f64,
    slowest_sample_pread_ms: f64,
    transpose_ms: f64,
}

struct IngestedBatch {
    batch_idx: usize,
    batch_desc: String,
    num_tasks: usize,
    slots: Vec<WindowSlot>,
    ploidy_contexts: Vec<ContigPloidyContext>,
    slot_has_variants: Vec<bool>,
    table: Vec<Vec<PackedWindowBuffer>>,
    stats: BatchIngestStats,
}

struct WriteBatch {
    contig_names: Vec<String>,
    chunks: Vec<(usize, EncodedWindowChunk)>,
}

const ASYNC_WRITER_QUEUE_DEPTH: usize = 8;
const WAVEFRONT_BATCH_QUEUE_DEPTH: usize = 2;

struct WindowSemState {
    in_flight: usize,
    max_in_flight: usize,
    aborted: bool,
}

struct WindowSemaphore {
    state: Mutex<WindowSemState>,
    cv: Condvar,
}

struct WindowPermit {
    sem: Arc<WindowSemaphore>,
}

impl WindowSemaphore {
    fn new(max_in_flight: usize) -> Self {
        Self {
            state: Mutex::new(WindowSemState {
                in_flight: 0,
                max_in_flight: max_in_flight.max(1),
                aborted: false,
            }),
            cv: Condvar::new(),
        }
    }

    fn acquire_or_abort(sem: &Arc<Self>) -> Option<WindowPermit> {
        let mut st = sem.state.lock().unwrap();
        while st.in_flight >= st.max_in_flight && !st.aborted {
            st = sem.cv.wait(st).unwrap();
        }
        if st.aborted {
            return None;
        }
        st.in_flight += 1;
        Some(WindowPermit {
            sem: Arc::clone(sem),
        })
    }

    fn abort(&self) {
        let mut st = self.state.lock().unwrap();
        st.aborted = true;
        self.cv.notify_all();
    }

    fn wait_idle(&self) {
        let mut st = self.state.lock().unwrap();
        while st.in_flight > 0 {
            st = self.cv.wait(st).unwrap();
        }
    }
}

impl Drop for WindowPermit {
    fn drop(&mut self) {
        let mut st = self.sem.state.lock().unwrap();
        st.in_flight = st.in_flight.saturating_sub(1);
        self.sem.cv.notify_all();
    }
}

struct CompletedWindowSlot {
    slot_idx: usize,
    site_count: usize,
    chunks: Vec<(usize, EncodedWindowChunk)>,
    unify_us: u64,
}

struct InflightBatch {
    batch_idx: usize,
    batch_desc: String,
    num_tasks: usize,
    num_slots: usize,
    active_windows: usize,
    contig_names: Vec<String>,
    stats: BatchIngestStats,
    ingest_wait_secs: f64,
    dispatch_start: Instant,
    done_rx: std::sync::mpsc::Receiver<Result<CompletedWindowSlot>>,
}

#[derive(Default)]
struct WriterTimingAtomics {
    idx_us: AtomicU64,
    write_us: AtomicU64,
    reclaim_us: AtomicU64,
    queued: AtomicUsize,
}

impl WriterTimingAtomics {
    #[inline]
    fn store(&self, timing: WriterBatchTiming) {
        self.idx_us.store(timing.idx_us, Ordering::Relaxed);
        self.write_us.store(timing.write_us, Ordering::Relaxed);
        self.reclaim_us.store(timing.reclaim_us, Ordering::Relaxed);
    }

    #[inline]
    fn load(&self) -> WriterBatchTiming {
        WriterBatchTiming {
            idx_us: self.idx_us.load(Ordering::Relaxed),
            write_us: self.write_us.load(Ordering::Relaxed),
            reclaim_us: self.reclaim_us.load(Ordering::Relaxed),
        }
    }

    #[inline]
    fn inc_queued(&self) {
        self.queued.fetch_add(1, Ordering::AcqRel);
    }

    #[inline]
    fn dec_queued(&self) {
        self.queued.fetch_sub(1, Ordering::AcqRel);
    }

    #[inline]
    fn queued_len(&self) -> usize {
        self.queued
            .load(Ordering::Relaxed)
            .min(ASYNC_WRITER_QUEUE_DEPTH)
    }
}

enum BatchWriter<'a, 'scope> {
    Sync {
        writer: &'a mut CohortVcfWriter,
        total_secs: f64,
    },
    Async {
        tx: std::sync::mpsc::SyncSender<WriteBatch>,
        handle: std::thread::ScopedJoinHandle<'scope, Result<f64>>,
        last_timing: &'a WriterTimingAtomics,
    },
}

impl<'a, 'scope> BatchWriter<'a, 'scope> {
    fn send_or_write(&mut self, batch: WriteBatch) -> Result<(bool, f64, usize, WriterBatchTiming)> {
        match self {
            BatchWriter::Sync { writer, total_secs } => {
                let t_w = Instant::now();
                let mut timing = WriterBatchTiming::default();
                for (slot_idx, chunk) in batch.chunks {
                    let t = writer.write_encoded_window_timed(&batch.contig_names[slot_idx], &chunk)?;
                    timing.idx_us += t.idx_us;
                    timing.write_us += t.write_us;
                    timing.reclaim_us += t.reclaim_us;
                }
                let secs = t_w.elapsed().as_secs_f64();
                *total_secs += secs;
                Ok((true, secs, 0, timing))
            }
            BatchWriter::Async {
                tx, last_timing, ..
            } => {
                last_timing.inc_queued();
                let t_wait = Instant::now();
                if tx.send(batch).is_err() {
                    last_timing.dec_queued();
                    return Ok((false, 0.0, 0, WriterBatchTiming::default()));
                }
                let wait_secs = t_wait.elapsed().as_secs_f64();
                let q = last_timing.queued_len();
                Ok((true, wait_secs, q, last_timing.load()))
            }
        }
    }

    fn finish(self) -> Result<f64> {
        match self {
            BatchWriter::Sync { total_secs, .. } => Ok(total_secs),
            BatchWriter::Async { tx, handle, .. } => {
                drop(tx);
                handle.join().expect("background writer thread panicked")
            }
        }
    }
}

type RegionWindowChunk = (usize, u32, Vec<(u32, PackedWindowBuffer)>);

struct IngestTaskOutput {
    sample_idx: usize,
    task_ns: u64,
    counters: IoCounters,
    region_chunks: Vec<RegionWindowChunk>,
}

fn format_ingest_diagnostics(stats: &BatchIngestStats) -> String {
    let mib = stats.counters.pread_bytes as f64 / (1024.0 * 1024.0);
    let mib_s = if stats.ingest_wall_secs > 0.0 {
        mib / stats.ingest_wall_secs
    } else {
        0.0
    };
    let io_wait_pct = if stats.task_total_ns_sum > 0 {
        (stats.counters.io_stall_ns as f64) * 100.0 / (stats.task_total_ns_sum as f64)
    } else {
        0.0
    };
    let pread_avg_ms = if stats.counters.pread_calls > 0 {
        (stats.counters.pread_ns as f64) / (stats.counters.pread_calls as f64) / 1e6
    } else {
        0.0
    };
    format!(
        "io: {:.1} MiB ({} reads, {} seeks, {:.0} MiB/s, pread_avg={:.1}ms, io_wait={:.0}%, wait={:.0}ms), tasks p50={:.1}ms p95={:.1}ms max={:.1}ms ({} stall={:.1}ms pread={:.1}ms), transpose={:.1}ms",
        mib,
        stats.counters.pread_calls,
        stats.counters.seeks,
        mib_s,
        pread_avg_ms,
        io_wait_pct,
        stats.counters.wait_ns as f64 / 1e6,
        stats.task_p50_ms,
        stats.task_p95_ms,
        stats.task_max_ms,
        stats.slowest_sample_name,
        stats.slowest_sample_stall_ms,
        stats.slowest_sample_pread_ms,
        stats.transpose_ms,
    )
}

fn build_batch_slots_and_region_plans<'a>(
    batch_regions: &'a [MacroRegion],
    sample_names: &[String],
    ploidy_config: &PloidyConfig,
) -> (
    Vec<WindowSlot>,
    Vec<ContigPloidyContext>,
    Vec<BatchRegionPlan<'a>>,
) {
    let mut slots = Vec::new();
    let mut ploidy_contexts = Vec::new();
    let mut region_plans = Vec::with_capacity(batch_regions.len());
    let mut last_contig_id: Option<u16> = None;

    for region in batch_regions {
        let batch_contig_idx = if last_contig_id == Some(region.contig_id) {
            ploidy_contexts.len() - 1
        } else {
            last_contig_id = Some(region.contig_id);
            ploidy_contexts.push(ContigPloidyContext::new(
                &region.contig_name,
                sample_names,
                ploidy_config,
            ));
            ploidy_contexts.len() - 1
        };

        let (start_win, end_win) = region.window_id_range();
        let region_slot_base = slots.len();

        for win_id in start_win..=end_win {
            let (win_start, win_end) = region.window_bounds(win_id);
            let overlaps_targets = region.window_overlaps_targets(win_id);
            let win_targets = if overlaps_targets {
                region.window_target_intervals(win_id)
            } else {
                None
            };
            slots.push(WindowSlot {
                batch_contig_idx,
                contig_id: region.contig_id,
                contig_name: region.contig_name.clone(),
                win_id,
                win_start,
                win_end,
                win_targets,
                overlaps_targets,
            });
        }

        region_plans.push(BatchRegionPlan {
            region_slot_base,
            region_start_win: start_win,
            contig_name: &region.contig_name,
            target_rank: region.contig_id as usize,
            start: region.start,
            end: region.end,
            window_size: region.window_size,
        });
    }

    (slots, ploidy_contexts, region_plans)
}

#[allow(clippy::too_many_arguments)]
fn assemble_ingested_batch(
    batch_idx: usize,
    batch_desc: String,
    num_tasks: usize,
    t_ingest: Instant,
    slots: Vec<WindowSlot>,
    ploidy_contexts: Vec<ContigPloidyContext>,
    samples: &[SampleDataset],
    task_outputs: Vec<IngestTaskOutput>,
) -> IngestedBatch {
    let num_slots = slots.len();
    let num_samples = samples.len();
    let mut total_counters = IoCounters::default();
    let mut task_total_ns_sum = 0u64;
    let mut durations_ns = Vec::with_capacity(task_outputs.len());
    let mut slowest_sample_idx = 0usize;
    let mut slowest_task_ns = 0u64;
    let mut slowest_stall_ns = 0u64;
    let mut slowest_pread_ns = 0u64;

    let t_transpose = Instant::now();
    let mut slot_has_variants = vec![false; num_slots];
    let mut table: Vec<Vec<PackedWindowBuffer>> = (0..num_slots)
        .map(|_| vec![PackedWindowBuffer::new(); num_samples])
        .collect();

    for out in task_outputs {
        total_counters.add_assign(out.counters);
        task_total_ns_sum += out.task_ns;
        durations_ns.push(out.task_ns);
        if out.task_ns >= slowest_task_ns {
            slowest_task_ns = out.task_ns;
            slowest_sample_idx = out.sample_idx;
            slowest_stall_ns = out.counters.io_stall_ns;
            slowest_pread_ns = out.counters.pread_ns;
        }
        for (region_slot_base, region_start_win, sparse) in out.region_chunks {
            for (win_id, buf) in sparse {
                let slot_idx = region_slot_base + (win_id - region_start_win) as usize;
                if !buf.variants.is_empty() {
                    slot_has_variants[slot_idx] = true;
                }
                table[slot_idx][out.sample_idx] = buf;
            }
        }
    }
    let transpose_ms = t_transpose.elapsed().as_secs_f64() * 1000.0;
    let ingest_wall_secs = t_ingest.elapsed().as_secs_f64();

    let (
        task_p50_ms,
        task_p95_ms,
        task_max_ms,
        slowest_sample_name,
        slowest_sample_stall_ms,
        slowest_sample_pread_ms,
    ) = if durations_ns.is_empty() {
        (0.0, 0.0, 0.0, String::from("-"), 0.0, 0.0)
    } else {
        durations_ns.sort_unstable();
        let n = durations_ns.len();
        let p50 = durations_ns[n / 2] as f64 / 1e6;
        let p95 = durations_ns[(n - 1) * 95 / 100] as f64 / 1e6;
        let max_ms = durations_ns[n - 1] as f64 / 1e6;
        (
            p50,
            p95,
            max_ms,
            samples[slowest_sample_idx].sample_name.clone(),
            slowest_stall_ns as f64 / 1e6,
            slowest_pread_ns as f64 / 1e6,
        )
    };

    IngestedBatch {
        batch_idx,
        batch_desc,
        num_tasks,
        slots,
        ploidy_contexts,
        slot_has_variants,
        table,
        stats: BatchIngestStats {
            ingest_wall_secs,
            counters: total_counters,
            task_total_ns_sum,
            task_p50_ms,
            task_p95_ms,
            task_max_ms,
            slowest_sample_name,
            slowest_sample_stall_ms,
            slowest_sample_pread_ms,
            transpose_ms,
        },
    }
}

const INGEST_LOW_BUF_THRESHOLD: usize = 512 * 1024;

/// Orders `(sample_idx, item)` so `Vec::pop()` dispatches low-buffer I/O-needy samples first
/// (smallest `buffered_bytes` at the tail), followed by highest EWMA CPU stragglers first.
#[inline]
fn sort_streams_for_ingest<T>(
    items: &mut [(usize, T)],
    buffered_bytes_fn: impl Fn(&T) -> usize,
    sample_ewma_ns: Option<&[u64]>,
) {
    items.sort_unstable_by_key(|(sample_idx, item)| {
        let buf = buffered_bytes_fn(item);
        let is_low_buf = buf < INGEST_LOW_BUF_THRESHOLD;
        let ewma = sample_ewma_ns
            .and_then(|s| s.get(*sample_idx).copied())
            .unwrap_or(0);
        (
            is_low_buf,
            if is_low_buf {
                std::cmp::Reverse(buf)
            } else {
                std::cmp::Reverse(0)
            },
            if is_low_buf { 0 } else { ewma },
            std::cmp::Reverse(*sample_idx),
        )
    });
}

#[allow(clippy::too_many_arguments)]
fn ingest_batch_in_memory<'a>(
    batch_idx: usize,
    batch_regions: &[MacroRegion],
    samples: &'a [SampleDataset],
    sample_names: &[String],
    contig_ranks: &HashMap<&[u8], usize>,
    ploidy_config: &PloidyConfig,
    split_large_regions: bool,
    buf_cap: usize,
    limiter: Option<&'a ReadLimiter>,
    sample_streams: Option<&mut Vec<(usize, SampleStreamState<'a>)>>,
    sample_ewma_ns: Option<&mut [u64]>,
    io_pool: Option<&rayon::ThreadPool>,
) -> Result<Option<IngestedBatch>> {
    let t_ingest = Instant::now();
    let batch_desc = describe_batch_regions(batch_regions);

    if let Some(streams) = sample_streams {
        let (slots, ploidy_contexts, region_plans) =
            build_batch_slots_and_region_plans(batch_regions, sample_names, ploidy_config);
        if slots.is_empty() {
            return Ok(None);
        }
        let num_tasks = streams.len();
        sort_streams_for_ingest(
            streams,
            |s| s.buffered_bytes(),
            sample_ewma_ns.as_deref(),
        );
        let queue = Mutex::new(std::mem::take(streams));
        let aborted = AtomicBool::new(false);

        let run_tasks = || -> Result<Vec<((usize, SampleStreamState<'a>), IngestTaskOutput)>> {
            let results = (0..num_tasks)
                .into_par_iter()
                .with_max_len(1)
                .map(|_| -> Result<Option<((usize, SampleStreamState<'a>), IngestTaskOutput)>> {
                    if aborted.load(Ordering::Relaxed) {
                        return Ok(None);
                    }
                    let next = queue.lock().unwrap().pop();
                    let Some((sample_idx, mut stream)) = next else {
                        return Ok(None);
                    };
                    let res = (|| -> Result<IngestTaskOutput> {
                        let t_task = Instant::now();
                        let mut sample_counters = IoCounters::default();
                        let mut region_chunks = Vec::with_capacity(region_plans.len());
                        let sample_name = &samples[sample_idx].sample_name;
                        for rp in &region_plans {
                            let (sparse, c) = stream.read_region(
                                rp.contig_name,
                                rp.target_rank,
                                contig_ranks,
                                rp.start,
                                rp.end,
                                rp.window_size,
                            )?;
                            sample_counters.add_assign(c);
                            for (_, buf) in &sparse {
                                ploidy_config.validate_sample_window(
                                    rp.contig_name,
                                    sample_name,
                                    buf,
                                )?;
                            }
                            if !sparse.is_empty() {
                                region_chunks.push((
                                    rp.region_slot_base,
                                    rp.region_start_win,
                                    sparse,
                                ));
                            }
                        }
                        Ok(IngestTaskOutput {
                            sample_idx,
                            task_ns: t_task.elapsed().as_nanos() as u64,
                            counters: sample_counters,
                            region_chunks,
                        })
                    })();
                    match res {
                        Ok(out) => Ok(Some(((sample_idx, stream), out))),
                        Err(e) => {
                            aborted.store(true, Ordering::Relaxed);
                            Err(e)
                        }
                    }
                })
                .collect::<Result<Vec<_>>>()?;
            Ok(results.into_iter().flatten().collect())
        };
        let completed = match io_pool {
            Some(pool) => pool.install(run_tasks)?,
            None => run_tasks()?,
        };

        let slot_count = slots.len().max(1) as u64;
        if let Some(ewma) = sample_ewma_ns {
            for (_, out) in &completed {
                if let Some(slot) = ewma.get_mut(out.sample_idx) {
                    let per_win = (out.task_ns / slot_count).max(1);
                    *slot = if *slot == 0 {
                        per_win
                    } else {
                        (*slot * 3 + per_win) / 4
                    };
                }
            }
        }

        let mut task_outputs = Vec::with_capacity(completed.len());
        streams.reserve(completed.len());
        for (stream_entry, out) in completed {
            streams.push(stream_entry);
            task_outputs.push(out);
        }

        return Ok(Some(assemble_ingested_batch(
            batch_idx,
            batch_desc,
            num_tasks,
            t_ingest,
            slots,
            ploidy_contexts,
            samples,
            task_outputs,
        )));
    }

    let (slots, ploidy_contexts, tasks) = build_batch_slots_and_tasks(
        batch_regions,
        samples,
        sample_names,
        ploidy_config,
        split_large_regions,
    );
    if slots.is_empty() {
        return Ok(None);
    }
    let num_tasks = tasks.len();
    let run_indexed = || {
        tasks
            .into_par_iter()
            .map(|task| -> Result<IngestTaskOutput> {
                let t_task = Instant::now();
                let (sparse, counters) = read_sample_sub_region_with_options(
                    task.sample,
                    task.contig_name,
                    task.sub_start,
                    task.sub_end,
                    task.window_size,
                    task.target_intervals,
                    buf_cap,
                    limiter,
                )?;
                for (_, buf) in &sparse {
                    ploidy_config.validate_sample_window(
                        task.contig_name,
                        &task.sample.sample_name,
                        buf,
                    )?;
                }
                let region_chunks = if sparse.is_empty() {
                    Vec::new()
                } else {
                    vec![(task.region_slot_base, task.region_start_win, sparse)]
                };
                Ok(IngestTaskOutput {
                    sample_idx: task.sample_idx,
                    task_ns: t_task.elapsed().as_nanos() as u64,
                    counters,
                    region_chunks,
                })
            })
            .collect::<Result<Vec<_>>>()
    };
    let task_outputs = match io_pool {
        Some(pool) => pool.install(run_indexed)?,
        None => run_indexed()?,
    };

    Ok(Some(assemble_ingested_batch(
        batch_idx,
        batch_desc,
        num_tasks,
        t_ingest,
        slots,
        ploidy_contexts,
        samples,
        task_outputs,
    )))
}

#[derive(Default)]
struct PipelineAccumulators {
    total_variant_sites: usize,
    ingest_parse_secs: f64,
    genotype_encode_secs: f64,
    total_counters: IoCounters,
    completed_windows: usize,
}

/// Executes the end-to-end `GLobster` parallel Macro-Region gVCF merge pipeline.
pub fn run_merge_pipeline(config: &MergeConfig) -> Result<MergeStats> {
    if let Some(pvcf_path) = &config.base_pvcf {
        return run_pvcf_update_pipeline(config, pvcf_path);
    }
    let _ = bgzf_compression_level(config.io_config.compression_level)?;
    let pipeline_start = Instant::now();
    let t_meta = Instant::now();
    if config.verbose {
        eprintln!(
            "[globster] Loading metadata and indexes for {} input gVCF(s) ({} threads)...",
            config.input_gvcfs.len(),
            rayon::current_num_threads()
        );
    }
    let wants_stream = config.target_regions.is_none() && config.io_config.mode != IoMode::Indexed;
    let (cohort, use_stream, stream_fallback_reason) = if wants_stream {
        let meta = load_cohort_metadata_with_options(&config.input_gvcfs, false)?;
        if meta.is_monotonically_ordered() {
            trim_allocator_memory_startup();
            (meta, true, None)
        } else {
            let full_meta = load_cohort_metadata(&config.input_gvcfs)?;
            (
                full_meta,
                false,
                Some("samples have non-monotonic contig order; falling back to indexed mode"),
            )
        }
    } else {
        (load_cohort_metadata(&config.input_gvcfs)?, false, None)
    };

    let active_contigs = cohort.active_contigs();
    let macro_regions = plan_macro_regions_with_targets(
        &active_contigs,
        config.macro_region_size,
        config.window_size,
        config.target_regions.as_ref(),
    );
    let metadata_load_secs = t_meta.elapsed().as_secs_f64();

    let sample_names: Vec<String> = cohort
        .samples
        .iter()
        .map(|s| s.sample_name.clone())
        .collect();

    // Automatically upgrade Tbi -> Csi if any contig exceeds Tabix's 2^29 bp limit
    let effective_index_format = if config.index_format == OutputIndexFormat::Tbi
        && cohort
            .contigs
            .iter()
            .any(|c| c.length.unwrap_or(0) > TABIX_MAX_CONTIG_LEN)
    {
        OutputIndexFormat::Csi
    } else {
        config.index_format
    };

    let mut vcf_writer = CohortVcfWriter::create_with_options(
        &config.output_vcf,
        &cohort.contigs,
        &sample_names,
        effective_index_format,
        config.io_config.compression_level,
    )?;
    vcf_writer.set_output_sync_file_range(config.io_config.output_sync_file_range);
    let output_format = vcf_writer.output_format();
    let aggregator = DefaultDeepVariantAggregator;

    let mut acc = PipelineAccumulators::default();
    let mut write_index_secs = 0.0f64;

    let memtable_bytes = config.max_memtable_mb.max(16) * 1024 * 1024;
    let raw_max_windows = (config.macro_region_size / config.window_size.max(1)).max(1) as usize;
    let num_samples = cohort.samples.len();
    let est_win_bytes = est_bytes_per_sample_window(config.window_size);
    let max_batch_windows = if config.max_memtable_mb > 0 {
        let per_win_bytes = num_samples.max(1).saturating_mul(est_win_bytes);
        (memtable_bytes / per_win_bytes).clamp(1, raw_max_windows)
    } else {
        raw_max_windows
    };
    let exec_regions = split_regions_for_batch_budget(&macro_regions, max_batch_windows);
    let batches = build_macro_batches(&exec_regions, max_batch_windows);
    let total_batches = batches.len();
    let total_planned_windows: usize = exec_regions
        .iter()
        .map(|r| {
            let (sw, ew) = r.window_id_range();
            (ew - sw + 1) as usize
        })
        .sum();

    let all_in_memory = config.max_memtable_mb > 0
        && batches.iter().all(|batch_regions| {
            let num_slots: usize = batch_regions
                .iter()
                .map(|r| {
                    let (sw, ew) = r.window_id_range();
                    (ew - sw + 1) as usize
                })
                .sum();
            num_samples
                .saturating_mul(num_slots)
                .saturating_mul(est_win_bytes)
                <= memtable_bytes
        });

    if config.max_memtable_mb > 0 && !all_in_memory {
        let min_mb = num_samples
            .max(1)
            .saturating_mul(est_win_bytes)
            .div_ceil(1024 * 1024)
            .max(16);
        eprintln!(
            "[globster] Notice: estimated 1-window footprint ({min_mb} MiB for {num_samples} samples at --window-size {}) exceeds --memtable-mb {}; falling back to SurrealKV spill-to-disk (raise --memtable-mb >= {min_mb} or lower --window-size to stay in memory)",
            config.window_size, config.max_memtable_mb
        );
    }

    let num_threads = rayon::current_num_threads().max(1);
    let buf_cap = if let Some(kb) = config.io_config.read_buffer_kb {
        kb.max(4) * 1024
    } else if use_stream {
        let per_sample_budget =
            (1024 * 1024 * 1024 / num_samples.max(1)).clamp(64 * 1024, 2 * 1024 * 1024);
        (per_sample_budget / (64 * 1024)).max(1) * (64 * 1024)
    } else {
        64 * 1024
    };
    let has_cached_fds = cohort.samples.iter().any(|s| s.file.is_some());
    let read_ahead_blocks = if use_stream && has_cached_fds {
        match config.io_config.read_ahead_blocks {
            Some(n) => n,
            None => (2048 * 1024 * 1024 / num_samples.max(1) / buf_cap).clamp(1, 4),
        }
    } else {
        0
    };
    let use_ring = read_ahead_blocks > 0;

    let use_prefetch = all_in_memory && config.io_config.prefetch_batches > 0;
    let use_separate_pools = use_prefetch
        && num_threads >= 2
        && (config.io_config.io_threads.is_some()
            || config.io_config.compute_threads.is_some()
            || !use_ring);
    let (io_threads, compute_threads, io_pool, compute_pool) = if use_separate_pools {
        let io_t = config
            .io_config
            .io_threads
            .map(|n| n.clamp(1, num_threads))
            .unwrap_or_else(|| (num_threads * 3 / 4).clamp(1, num_threads));
        let compute_t = config
            .io_config
            .compute_threads
            .map(|n| n.clamp(1, num_threads))
            .unwrap_or_else(|| (num_threads * 3 / 4).clamp(1, num_threads));
        let io_p = rayon::ThreadPoolBuilder::new()
            .num_threads(io_t)
            .thread_name(|i| format!("globster-io-{i}"))
            .build()
            .context("failed to build Stage 1 I/O Rayon thread pool")?;
        let compute_p = rayon::ThreadPoolBuilder::new()
            .num_threads(compute_t)
            .thread_name(|i| format!("globster-cmp-{i}"))
            .build()
            .context("failed to build Stage 2 compute Rayon thread pool")?;
        (io_t, compute_t, Some(io_p), Some(compute_p))
    } else {
        (num_threads, num_threads, None, None)
    };

    if use_stream && config.io_config.input_fadvise_random {
        crate::index::advise_samples_random(&cohort.samples);
    }

    let (ring_prefetcher, reader_threads, limiter) = if use_ring {
        let r_threads = match config.io_config.io_concurrency {
            Some(0) => num_threads,
            Some(n) => n,
            None => num_threads.min(32),
        }
        .min(num_samples)
        .max(1);
        let ring = RingPrefetcher::new(&cohort.samples, buf_cap, read_ahead_blocks, r_threads)?;
        let lim = if config.io_config.io_concurrency == Some(0) {
            None
        } else {
            Some(ReadLimiter::new(r_threads))
        };
        (Some(ring), Some(r_threads), lim)
    } else {
        let lim = match config.io_config.io_concurrency {
            Some(0) => None,
            Some(n) => Some(ReadLimiter::new(n)),
            None => {
                if use_stream {
                    Some(ReadLimiter::new(io_threads.min(16)))
                } else {
                    None
                }
            }
        };
        (None, None, lim)
    };

    if config.verbose {
        let cached_fds = cohort.samples.iter().filter(|s| s.file.is_some()).count();
        if let Some(reason) = stream_fallback_reason {
            eprintln!("[globster] Notice: {reason}");
        }
        eprintln!(
            "[globster] Loaded {} samples ({}/{} open file handles cached) and {}/{} active contigs in {:.2}s{}",
            num_samples,
            cached_fds,
            num_samples,
            active_contigs.len(),
            cohort.contigs.len(),
            metadata_load_secs,
            format_memory_usage()
        );
        let lim_desc = match (reader_threads, &limiter, config.io_config.io_concurrency) {
            (Some(r), _, _) => format!("{r}"),
            (None, Some(_), Some(n)) => format!("{n}"),
            (None, Some(_), None) => format!("{}", io_threads.min(16)),
            (None, None, _) => String::from("unlimited"),
        };
        let ring_desc = if use_ring {
            format!("{read_ahead_blocks}x{}KiB", buf_cap / 1024)
        } else {
            String::from("off")
        };
        let pool_desc = if io_pool.is_some() {
            format!(" (io_threads={io_threads}, compute_threads={compute_threads})")
        } else if use_prefetch {
            format!(" (shared_pool={num_threads})")
        } else {
            String::new()
        };
        let mut extra_flags = String::new();
        if config.io_config.output_sync_file_range {
            extra_flags.push_str(", out_sfr=on");
        }
        if config.io_config.input_fadvise_random {
            extra_flags.push_str(", in_fadv=random");
        }
        eprintln!(
            "[globster] Planned {} batch(es) across {} macro-region(s) (max {} windows/batch, window={} bp, memtable={} MiB) | io_mode={}, buf={} KiB, io_concurrency={}, ring={}, prefetch={}{}, async_writer={}, zlevel={}{}",
            total_batches,
            macro_regions.len(),
            max_batch_windows,
            config.window_size,
            config.max_memtable_mb,
            if use_stream { "stream" } else { "indexed" },
            buf_cap / 1024,
            lim_desc,
            ring_desc,
            config.io_config.prefetch_batches,
            pool_desc,
            config.io_config.async_writer,
            config.io_config.compression_level,
            extra_flags,
        );
    }

    let split_large_regions = num_samples < io_threads * 4;
    let contig_ranks: HashMap<&[u8], usize> = cohort
        .contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.as_bytes(), i))
        .collect();

    let last_writer_timing = WriterTimingAtomics::default();
    let last_writer_timing_ref = &last_writer_timing;

    let loop_writer_secs = std::thread::scope(|scope| -> Result<f64> {
        let mut batch_writer = if config.io_config.async_writer {
            let writer_ref = &mut vcf_writer;
            let (tx, rx) = std::sync::mpsc::sync_channel::<WriteBatch>(ASYNC_WRITER_QUEUE_DEPTH);
            let handle = std::thread::Builder::new()
                .name(String::from("globster-wr"))
                .spawn_scoped(scope, move || -> Result<f64> {
                    let mut total_secs = 0.0f64;
                    while let Ok(batch) = rx.recv() {
                        last_writer_timing_ref.dec_queued();
                        let t_write = Instant::now();
                        let mut timing = WriterBatchTiming::default();
                        for (slot_idx, chunk) in batch.chunks {
                            let t = writer_ref.write_encoded_window_timed(
                                &batch.contig_names[slot_idx],
                                &chunk,
                            )?;
                            timing.idx_us += t.idx_us;
                            timing.write_us += t.write_us;
                            timing.reclaim_us += t.reclaim_us;
                        }
                        let elapsed = t_write.elapsed();
                        last_writer_timing_ref.store(timing);
                        total_secs += elapsed.as_secs_f64();
                    }
                    Ok(total_secs)
                })
                .context("failed spawning background writer thread")?;
            BatchWriter::Async {
                tx,
                handle,
                last_timing: last_writer_timing_ref,
            }
        } else {
            BatchWriter::Sync {
                writer: &mut vcf_writer,
                total_secs: 0.0,
            }
        };

        let mut mem_log = MemLogCache::new();
        let process_in_memory_batch = |ingested: IngestedBatch,
                                       ingest_wait_secs: f64,
                                       batch_writer: &mut BatchWriter<'_, '_>,
                                       acc: &mut PipelineAccumulators,
                                       mem_log: &mut MemLogCache|
         -> Result<bool> {
            let IngestedBatch {
                batch_idx,
                batch_desc,
                num_tasks,
                slots,
                ploidy_contexts,
                slot_has_variants,
                table,
                stats: ingest_stats,
            } = ingested;

            let num_slots = slots.len();
            acc.ingest_parse_secs += ingest_stats.ingest_wall_secs;
            acc.total_counters.add_assign(ingest_stats.counters);
            let pct_before = if total_planned_windows > 0 {
                (acc.completed_windows as f64) * 100.0 / (total_planned_windows as f64)
            } else {
                0.0
            };

            if config.verbose {
                let active_windows = (0..num_slots)
                    .filter(|&i| slot_has_variants[i] && slots[i].overlaps_targets)
                    .count();
                let wait_note = if config.io_config.prefetch_batches > 0 {
                    format!(", wait={:.2}s", ingest_wait_secs)
                } else {
                    String::new()
                };
                eprintln!(
                    "[globster] [batch {}/{} | {:.1}% | +{:.1}s] Ingested {} ({} tasks) in {:.2}s{} ({}/{} active) | {}{}; genotyping & encoding...",
                    batch_idx + 1,
                    total_batches,
                    pct_before,
                    pipeline_start.elapsed().as_secs_f64(),
                    batch_desc,
                    num_tasks,
                    ingest_stats.ingest_wall_secs,
                    wait_note,
                    active_windows,
                    num_slots,
                    format_ingest_diagnostics(&ingest_stats),
                    mem_log.get(false),
                );
            }

            // Phase 2: Fused per-window parallel Micro-Window unification, genotyping, VCF/BCF2 & BGZF encoding
            struct Phase2Output {
                per_slot: Vec<Vec<(usize, EncodedWindowChunk)>>,
                unify_max_ms: f64,
                total_slices: usize,
            }
            let t_geno = Instant::now();
            let run_phase2 = || -> Result<Phase2Output> {
                let unify_max_us = AtomicU64::new(0);
                let unify_sum_us = AtomicU64::new(0);
                let per_slot: Vec<Vec<(usize, EncodedWindowChunk)>> = table
                    .into_par_iter()
                    .with_max_len(1)
                    .enumerate()
                    .map(
                        |(slot_idx, sample_windows)| -> Result<Vec<(usize, EncodedWindowChunk)>> {
                            let slot = &slots[slot_idx];
                            if !slot_has_variants[slot_idx] || !slot.overlaps_targets {
                                return Ok(Vec::new());
                            }
                            let t_unify = Instant::now();
                            let unified = unify_window_sites_with_carriers(
                                &sample_windows,
                                slot.win_start,
                                slot.win_end,
                                slot.win_targets.as_deref(),
                                Some(&ploidy_contexts[slot.batch_contig_idx]),
                                config.filter_config.spanning_deletions,
                            );
                            let u_us = t_unify.elapsed().as_micros() as u64;
                            unify_max_us.fetch_max(u_us, Ordering::Relaxed);
                            unify_sum_us.fetch_add(u_us, Ordering::Relaxed);
                            let total_sites = unified.sites.len();
                            if total_sites == 0 {
                                return Ok(Vec::new());
                            }
                            let chunk_size = adaptive_site_par_chunk_size(sample_windows.len());
                            let num_chunks = total_sites.div_ceil(chunk_size);
                            if num_chunks == 1 {
                                return Ok(vec![encode_site_slice_indexed_for_format(
                                    slot.contig_id,
                                    &slot.contig_name,
                                    &sample_windows,
                                    &unified,
                                    0,
                                    total_sites,
                                    slot.win_end,
                                    Some(&ploidy_contexts[slot.batch_contig_idx]),
                                    &config.filter_config,
                                    &aggregator,
                                    output_format,
                                    config.io_config.compression_level,
                                )?]);
                            }
                            (0..num_chunks)
                                .into_par_iter()
                                .with_max_len(1)
                                .map(|chunk_idx| {
                                    let start = chunk_idx * chunk_size;
                                    let end = (start + chunk_size).min(total_sites);
                                    encode_site_slice_indexed_for_format(
                                        slot.contig_id,
                                        &slot.contig_name,
                                        &sample_windows,
                                        &unified,
                                        start,
                                        end,
                                        slot.win_end,
                                        Some(&ploidy_contexts[slot.batch_contig_idx]),
                                        &config.filter_config,
                                        &aggregator,
                                        output_format,
                                        config.io_config.compression_level,
                                    )
                                })
                                .collect::<Result<Vec<_>>>()
                        },
                    )
                    .collect::<Result<Vec<_>>>()?;

                let total_slices = per_slot.iter().map(Vec::len).sum();
                let _ = unify_sum_us.load(Ordering::Relaxed);
                Ok(Phase2Output {
                    per_slot,
                    unify_max_ms: unify_max_us.load(Ordering::Relaxed) as f64 / 1000.0,
                    total_slices,
                })
            };
            let Phase2Output {
                per_slot,
                unify_max_ms,
                total_slices,
            } = match compute_pool.as_ref() {
                Some(pool) => pool.install(run_phase2)?,
                None => run_phase2()?,
            };

            let batch_geno_secs = t_geno.elapsed().as_secs_f64();
            acc.genotype_encode_secs += batch_geno_secs;

            // Phase 3: Hand off encoded chunks to writer
            let mut batch_sites = 0usize;
            let mut chunks = Vec::with_capacity(total_slices);
            for (slot_idx, slot_chunks) in per_slot.into_iter().enumerate() {
                for (site_count, chunk) in slot_chunks {
                    batch_sites += site_count;
                    acc.total_variant_sites += site_count;
                    if !chunk.bytes.is_empty() {
                        chunks.push((slot_idx, chunk));
                    }
                }
            }
            let contig_names: Vec<String> = slots.into_iter().map(|s| s.contig_name).collect();
            drop(ploidy_contexts);

            let (writer_ok, write_wait_secs, writer_q, last_writer_timing) =
                batch_writer.send_or_write(WriteBatch {
                    contig_names,
                    chunks,
                })?;
            if !writer_ok {
                return Ok(false);
            }

            acc.completed_windows += num_slots;

            if config.verbose {
                let pct_after = if total_planned_windows > 0 {
                    (acc.completed_windows as f64) * 100.0 / (total_planned_windows as f64)
                } else {
                    100.0
                };
                eprintln!(
                    "[globster] [batch {}/{} | {:.1}% | +{:.1}s] Completed {}: geno={:.2}s (unify_max={:.0}ms, slices={}), write_wait={:.2}s (q={}/{}, prev_writer={:.1}ms (idx={:.1} write={:.1} reclaim={:.1})) | +{} sites (total: {} sites){}",
                    batch_idx + 1,
                    total_batches,
                    pct_after,
                    pipeline_start.elapsed().as_secs_f64(),
                    batch_desc,
                    batch_geno_secs,
                    unify_max_ms,
                    total_slices,
                    write_wait_secs,
                    writer_q,
                    ASYNC_WRITER_QUEUE_DEPTH,
                    last_writer_timing.total_us() as f64 / 1000.0,
                    last_writer_timing.idx_us as f64 / 1000.0,
                    last_writer_timing.write_us as f64 / 1000.0,
                    last_writer_timing.reclaim_us as f64 / 1000.0,
                    batch_sites,
                    acc.total_variant_sites,
                    mem_log.get(batch_idx + 1 == total_batches),
                );
            }
            Ok(true)
        };

        let ring_ref = ring_prefetcher.as_ref();

        if use_prefetch {
            let (tx_ingest, rx_ingest) =
                std::sync::mpsc::sync_channel::<IngestedBatch>(config.io_config.prefetch_batches);
            let batches_ref = &batches;
            let samples_ref = &cohort.samples;
            let sample_names_ref = &sample_names;
            let contig_ranks_ref = &contig_ranks;
            let ploidy_ref = &config.ploidy_config;
            let limiter_ref = limiter.as_ref();
            let io_pool_ref = io_pool.as_ref();

            let ingest_handle = std::thread::Builder::new()
                .name(String::from("globster-ing"))
                .spawn_scoped(scope, move || -> Result<()> {
                let mut sample_ewma_ns = vec![0u64; samples_ref.len()];
                let mut streams = if use_stream {
                    Some(
                        samples_ref
                            .iter()
                            .enumerate()
                            .map(|(i, s)| {
                                (
                                    i,
                                    SampleStreamState::new_with_ring(
                                        s,
                                        i,
                                        buf_cap,
                                        limiter_ref,
                                        ring_ref,
                                    ),
                                )
                            })
                            .collect::<Vec<_>>(),
                    )
                } else {
                    None
                };

                for (batch_idx, batch_regions) in batches_ref.iter().enumerate() {
                    if let Some(ingested) = ingest_batch_in_memory(
                        batch_idx,
                        batch_regions,
                        samples_ref,
                        sample_names_ref,
                        contig_ranks_ref,
                        ploidy_ref,
                        split_large_regions,
                        buf_cap,
                        limiter_ref,
                        streams.as_mut(),
                        Some(&mut sample_ewma_ns),
                        io_pool_ref,
                    )? && tx_ingest.send(ingested).is_err()
                    {
                        break;
                    }
                }
                Ok(())
                })
                .context("failed spawning background ingest thread")?;

            let mut loop_res: Result<()> = Ok(());
            if num_threads >= 2 {
                let wavefront_live_windows =
                    (max_batch_windows + (max_batch_windows / 2).max(1)).max(2);
                let window_sem = Arc::new(WindowSemaphore::new(wavefront_live_windows));
                let abort_flag = Arc::new(AtomicBool::new(false));
                let (collector_tx, collector_rx) =
                    std::sync::mpsc::sync_channel::<InflightBatch>(WAVEFRONT_BATCH_QUEUE_DEPTH);

                let window_sem_p2 = Arc::clone(&window_sem);
                let abort_flag_p2 = Arc::clone(&abort_flag);
                let compute_pool_ref = compute_pool.as_ref();
                let filter_config_val = config.filter_config;
                let compression_level_val = config.io_config.compression_level;

                let p2_handle = std::thread::Builder::new()
                    .name(String::from("globster-p2"))
                    .spawn_scoped(scope, move || -> Result<()> {
                        loop {
                            let t_wait = Instant::now();
                            let Ok(ingested) = rx_ingest.recv() else {
                                break;
                            };
                            if abort_flag_p2.load(Ordering::Relaxed) {
                                break;
                            }
                            let ingest_wait_secs = t_wait.elapsed().as_secs_f64();
                            let IngestedBatch {
                                batch_idx,
                                batch_desc,
                                num_tasks,
                                slots,
                                ploidy_contexts,
                                slot_has_variants,
                                table,
                                stats,
                            } = ingested;

                            let num_slots = slots.len();
                            let active_windows = (0..num_slots)
                                .filter(|&i| slot_has_variants[i] && slots[i].overlaps_targets)
                                .count();
                            let contig_names: Vec<String> =
                                slots.iter().map(|s| s.contig_name.clone()).collect();
                            let ploidy_arc = Arc::new(ploidy_contexts);
                            let (done_tx, done_rx) =
                                std::sync::mpsc::channel::<Result<CompletedWindowSlot>>();

                            let dispatch_start = Instant::now();
                            if collector_tx
                                .send(InflightBatch {
                                    batch_idx,
                                    batch_desc,
                                    num_tasks,
                                    num_slots,
                                    active_windows,
                                    contig_names,
                                    stats,
                                    ingest_wait_secs,
                                    dispatch_start,
                                    done_rx,
                                })
                                .is_err()
                            {
                                window_sem_p2.abort();
                                break;
                            }

                            let mut aborted_mid_batch = false;
                            for (slot_idx, (slot, sample_windows)) in
                                slots.into_iter().zip(table).enumerate()
                            {
                                if !slot_has_variants[slot_idx] || !slot.overlaps_targets {
                                    drop(sample_windows);
                                    let _ = done_tx.send(Ok(CompletedWindowSlot {
                                        slot_idx,
                                        site_count: 0,
                                        chunks: Vec::new(),
                                        unify_us: 0,
                                    }));
                                    continue;
                                }
                                if abort_flag_p2.load(Ordering::Relaxed) {
                                    aborted_mid_batch = true;
                                    break;
                                }
                                let Some(permit) = WindowSemaphore::acquire_or_abort(&window_sem_p2)
                                else {
                                    aborted_mid_batch = true;
                                    break;
                                };

                                let slot_tx = done_tx.clone();
                                let ploidy_slot = Arc::clone(&ploidy_arc);
                                let abort_slot = Arc::clone(&abort_flag_p2);
                                let work = move || {
                                    let _permit = permit;
                                    if abort_slot.load(Ordering::Relaxed) {
                                        return;
                                    }
                                    let res = (|| -> Result<CompletedWindowSlot> {
                                        let t_unify = Instant::now();
                                        let unified = unify_window_sites_with_carriers(
                                            &sample_windows,
                                            slot.win_start,
                                            slot.win_end,
                                            slot.win_targets.as_deref(),
                                            Some(&ploidy_slot[slot.batch_contig_idx]),
                                            filter_config_val.spanning_deletions,
                                        );
                                        let unify_us = t_unify.elapsed().as_micros() as u64;
                                        let total_sites = unified.sites.len();
                                        if total_sites == 0 {
                                            drop(sample_windows);
                                            drop(unified);
                                            return Ok(CompletedWindowSlot {
                                                slot_idx,
                                                site_count: 0,
                                                chunks: Vec::new(),
                                                unify_us,
                                            });
                                        }
                                        let chunk_size =
                                            adaptive_site_par_chunk_size(sample_windows.len());
                                        let num_chunks = total_sites.div_ceil(chunk_size);
                                        let raw_slices: Vec<(usize, EncodedWindowChunk)> =
                                            if num_chunks == 1 {
                                                vec![encode_site_slice_indexed_for_format(
                                                    slot.contig_id,
                                                    &slot.contig_name,
                                                    &sample_windows,
                                                    &unified,
                                                    0,
                                                    total_sites,
                                                    slot.win_end,
                                                    Some(&ploidy_slot[slot.batch_contig_idx]),
                                                    &filter_config_val,
                                                    &aggregator,
                                                    output_format,
                                                    compression_level_val,
                                                )?]
                                            } else {
                                                (0..num_chunks)
                                                    .into_par_iter()
                                                    .with_max_len(1)
                                                    .map(|chunk_idx| {
                                                        let start = chunk_idx * chunk_size;
                                                        let end =
                                                            (start + chunk_size).min(total_sites);
                                                        encode_site_slice_indexed_for_format(
                                                            slot.contig_id,
                                                            &slot.contig_name,
                                                            &sample_windows,
                                                            &unified,
                                                            start,
                                                            end,
                                                            slot.win_end,
                                                            Some(
                                                                &ploidy_slot[slot.batch_contig_idx],
                                                            ),
                                                            &filter_config_val,
                                                            &aggregator,
                                                            output_format,
                                                            compression_level_val,
                                                        )
                                                    })
                                                    .collect::<Result<Vec<_>>>()?
                                            };
                                        drop(sample_windows);
                                        drop(unified);
                                        let mut site_count = 0usize;
                                        let mut chunks = Vec::with_capacity(raw_slices.len());
                                        for (sc, chunk) in raw_slices {
                                            site_count += sc;
                                            if !chunk.bytes.is_empty() {
                                                chunks.push((slot_idx, chunk));
                                            }
                                        }
                                        Ok(CompletedWindowSlot {
                                            slot_idx,
                                            site_count,
                                            chunks,
                                            unify_us,
                                        })
                                    })();
                                    let _ = slot_tx.send(res);
                                };

                                match compute_pool_ref {
                                    Some(pool) => pool.spawn(work),
                                    None => rayon::spawn(work),
                                }
                            }
                            drop(done_tx);
                            if aborted_mid_batch {
                                break;
                            }
                        }
                        drop(rx_ingest);
                        window_sem_p2.wait_idle();
                        Ok(())
                    })
                    .context("failed spawning Phase 2 wavefront dispatcher thread")?;

                while let Ok(batch) = collector_rx.recv() {
                    let InflightBatch {
                        batch_idx,
                        batch_desc,
                        num_tasks,
                        num_slots,
                        active_windows,
                        contig_names,
                        stats: ingest_stats,
                        ingest_wait_secs,
                        dispatch_start,
                        done_rx,
                    } = batch;

                    acc.ingest_parse_secs += ingest_stats.ingest_wall_secs;
                    acc.total_counters.add_assign(ingest_stats.counters);
                    let pct_before = if total_planned_windows > 0 {
                        (acc.completed_windows as f64) * 100.0 / (total_planned_windows as f64)
                    } else {
                        0.0
                    };

                    if config.verbose {
                        let wait_note = format!(", wait={:.2}s", ingest_wait_secs);
                        eprintln!(
                            "[globster] [batch {}/{} | {:.1}% | +{:.1}s] Ingested {} ({} tasks) in {:.2}s{} ({}/{} active) | {}{}; genotyping & encoding...",
                            batch_idx + 1,
                            total_batches,
                            pct_before,
                            pipeline_start.elapsed().as_secs_f64(),
                            batch_desc,
                            num_tasks,
                            ingest_stats.ingest_wall_secs,
                            wait_note,
                            active_windows,
                            num_slots,
                            format_ingest_diagnostics(&ingest_stats),
                            mem_log.get(false),
                        );
                    }

                    let mut per_slot: Vec<Option<Vec<(usize, EncodedWindowChunk)>>> =
                        vec![None; num_slots];
                    let mut unify_max_us = 0u64;
                    let mut total_slices = 0usize;
                    let mut batch_sites = 0usize;
                    let mut received = 0usize;
                    while received < num_slots {
                        match done_rx.recv() {
                            Ok(Ok(done)) => {
                                unify_max_us = unify_max_us.max(done.unify_us);
                                total_slices += done.chunks.len();
                                batch_sites += done.site_count;
                                per_slot[done.slot_idx] = Some(done.chunks);
                                received += 1;
                            }
                            Ok(Err(e)) => {
                                loop_res = Err(e);
                                break;
                            }
                            Err(_) => {
                                loop_res = Err(anyhow!(
                                    "Phase 2 worker exited before completing batch {}",
                                    batch_idx + 1
                                ));
                                break;
                            }
                        }
                    }
                    if loop_res.is_err() {
                        abort_flag.store(true, Ordering::Relaxed);
                        window_sem.abort();
                        break;
                    }

                    let batch_geno_secs = dispatch_start.elapsed().as_secs_f64();
                    let unify_max_ms = unify_max_us as f64 / 1000.0;
                    acc.genotype_encode_secs += batch_geno_secs;
                    acc.total_variant_sites += batch_sites;

                    let mut chunks = Vec::with_capacity(total_slices);
                    for slot_chunks in per_slot.into_iter().flatten() {
                        chunks.extend(slot_chunks);
                    }

                    match batch_writer.send_or_write(WriteBatch {
                        contig_names,
                        chunks,
                    }) {
                        Ok((true, write_wait_secs, writer_q, last_writer_timing)) => {
                            acc.completed_windows += num_slots;

                            if config.verbose {
                                let pct_after = if total_planned_windows > 0 {
                                    (acc.completed_windows as f64) * 100.0
                                        / (total_planned_windows as f64)
                                } else {
                                    100.0
                                };
                                eprintln!(
                                    "[globster] [batch {}/{} | {:.1}% | +{:.1}s] Completed {}: geno={:.2}s (unify_max={:.0}ms, slices={}), write_wait={:.2}s (q={}/{}, prev_writer={:.1}ms (idx={:.1} write={:.1} reclaim={:.1})) | +{} sites (total: {} sites){}",
                                    batch_idx + 1,
                                    total_batches,
                                    pct_after,
                                    pipeline_start.elapsed().as_secs_f64(),
                                    batch_desc,
                                    batch_geno_secs,
                                    unify_max_ms,
                                    total_slices,
                                    write_wait_secs,
                                    writer_q,
                                    ASYNC_WRITER_QUEUE_DEPTH,
                                    last_writer_timing.total_us() as f64 / 1000.0,
                                    last_writer_timing.idx_us as f64 / 1000.0,
                                    last_writer_timing.write_us as f64 / 1000.0,
                                    last_writer_timing.reclaim_us as f64 / 1000.0,
                                    batch_sites,
                                    acc.total_variant_sites,
                                    mem_log.get(batch_idx + 1 == total_batches),
                                );
                            }
                        }
                        Ok((false, _, _, _)) => {
                            abort_flag.store(true, Ordering::Relaxed);
                            window_sem.abort();
                            break;
                        }
                        Err(e) => {
                            loop_res = Err(e);
                            abort_flag.store(true, Ordering::Relaxed);
                            window_sem.abort();
                            break;
                        }
                    }
                }

                drop(collector_rx);
                let p2_res = p2_handle
                    .join()
                    .expect("Phase 2 wavefront dispatcher thread panicked");
                let writer_res = batch_writer.finish();
                let ingest_res = ingest_handle
                    .join()
                    .expect("background ingest thread panicked");
                let writer_secs = writer_res?;
                loop_res?;
                p2_res?;
                ingest_res?;
                Ok(writer_secs)
            } else {
                loop {
                    let t_wait = Instant::now();
                    let Ok(ingested) = rx_ingest.recv() else {
                        break;
                    };
                    let ingest_wait_secs = t_wait.elapsed().as_secs_f64();
                    match process_in_memory_batch(
                        ingested,
                        ingest_wait_secs,
                        &mut batch_writer,
                        &mut acc,
                        &mut mem_log,
                    ) {
                        Ok(true) => {}
                        Ok(false) => break,
                        Err(e) => {
                            loop_res = Err(e);
                            break;
                        }
                    }
                }
                drop(rx_ingest);
                let writer_res = batch_writer.finish();
                let ingest_res = ingest_handle
                    .join()
                    .expect("background ingest thread panicked");
                let writer_secs = writer_res?;
                loop_res?;
                ingest_res?;
                Ok(writer_secs)
            }
        } else {
            let mut sample_ewma_ns = vec![0u64; cohort.samples.len()];
            let mut streams = if use_stream {
                Some(
                    cohort
                        .samples
                        .iter()
                        .enumerate()
                        .map(|(i, s)| {
                            (
                                i,
                                SampleStreamState::new_with_ring(
                                    s,
                                    i,
                                    buf_cap,
                                    limiter.as_ref(),
                                    ring_ref,
                                ),
                            )
                        })
                        .collect::<Vec<_>>(),
                )
            } else {
                None
            };
            let mut fallback_store: Option<RegionStore> = None;
            let mut loop_res: Result<()> = Ok(());

            for (batch_idx, batch_regions) in batches.iter().enumerate() {
                let batch_regions = *batch_regions;
                let num_slots_est: usize = batch_regions
                    .iter()
                    .map(|r| {
                        let (sw, ew) = r.window_id_range();
                        (ew - sw + 1) as usize
                    })
                    .sum();
                if num_slots_est == 0 {
                    continue;
                }
                let estimated_batch_bytes = num_samples
                    .saturating_mul(num_slots_est)
                    .saturating_mul(est_win_bytes);
                let use_in_memory =
                    config.max_memtable_mb > 0 && estimated_batch_bytes <= memtable_bytes;

                if use_in_memory {
                    match ingest_batch_in_memory(
                        batch_idx,
                        batch_regions,
                        &cohort.samples,
                        &sample_names,
                        &contig_ranks,
                        &config.ploidy_config,
                        split_large_regions,
                        buf_cap,
                        limiter.as_ref(),
                        streams.as_mut(),
                        Some(&mut sample_ewma_ns),
                        io_pool.as_ref(),
                    ) {
                        Ok(Some(ingested)) => {
                            match process_in_memory_batch(
                                ingested,
                                0.0,
                                &mut batch_writer,
                                &mut acc,
                                &mut mem_log,
                            ) {
                                Ok(true) => {}
                                Ok(false) => break,
                                Err(e) => {
                                    loop_res = Err(e);
                                    break;
                                }
                            }
                        }
                        Ok(None) => {}
                        Err(e) => {
                            loop_res = Err(e);
                            break;
                        }
                    }
                } else {
                    let step: Result<bool> = (|| {
                        let t_ingest = Instant::now();
                        if fallback_store.is_none() {
                            fallback_store = Some(RegionStore::new_ephemeral(memtable_bytes)?);
                        }
                        let store = fallback_store.as_ref().unwrap();
                        let batch_desc = describe_batch_regions(batch_regions);
                        let pct_before = if total_planned_windows > 0 {
                            (acc.completed_windows as f64) * 100.0 / (total_planned_windows as f64)
                        } else {
                            0.0
                        };

                        let (slots, ploidy_contexts, batch_counters, num_tasks, slot_has_variants) =
                            if let Some(s) = streams.as_mut() {
                                let (slots, ploidy_contexts, region_plans) =
                                    build_batch_slots_and_region_plans(
                                        batch_regions,
                                        &sample_names,
                                        &config.ploidy_config,
                                    );
                                let num_slots = slots.len();
                                if num_slots == 0 {
                                    return Ok(true);
                                }
                                let slot_has_variants: Vec<AtomicBool> =
                                    (0..num_slots).map(|_| AtomicBool::new(false)).collect();
                                let num_tasks = s.len();
                                let per_sample_counters = s
                                    .par_iter_mut()
                                    .map(|(sample_idx, stream)| -> Result<IoCounters> {
                                        let sample_idx = *sample_idx;
                                        let mut c_sum = IoCounters::default();
                                        let sample = &cohort.samples[sample_idx];
                                        for rp in &region_plans {
                                            let (sparse_windows, c) = stream.read_region(
                                                rp.contig_name,
                                                rp.target_rank,
                                                &contig_ranks,
                                                rp.start,
                                                rp.end,
                                                rp.window_size,
                                            )?;
                                            c_sum.add_assign(c);
                                            for (win_id, buf) in &sparse_windows {
                                                config.ploidy_config.validate_sample_window(
                                                    rp.contig_name,
                                                    &sample.sample_name,
                                                    buf,
                                                )?;
                                                if !buf.variants.is_empty()
                                                    && *win_id >= rp.region_start_win
                                                {
                                                    let slot_idx = rp.region_slot_base
                                                        + (*win_id - rp.region_start_win) as usize;
                                                    if slot_idx < num_slots {
                                                        slot_has_variants[slot_idx]
                                                            .store(true, Ordering::Relaxed);
                                                    }
                                                }
                                            }
                                            store.put_sparse_sample_windows(
                                                cohort.contigs[rp.target_rank].id,
                                                sample.sample_id,
                                                &sparse_windows,
                                            )?;
                                        }
                                        Ok(c_sum)
                                    })
                                    .collect::<Result<Vec<_>>>()?;
                                let mut c_tot = IoCounters::default();
                                for c in per_sample_counters {
                                    c_tot.add_assign(c);
                                }
                                (slots, ploidy_contexts, c_tot, num_tasks, slot_has_variants)
                            } else {
                                let (slots, ploidy_contexts, tasks) = build_batch_slots_and_tasks(
                                    batch_regions,
                                    &cohort.samples,
                                    &sample_names,
                                    &config.ploidy_config,
                                    split_large_regions,
                                );
                                let num_slots = slots.len();
                                if num_slots == 0 {
                                    return Ok(true);
                                }
                                let slot_has_variants: Vec<AtomicBool> =
                                    (0..num_slots).map(|_| AtomicBool::new(false)).collect();
                                let num_tasks = tasks.len();
                                let per_task_counters = tasks
                                    .into_par_iter()
                                    .map(|task| -> Result<IoCounters> {
                                        let (sparse_windows, c) =
                                            read_sample_sub_region_with_options(
                                                task.sample,
                                                task.contig_name,
                                                task.sub_start,
                                                task.sub_end,
                                                task.window_size,
                                                task.target_intervals,
                                                buf_cap,
                                                limiter.as_ref(),
                                            )?;
                                        for (win_id, buf) in &sparse_windows {
                                            config.ploidy_config.validate_sample_window(
                                                task.contig_name,
                                                &task.sample.sample_name,
                                                buf,
                                            )?;
                                            if !buf.variants.is_empty()
                                                && *win_id >= task.region_start_win
                                            {
                                                let slot_idx = task.region_slot_base
                                                    + (*win_id - task.region_start_win) as usize;
                                                if slot_idx < num_slots {
                                                    slot_has_variants[slot_idx]
                                                        .store(true, Ordering::Relaxed);
                                                }
                                            }
                                        }
                                        store.put_sparse_sample_windows(
                                            task.contig_id,
                                            task.sample.sample_id,
                                            &sparse_windows,
                                        )?;
                                        Ok(c)
                                    })
                                    .collect::<Result<Vec<_>>>()?;
                                let mut c_tot = IoCounters::default();
                                for c in per_task_counters {
                                    c_tot.add_assign(c);
                                }
                                (slots, ploidy_contexts, c_tot, num_tasks, slot_has_variants)
                            };

                        let num_slots = slots.len();
                        let batch_ingest_secs = t_ingest.elapsed().as_secs_f64();
                        acc.ingest_parse_secs += batch_ingest_secs;
                        acc.total_counters.add_assign(batch_counters);

                        if config.verbose {
                            let active_windows = (0..num_slots)
                                .filter(|&i| {
                                    slot_has_variants[i].load(Ordering::Relaxed)
                                        && slots[i].overlaps_targets
                                })
                                .count();
                            eprintln!(
                                "[globster] [batch {}/{} | {:.1}% | +{:.1}s] Ingested {} ({} tasks, SurrealKV) in {:.2}s ({}/{} active) | io: {:.1} MiB ({} reads, {} seeks){}; genotyping & encoding...",
                                batch_idx + 1,
                                total_batches,
                                pct_before,
                                pipeline_start.elapsed().as_secs_f64(),
                                batch_desc,
                                num_tasks,
                                batch_ingest_secs,
                                active_windows,
                                num_slots,
                                batch_counters.pread_bytes as f64 / (1024.0 * 1024.0),
                                batch_counters.pread_calls,
                                batch_counters.seeks,
                                mem_log.get(false),
                            );
                        }

                        let t_geno = Instant::now();
                        let encoded = (0..num_slots)
                            .into_par_iter()
                            .map(|slot_idx| -> Result<(usize, usize, EncodedWindowChunk)> {
                                let slot = &slots[slot_idx];
                                if !slot_has_variants[slot_idx].load(Ordering::Relaxed)
                                    || !slot.overlaps_targets
                                {
                                    return Ok((slot_idx, 0, EncodedWindowChunk::default()));
                                }
                                let sample_buffers =
                                    store.load_window(slot.contig_id, slot.win_id, num_samples)?;
                                let (site_count, chunk) =
                                    genotype_and_encode_window_for_format_with_level(
                                        slot.contig_id,
                                        &slot.contig_name,
                                        &sample_buffers,
                                        slot.win_start,
                                        slot.win_end,
                                        slot.win_targets.as_deref(),
                                        Some(&ploidy_contexts[slot.batch_contig_idx]),
                                        &config.filter_config,
                                        &aggregator,
                                        output_format,
                                        config.io_config.compression_level,
                                    )?;
                                Ok((slot_idx, site_count, chunk))
                            })
                            .collect::<Result<Vec<_>>>()?;

                        for region in batch_regions {
                            let (r_start, r_end) = region.window_id_range();
                            store.clear_window_range(region.contig_id, r_start, r_end)?;
                        }
                        let batch_geno_secs = t_geno.elapsed().as_secs_f64();
                        acc.genotype_encode_secs += batch_geno_secs;

                        let mut batch_sites = 0usize;
                        let mut chunks = Vec::with_capacity(encoded.len());
                        for (slot_idx, site_count, chunk) in encoded {
                            batch_sites += site_count;
                            acc.total_variant_sites += site_count;
                            if !chunk.bytes.is_empty() {
                                chunks.push((slot_idx, chunk));
                            }
                        }
                        let contig_names: Vec<String> =
                            slots.into_iter().map(|s| s.contig_name).collect();
                        drop(ploidy_contexts);

                        let (writer_ok, write_wait_secs, writer_q, last_writer_timing) = batch_writer
                            .send_or_write(WriteBatch {
                                contig_names,
                                chunks,
                            })?;
                        if !writer_ok {
                            return Ok(false);
                        }

                        acc.completed_windows += num_slots;
                        trim_allocator_memory();

                        if config.verbose {
                            let pct_after = if total_planned_windows > 0 {
                                (acc.completed_windows as f64) * 100.0
                                    / (total_planned_windows as f64)
                            } else {
                                100.0
                            };
                            eprintln!(
                                "[globster] [batch {}/{} | {:.1}% | +{:.1}s] Completed {}: geno={:.2}s, write_wait={:.2}s (q={}/{}, prev_writer={:.1}ms (idx={:.1} write={:.1} reclaim={:.1})) | +{} sites (total: {} sites){}",
                                batch_idx + 1,
                                total_batches,
                                pct_after,
                                pipeline_start.elapsed().as_secs_f64(),
                                batch_desc,
                                batch_geno_secs,
                                write_wait_secs,
                                writer_q,
                                ASYNC_WRITER_QUEUE_DEPTH,
                                last_writer_timing.total_us() as f64 / 1000.0,
                                last_writer_timing.idx_us as f64 / 1000.0,
                                last_writer_timing.write_us as f64 / 1000.0,
                                last_writer_timing.reclaim_us as f64 / 1000.0,
                                batch_sites,
                                acc.total_variant_sites,
                                mem_log.get(batch_idx + 1 == total_batches),
                            );
                        }
                        Ok(true)
                    })();
                    match step {
                        Ok(true) => {}
                        Ok(false) => break,
                        Err(e) => {
                            loop_res = Err(e);
                            break;
                        }
                    }
                }
            }
            let writer_secs = batch_writer.finish()?;
            loop_res?;
            Ok(writer_secs)
        }
    })?;
    write_index_secs += loop_writer_secs;

    if config.verbose {
        eprintln!("[globster] Finalizing output stream and writing index...");
    }
    let t_finish = Instant::now();
    let output_index_path = vcf_writer.finish_with_index()?;
    write_index_secs += t_finish.elapsed().as_secs_f64();

    Ok(MergeStats {
        num_samples: cohort.samples.len(),
        num_contigs: cohort.contigs.len(),
        num_macro_regions: macro_regions.len(),
        total_variant_sites: acc.total_variant_sites,
        output_index_path,
        metadata_load_secs,
        ingest_parse_secs: acc.ingest_parse_secs,
        genotype_encode_secs: acc.genotype_encode_secs,
        write_index_secs,
        total_pread_calls: acc.total_counters.pread_calls,
        total_pread_bytes: acc.total_counters.pread_bytes,
        total_seeks: acc.total_counters.seeks,
        total_pread_secs: acc.total_counters.pread_ns as f64 / 1e9,
    })
}

fn merge_sorted_site_records(
    clean: Vec<MergedSiteRecord>,
    dirty: Vec<MergedSiteRecord>,
) -> Vec<MergedSiteRecord> {
    if dirty.is_empty() {
        return clean;
    }
    if clean.is_empty() {
        return dirty;
    }
    let mut out = Vec::with_capacity(clean.len() + dirty.len());
    let mut c_iter = clean.into_iter().peekable();
    let mut d_iter = dirty.into_iter().peekable();
    loop {
        match (c_iter.peek(), d_iter.peek()) {
            (Some(c), Some(d)) => {
                if c.site.pos <= d.site.pos {
                    out.push(c_iter.next().unwrap());
                } else {
                    out.push(d_iter.next().unwrap());
                }
            }
            (Some(_), None) => {
                out.extend(c_iter);
                break;
            }
            (None, Some(_)) => {
                out.extend(d_iter);
                break;
            }
            (None, None) => break,
        }
    }
    out
}

fn unify_contigs_for_update(
    pvcf_contigs: &[ContigInfo],
    gvcf_contigs: &[ContigInfo],
) -> Vec<ContigInfo> {
    let mut order: Vec<String> = Vec::with_capacity(pvcf_contigs.len() + gvcf_contigs.len());
    let mut lengths: HashMap<String, Option<u32>> = HashMap::new();

    for c in pvcf_contigs.iter().chain(gvcf_contigs.iter()) {
        if !lengths.contains_key(&c.name) {
            order.push(c.name.clone());
            lengths.insert(c.name.clone(), c.length);
        } else if let Some(len) = c.length {
            let entry = lengths.get_mut(&c.name).unwrap();
            *entry = Some(entry.map_or(len, |prev| prev.max(len)));
        }
    }

    order
        .into_iter()
        .enumerate()
        .map(|(i, name)| {
            let length = lengths.get(&name).copied().flatten();
            ContigInfo {
                id: i as u16,
                name,
                length,
            }
        })
        .collect()
}

/// Executes an incremental `N+M` cohort merge against an existing indexed population VCF/BCF
/// (`pvcf_path`). Auto-detects Strategy 1 (sparse gVCF lookup on dirty intervals when existing
/// sample gVCFs are provided) vs. Strategy 3 (fast pVCF-only update when omitted).
fn run_pvcf_update_pipeline(
    config: &MergeConfig,
    pvcf_path: &std::path::Path,
) -> Result<MergeStats> {
    if let (Ok(in_canon), Ok(out_canon)) = (
        std::fs::canonicalize(pvcf_path),
        std::fs::canonicalize(&config.output_vcf),
    ) && in_canon == out_canon
    {
        bail!(
            "--pvcf input and --output path refer to the same file ({}); write updated output to a new path",
            config.output_vcf.display()
        );
    }

    let _ = bgzf_compression_level(config.io_config.compression_level)?;
    let pvcf_start = Instant::now();
    let t_meta = Instant::now();
    if config.verbose {
        eprintln!(
            "[globster] Loading base pVCF and {} input gVCF(s) ({} threads)...",
            config.input_gvcfs.len(),
            rayon::current_num_threads()
        );
    }
    let pvcf = BasePvcfDataset::load(pvcf_path)?;
    let cohort = load_cohort_metadata(&config.input_gvcfs)?;

    let existing_idx_by_name: HashMap<&str, usize> = pvcf
        .sample_names
        .iter()
        .enumerate()
        .map(|(idx, name)| (name.as_str(), idx))
        .collect();

    let num_existing = pvcf.sample_names.len();
    let mut existing_gvcfs: Vec<Option<SampleDataset>> = vec![None; num_existing];
    let mut new_samples: Vec<SampleDataset> = Vec::new();

    for mut sample in cohort.samples {
        if let Some(&pvcf_idx) = existing_idx_by_name.get(sample.sample_name.as_str()) {
            sample.sample_id = pvcf_idx as u32;
            existing_gvcfs[pvcf_idx] = Some(sample);
        } else {
            sample.sample_id = (num_existing + new_samples.len()) as u32;
            new_samples.push(sample);
        }
    }

    let contigs = unify_contigs_for_update(&pvcf.contigs, &cohort.contigs);
    let active_contigs: Vec<ContigInfo> = contigs
        .iter()
        .filter(|c| {
            pvcf.index.has_contig_data(&c.name)
                || existing_gvcfs
                    .iter()
                    .flatten()
                    .any(|s| s.index.has_contig_data(&c.name))
                || new_samples.iter().any(|s| s.index.has_contig_data(&c.name))
        })
        .cloned()
        .collect();

    let macro_regions = plan_macro_regions_with_targets(
        &active_contigs,
        config.macro_region_size,
        config.window_size,
        config.target_regions.as_ref(),
    );
    let metadata_load_secs = t_meta.elapsed().as_secs_f64();

    let existing_sample_names = pvcf.sample_names.clone();
    let new_sample_names: Vec<String> = new_samples.iter().map(|s| s.sample_name.clone()).collect();
    let mut all_sample_names = Vec::with_capacity(num_existing + new_sample_names.len());
    all_sample_names.extend(existing_sample_names.iter().cloned());
    all_sample_names.extend(new_sample_names.iter().cloned());

    let effective_index_format = if config.index_format == OutputIndexFormat::Tbi
        && contigs
            .iter()
            .any(|c| c.length.unwrap_or(0) > TABIX_MAX_CONTIG_LEN)
    {
        OutputIndexFormat::Csi
    } else {
        config.index_format
    };

    let mut vcf_writer = CohortVcfWriter::create_with_options(
        &config.output_vcf,
        &contigs,
        &all_sample_names,
        effective_index_format,
        config.io_config.compression_level,
    )?;
    vcf_writer.set_output_sync_file_range(config.io_config.output_sync_file_range);
    let output_format = vcf_writer.output_format();
    let aggregator = DefaultDeepVariantAggregator;

    let mut total_variant_sites = 0usize;
    let mut ingest_parse_secs = 0.0f64;
    let mut genotype_encode_secs = 0.0f64;
    let mut write_index_secs = 0.0f64;
    let memtable_bytes = config.max_memtable_mb.max(16) * 1024 * 1024;
    let has_any_existing_gvcf = existing_gvcfs.iter().any(|g| g.is_some());
    let mut cached_contig_ploidy: Option<(u16, ContigPloidyContext, ContigPloidyContext)> = None;
    let total_regions = macro_regions.len();

    if config.verbose {
        eprintln!(
            "[globster] Loaded {} existing + {} new samples and {} active contigs across {} macro-region(s) in {:.2}s",
            num_existing,
            new_samples.len(),
            active_contigs.len(),
            total_regions,
            metadata_load_secs
        );
    }

    for (reg_idx, region) in macro_regions.iter().enumerate() {
        let pct_before = if total_regions > 0 {
            (reg_idx as f64) * 100.0 / (total_regions as f64)
        } else {
            0.0
        };
        if config.verbose {
            eprintln!(
                "[globster] [region {}/{} | {:.1}% | +{:.1}s] {}:{}..{} — reading pVCF & new samples...",
                reg_idx + 1,
                total_regions,
                pct_before,
                pvcf_start.elapsed().as_secs_f64(),
                region.contig_name,
                region.start,
                region.end
            );
        }
        if cached_contig_ploidy
            .as_ref()
            .is_some_and(|(cid, _, _)| *cid != region.contig_id)
        {
            cached_contig_ploidy = None;
        }
        let (existing_contig_ploidy, new_contig_ploidy): (
            &ContigPloidyContext,
            &ContigPloidyContext,
        ) = {
            let (_, existing_ctx, new_ctx) = cached_contig_ploidy.get_or_insert_with(|| {
                (
                    region.contig_id,
                    config
                        .ploidy_config
                        .for_contig(&region.contig_name, &existing_sample_names),
                    config
                        .ploidy_config
                        .for_contig(&region.contig_name, &new_sample_names),
                )
            });
            (&*existing_ctx, &*new_ctx)
        };
        let (start_win, end_win) = region.window_id_range();
        let num_windows = (end_win - start_win + 1) as usize;

        // Phase 1: Read existing --pVCF Macro-Region and ingest the M new samples in parallel
        let t_ingest = Instant::now();
        let (pvcf_res, new_samples_res) = rayon::join(
            || read_pvcf_macro_region(&pvcf, region),
            || {
                new_samples
                    .par_iter()
                    .map(|sample| -> Result<Vec<(u32, PackedWindowBuffer)>> {
                        let sparse_wins = read_sample_macro_region(sample, region)?;
                        for (_, buf) in &sparse_wins {
                            config.ploidy_config.validate_sample_window(
                                &region.contig_name,
                                &sample.sample_name,
                                buf,
                            )?;
                        }
                        Ok(sparse_wins)
                    })
                    .collect::<Result<Vec<Vec<(u32, PackedWindowBuffer)>>>>()
            },
        );
        let pvcf_data = pvcf_res?;
        let new_samples_sparse = new_samples_res?;

        let num_new = new_samples.len();
        let mut new_window_buffers: Vec<Vec<PackedWindowBuffer>> = (0..num_windows)
            .map(|_| vec![PackedWindowBuffer::new(); num_new])
            .collect();
        for (m_idx, sparse_wins) in new_samples_sparse.into_iter().enumerate() {
            for (win_id, buf) in sparse_wins {
                if win_id >= start_win && win_id <= end_win {
                    new_window_buffers[(win_id - start_win) as usize][m_idx] = buf;
                }
            }
        }
        ingest_parse_secs += t_ingest.elapsed().as_secs_f64();

        // Phase 2: Classify Clean vs. Dirty intervals per Micro-Window in parallel
        let t_classify = Instant::now();
        let dirty_by_window: Vec<(Vec<TargetInterval>, Vec<TargetInterval>)> = (0..num_windows)
            .into_par_iter()
            .map(|w_idx| {
                let win_id = start_win + (w_idx as u32);
                if !region.window_overlaps_targets(win_id) {
                    return (Vec::new(), Vec::new());
                }
                let (win_start, win_end) = region.window_bounds(win_id);
                let win_targets = region.window_target_intervals(win_id);
                classify_window_dirty_intervals(
                    &pvcf_data.window_records[w_idx],
                    &pvcf_data.spanning_records[w_idx],
                    &new_window_buffers[w_idx],
                    win_start,
                    win_end,
                    win_targets.as_deref(),
                    Some(new_contig_ploidy),
                    config.filter_config.spanning_deletions,
                )
            })
            .collect();

        let mut per_window_dirty: Vec<Vec<TargetInterval>> = Vec::with_capacity(num_windows);
        let mut macro_dirty_intervals: Vec<TargetInterval> = Vec::new();
        for (w_dirty, m_dirty) in dirty_by_window {
            per_window_dirty.push(w_dirty);
            macro_dirty_intervals.extend(m_dirty);
        }
        TargetRegions::coalesce_in_place(&mut macro_dirty_intervals);
        genotype_encode_secs += t_classify.elapsed().as_secs_f64();

        // Phase 3: Sparse on-demand lookup on existing gVCFs (only if dirty intervals exist)
        let t_sparse = Instant::now();
        let store_opt = if !macro_dirty_intervals.is_empty() && has_any_existing_gvcf {
            let store = RegionStore::new_ephemeral(memtable_bytes)?;
            existing_gvcfs
                .par_iter()
                .flatten()
                .try_for_each(|sample| -> Result<()> {
                    let sparse_wins =
                        read_sample_intervals(sample, region, &macro_dirty_intervals)?;
                    for (_, buf) in &sparse_wins {
                        config.ploidy_config.validate_sample_window(
                            &region.contig_name,
                            &sample.sample_name,
                            buf,
                        )?;
                    }
                    store.put_sparse_sample_windows(
                        region.contig_id,
                        sample.sample_id,
                        &sparse_wins,
                    )?;
                    Ok(())
                })?;
            Some(store)
        } else {
            None
        };
        ingest_parse_secs += t_sparse.elapsed().as_secs_f64();

        if config.verbose {
            eprintln!(
                "[globster] [region {}/{} | {:.1}% | +{:.1}s] {}:{}..{} — {} dirty interval(s); genotyping & encoding...",
                reg_idx + 1,
                total_regions,
                pct_before,
                pvcf_start.elapsed().as_secs_f64(),
                region.contig_name,
                region.start,
                region.end,
                macro_dirty_intervals.len()
            );
        }

        // Phase 4: Parallel Micro-Window clean update + dirty re-genotyping + BGZF compression
        let t_geno = Instant::now();
        let encoded_windows: Vec<(usize, EncodedWindowChunk)> = (0..num_windows)
            .into_par_iter()
            .map(|w_idx| -> Result<(usize, EncodedWindowChunk)> {
                let win_id = start_win + (w_idx as u32);
                if !region.window_overlaps_targets(win_id) {
                    return Ok((0, EncodedWindowChunk::default()));
                }
                let win_dirty = &per_window_dirty[w_idx];
                if pvcf_data.window_records[w_idx].is_empty() && win_dirty.is_empty() {
                    return Ok((0, EncodedWindowChunk::default()));
                }

                let (win_start, win_end) = region.window_bounds(win_id);
                let win_targets = region.window_target_intervals(win_id);

                let clean_records = update_clean_sites_with_new_samples(
                    &pvcf_data.window_records[w_idx],
                    win_dirty,
                    &new_window_buffers[w_idx],
                    win_end,
                    win_targets.as_deref(),
                    Some(existing_contig_ploidy),
                    Some(new_contig_ploidy),
                    &config.filter_config,
                    &aggregator,
                );

                let dirty_records = if win_dirty.is_empty() {
                    Vec::new()
                } else {
                    let mut sample_buffers = match &store_opt {
                        Some(store) => store.load_window(region.contig_id, win_id, num_existing)?,
                        None => vec![PackedWindowBuffer::new(); num_existing],
                    };
                    for (s_idx, gvcf_opt) in existing_gvcfs.iter().enumerate() {
                        if gvcf_opt.is_none() {
                            sample_buffers[s_idx] = synthesize_existing_sample_window_buffer(
                                &pvcf_data.window_records[w_idx],
                                &pvcf_data.spanning_records[w_idx],
                                s_idx,
                                win_start,
                                win_end,
                            );
                        }
                    }
                    sample_buffers.extend(new_window_buffers[w_idx].iter().cloned());

                    let mut recs = genotype_window_with_config(
                        &sample_buffers,
                        win_start,
                        win_end,
                        Some(win_dirty),
                        Some((&region.contig_name, &all_sample_names, &config.ploidy_config)),
                        &config.filter_config,
                        &aggregator,
                    );
                    if let Some(targets) = win_targets.as_deref() {
                        recs.retain(|r| {
                            overlaps_sorted_intervals(targets, r.site.pos, r.site.end_pos())
                        });
                    }
                    recs
                };

                let merged_records = merge_sorted_site_records(clean_records, dirty_records);
                if merged_records.is_empty() {
                    return Ok((0, EncodedWindowChunk::default()));
                }
                let site_count = merged_records.len();
                let encoded = encode_indexed_window_records_for_format_with_level(
                    region.contig_id,
                    &region.contig_name,
                    &merged_records,
                    output_format,
                    config.io_config.compression_level,
                )?;
                Ok((site_count, encoded))
            })
            .collect::<Result<Vec<_>>>()?;
        genotype_encode_secs += t_geno.elapsed().as_secs_f64();

        // Phase 5: Ordered BGZF block concatenation & on-the-fly index update
        let t_write = Instant::now();
        let mut region_sites = 0usize;
        for (site_count, chunk) in encoded_windows {
            region_sites += site_count;
            total_variant_sites += site_count;
            vcf_writer.write_encoded_window(&region.contig_name, &chunk)?;
        }
        write_index_secs += t_write.elapsed().as_secs_f64();
        if config.verbose {
            let pct_after = if total_regions > 0 {
                ((reg_idx + 1) as f64) * 100.0 / (total_regions as f64)
            } else {
                100.0
            };
            eprintln!(
                "[globster] [region {}/{} | {:.1}% | +{:.1}s] Completed {}:{}..{} | +{} sites (total: {} sites)",
                reg_idx + 1,
                total_regions,
                pct_after,
                pvcf_start.elapsed().as_secs_f64(),
                region.contig_name,
                region.start,
                region.end,
                region_sites,
                total_variant_sites
            );
        }
    }

    if config.verbose {
        eprintln!("[globster] Finalizing output stream and writing index...");
    }
    let t_finish = Instant::now();
    let output_index_path = vcf_writer.finish_with_index()?;
    write_index_secs += t_finish.elapsed().as_secs_f64();

    Ok(MergeStats {
        num_samples: all_sample_names.len(),
        num_contigs: contigs.len(),
        num_macro_regions: macro_regions.len(),
        total_variant_sites,
        output_index_path,
        metadata_load_secs,
        ingest_parse_secs,
        genotype_encode_secs,
        write_index_secs,
        total_pread_calls: 0,
        total_pread_bytes: 0,
        total_seeks: 0,
        total_pread_secs: 0.0,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::write_indexed_gvcf_from_str;
    use noodles::bgzf;
    use std::fs::File;
    use std::io::Read;
    use tempfile::tempdir;

    #[test]
    fn test_end_to_end_multi_sample_multi_contig_merge() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("HG001.g.vcf.gz");
        let s2_path = dir.path().join("HG002.g.vcf.gz");
        let s3_path = dir.path().join("HG003.g.vcf.gz");
        let out_path = dir.path().join("cohort.vcf.gz");

        // Sample 1:
        // - chr1:1000 SNP A->G (0/1)
        // - chr1:1001..=150000 RefBlock (spans across 100kb micro-window boundary into window 1)
        // - chr1:120000 (inside window 1) covered by that RefBlock
        // - chr2:5000 RefBlock
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200000>
##contig=<ID=chr2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t1000\t.\tA\tG,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:32:16,16,0:0.5,0:550,0,520,600,580,990
chr1\t1001\t.\tC\t<*>\t0\t.\tEND=150000\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
chr2\t1\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:35:50:30:0,70,700
";

        // Sample 2:
        // - chr1:1000 deletion AC->A (0/1), co-occurring with Sample 1's SNP A->G at chr1:1000!
        // - chr1:120000 SNP G->T (1/1) in window 1
        // - chr2:5000 RefCall (0/0) only -> should NOT emit a cohort variant site on chr2!
        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200000>
##contig=<ID=chr2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:25:40:20:0,50,500
chr1\t1000\t.\tAC\tA,<*>\t72.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:720,0,680,750,710,990
chr1\t1002\t.\tG\t<*>\t0\t.\tEND=119999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t120000\t.\tG\tT,<*>\t90.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:40:0,40,0:1,0:900,120,0,900,120,900
chr2\t5000\t.\tA\tC,<*>\t5.0\tRefCall\t.\tGT:GQ:DP:AD:VAF:PL\t0/0:20:18:17,1,0:0.05,0:0,20,250,30,260,300
";

        // Sample 3:
        // - chr1:1..=200000 single chromosome-wide RefBlock
        // - chr2:50000 completely absent (tests missingness `./.`)
        let s3_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200000>
##contig=<ID=chr2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG003
chr1\t1\t.\tN\t<*>\t0\t.\tEND=200000\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:30:0,65,650
";

        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;
        write_indexed_gvcf_from_str(&s3_path, s3_vcf)?;

        let config = MergeConfig {
            input_gvcfs: vec![s1_path.clone(), s2_path.clone(), s3_path.clone()],
            output_vcf: out_path.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 200_000,
            window_size: 100_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };

        let stats = run_merge_pipeline(&config)?;
        assert_eq!(stats.num_samples, 3);
        assert_eq!(stats.num_contigs, 2);
        assert_eq!(stats.total_variant_sites, 2); // chr1:1000 and chr1:120000 (chr2:5000 RefCall suppressed)
        let idx_path = stats.output_index_path.expect("expected .tbi index");
        assert!(idx_path.exists());

        // Verify the on-the-fly index can seek directly to window 1 (chr1:120000)
        let out_index = crate::index::LoadedIndex::load_for_vcf(&out_path)?;
        let chunks = out_index.query_chunks("chr1", 119_000, 121_000)?;
        assert_eq!(chunks.len(), 1);

        let mut reader = bgzf::io::Reader::new(File::open(&out_path)?);
        let mut out_text = String::new();
        reader.read_to_string(&mut out_text)?;

        let data_lines: Vec<&str> = out_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(data_lines.len(), 2);

        // Site 1: chr1:1000 unified REF="AC", ALTs=["GC", "A"] (encounter order: Sample 1's right-padded SNP "GC", then Sample 2's deletion "A")
        // Sample 1 had A->G (allele 1 "GC") => 0/1
        // Sample 2 had AC->A (allele 2 "A") => 0/2
        // Sample 3 had RefBlock (DP=34, MIN_DP=30) => 0/0 with multi-allelic projected PL [0, 65, 650, 65, 650, 650]
        assert!(
            data_lines[0].starts_with(
                "chr1\t1000\t.\tAC\tGC,A\t72.0\tPASS\tDP=96;NS=3;AN=6;AC=1,1;AF=0.1667,0.1667;AQ=550,720\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t"
            ),
            "actual line 0: {}",
            data_lines[0]
        );
        assert!(data_lines[0].contains("\t0/1:48:32:.:16,16,0:0.5,0:550,0,520,600,580,990:PASS\t"));
        assert!(data_lines[0].contains("\t0/2:50:30:.:15,0,15:0,0.5:720,750,990,0,710,680:PASS\t"));
        assert!(data_lines[0].ends_with("\t0/0:50:34:30:.:.:0,65,650,65,650,650:PASS"));

        // Site 2: chr1:120000 in micro-window 1 (100001..=200000)
        // Sample 1 covered by clamped RefBlock (DP=28, MIN_DP=24, PL=[0,45,450])
        // Sample 2 1/1 T (DP=40)
        // Sample 3 covered by clamped RefBlock (DP=34, MIN_DP=30, PL=[0,65,650])
        assert_eq!(
            data_lines[1],
            "chr1\t120000\t.\tG\tT\t90.0\tPASS\tDP=102;NS=3;AN=6;AC=2;AF=0.3333;AQ=900\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/0:45:28:24:.:.:0,45,450:PASS\t1/1:60:40:.:0,40:1:900,120,0:PASS\t0/0:50:34:30:.:.:0,65,650:PASS"
        );

        // Now test target region filtering (-r / -R): restrict strictly to chr1:115000-125000
        let filtered_out_path = dir.path().join("cohort.filtered.vcf.gz");
        let mut target_regions = TargetRegions::new();
        target_regions.add_region_str("chr1:115000-125000")?;

        let filtered_config = MergeConfig {
            input_gvcfs: vec![s1_path.clone(), s2_path.clone(), s3_path.clone()],
            output_vcf: filtered_out_path.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::Tbi,
            target_regions: Some(target_regions.clone()),
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 200_000,
            window_size: 100_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };
        let filtered_stats = run_merge_pipeline(&filtered_config)?;
        assert_eq!(filtered_stats.num_macro_regions, 1); // chr2 skipped completely
        assert_eq!(filtered_stats.total_variant_sites, 1); // only chr1:120000 emitted

        let mut f_reader = bgzf::io::Reader::new(File::open(&filtered_out_path)?);
        let mut f_text = String::new();
        f_reader.read_to_string(&mut f_text)?;
        let f_lines: Vec<&str> = f_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(f_lines.len(), 1);
        assert_eq!(f_lines[0], data_lines[1]);

        // Also test BCF2 (.bcf) end-to-end output + on-the-fly .bcf.csi index
        let bcf_out_path = dir.path().join("cohort.bcf");
        let bcf_config = MergeConfig {
            input_gvcfs: vec![s1_path, s2_path, s3_path],
            output_vcf: bcf_out_path.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 200_000,
            window_size: 100_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };
        let bcf_stats = run_merge_pipeline(&bcf_config)?;
        assert_eq!(bcf_stats.total_variant_sites, 2);
        let bcf_idx = bcf_stats
            .output_index_path
            .expect("expected .bcf.csi index");
        assert!(bcf_idx.exists());
        assert!(bcf_idx.to_string_lossy().ends_with(".bcf.csi"));

        let mut bcf_reader = noodles::bcf::io::Reader::new(File::open(&bcf_out_path)?);
        let bcf_header = bcf_reader.read_header()?;
        assert_eq!(bcf_header.sample_names().len(), 3);
        let bcf_records: Vec<_> = bcf_reader
            .records()
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(bcf_records.len(), 2);

        // Convert decoded BCF2 records back to VCF text via noodles::vcf::io::Writer and verify exact match
        use noodles::vcf::variant::io::Write as _;
        let mut vcf_reencoded = Vec::new();
        {
            let mut vcf_writer = noodles::vcf::io::Writer::new(&mut vcf_reencoded);
            for bcf_rec in &bcf_records {
                let rec_buf = noodles::vcf::variant::RecordBuf::try_from_variant_record(
                    &bcf_header,
                    bcf_rec,
                )?;
                vcf_writer.write_variant_record(&bcf_header, &rec_buf)?;
            }
        }
        let bcf_as_vcf_text = String::from_utf8(vcf_reencoded)?;
        let bcf_as_vcf_lines: Vec<&str> = bcf_as_vcf_text.lines().collect();
        assert_eq!(bcf_as_vcf_lines.len(), 2);
        assert!(
            bcf_as_vcf_lines[0].starts_with("chr1\t1000\t.\tAC\tGC,A\t72\tPASS\tDP=96;NS=3;AN=6;AC=1,1;AF=0.1667,0.1667;AQ=550,720\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t")
        );
        assert!(
            bcf_as_vcf_lines[1].starts_with("chr1\t120000\t.\tG\tT\t90\tPASS\tDP=102;NS=3;AN=6;AC=2;AF=0.3333;AQ=900\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t")
        );

        Ok(())
    }

    #[test]
    fn test_haploid_sex_chromosomes_par_and_mitochondrial_merge() -> Result<()> {
        use crate::ploidy::SampleSex;

        let dir = tempdir()?;
        let male_path = dir.path().join("MALE_XY.g.vcf.gz");
        let female_path = dir.path().join("FEMALE_XX.g.vcf.gz");
        let par_bed_path = dir.path().join("par.bed");
        let vcf_out_path = dir.path().join("sex_cohort.vcf.gz");
        let bcf_out_path = dir.path().join("sex_cohort.bcf");

        std::fs::write(
            &par_bed_path,
            "chrX\t10000\t2781479\nchrX\t155701382\t156030895\n",
        )?;

        // Test scenarios with explicit --par-bed and --haploid-contigs chrM:
        // 1. chrX:500000 (inside PAR BED 10001..=2781479):
        //    - Male has 0/1 (diploid in PAR1)
        //    - Female has 0/0 RefBlock (diploid in PAR1)
        //    => Expected: AN=4, AC=1, Male=0/1 (3 PLs), Female=0/0 (3 PLs)
        // 2. chrX:5000000 (non-PAR chrX):
        //    - Male has native haploid `1` (G->A, PL=800,0,990 for [G, A, <*>])
        //    - Female has 0/1 (G->A, diploid) -> remains `0/1` with 3 PLs
        //    => Expected: AN=3, AC=2, Male=`1:...:800,0`, Female=`0/1:...:450,0,420`
        // 3. chrX:6000000 (non-PAR chrX):
        //    - Male has native haploid RefBlock (`0`, PL=0,55)
        //    - Female has 1/1 (C->T)
        //    => Expected: AN=3, AC=2, Male=`0:55:22:.:.:0,55`, Female=`1/1:60:30:0,30:1:700,90,0`
        // 4. chrY:5000000 (non-PAR chrY):
        //    - Male has native haploid variant `1` (A->G, PL=600,0,900 for [A, G, <*>])
        //    - Female has a spurious RefBlock/variant at chrY:5000000 AND a female-only artifact at chrY:8000000!
        //    => Expected:
        //       * chrY:5000000 emitted with AN=1, AC=1, Male=`1:50:20:0,20:1:600,0`, Female=`.:.:.:.:.:.`
        //       * chrY:8000000 (female-only artifact on chrY) is completely suppressed from cohort site discovery!
        // 5. chrM:1000 (explicitly configured via --haploid-contigs chrM):
        //    - Male has haploid `1` (T->C, PL=500,0,800)
        //    - Female has haploid RefBlock `0` (PL=0,400)
        //    => Expected: AN=2, AC=1, Male=`1:45:80:0,80:1:500,0`, Female=`0:40:60:.:.:0,400`
        let male_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=10000000>
##contig=<ID=chrY,length=10000000>
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMALE_XY
chrX\t500000\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:28:14,14,0:0.5,0:500,0,480,550,520,990
chrX\t5000000\t.\tG\tA,<*>\t80.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:60:25:0,25,0:1,0:800,0,990
chrX\t5000001\t.\tN\t<*>\t0\t.\tEND=7000000\tGT:GQ:MIN_DP:PL\t0:55:22:0,55
chrY\t5000000\t.\tA\tG,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:50:20:0,20,0:1,0:600,0,900
chrY\t5000001\t.\tN\t<*>\t0\t.\tEND=9000000\tGT:GQ:MIN_DP:PL\t0:45:18:0,45
chrM\t1000\t.\tT\tC,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:45:80:0,80,0:1,0:500,0,800
";

        let female_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=10000000>
##contig=<ID=chrY,length=10000000>
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFEMALE_XX
chrX\t1\t.\tN\t<*>\t0\t.\tEND=1000000\tGT:GQ:MIN_DP:PL\t0/0:50:30:0,60,600
chrX\t5000000\t.\tG\tA,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:42:30:15,15,0:0.5,0:450,0,420,500,480,990
chrX\t6000000\t.\tC\tT,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:30:0,30,0:1,0:700,90,0,750,110,990
chrY\t1\t.\tN\t<*>\t0\t.\tEND=7999999\tGT:GQ:MIN_DP:PL\t0/0:20:5:0,15,150
chrY\t8000000\t.\tC\tA,<*>\t35.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:6:3,3,0:0.5,0:350,0,300,400,380,800
chrM\t1\t.\tN\t<*>\t0\t.\tEND=16569\tGT:GQ:MIN_DP:PL\t0:40:60:0,400
";

        write_indexed_gvcf_from_str(&male_path, male_vcf)?;
        write_indexed_gvcf_from_str(&female_path, female_vcf)?;

        let mut ploidy_config = PloidyConfig::new();
        ploidy_config.load_par_bed_file(&par_bed_path)?;
        ploidy_config.add_haploid_contigs_str("chrM");
        ploidy_config.set_sample_sex("MALE_XY", SampleSex::Male);
        ploidy_config.set_sample_sex("FEMALE_XX", SampleSex::Female);

        let vcf_config = MergeConfig {
            input_gvcfs: vec![male_path.clone(), female_path.clone()],
            output_vcf: vcf_out_path.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: ploidy_config.clone(),
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };
        let vcf_stats = run_merge_pipeline(&vcf_config)?;
        // 5 cohort sites total (chrY:8000000 female artifact is suppressed!)
        assert_eq!(vcf_stats.total_variant_sites, 5);

        let mut reader = bgzf::io::Reader::new(File::open(&vcf_out_path)?);
        let mut out_text = String::new();
        reader.read_to_string(&mut out_text)?;
        let lines: Vec<&str> = out_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(lines.len(), 5);

        // 1. chrX:500000 (PAR1 -> both diploid, NS=2, AN=4, AC=1, AF=0.25)
        assert_eq!(
            lines[0],
            "chrX\t500000\t.\tA\tG\t50.0\tPASS\tDP=58;NS=2;AN=4;AC=1;AF=0.25;AQ=500\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:45:28:.:14,14:0.5:500,0,480:PASS\t0/0:50:30:30:.:.:0,60,600:PASS"
        );
        // 2. chrX:5000000 (non-PAR -> Male coerced to haploid `1`, Female diploid `0/1`, NS=2, AN=3, AC=2, AF=0.6667)
        assert_eq!(
            lines[1],
            "chrX\t5000000\t.\tG\tA\t80.0\tPASS\tDP=55;NS=2;AN=3;AC=2;AF=0.6667;AQ=800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1:60:25:.:0,25:1:800,0:PASS\t0/1:42:30:.:15,15:0.5:450,0,420:PASS"
        );
        // 3. chrX:6000000 (non-PAR -> Male native haploid RefBlock `0`, Female diploid `1/1`, NS=2, AN=3, AC=2, AF=0.6667)
        assert_eq!(
            lines[2],
            "chrX\t6000000\t.\tC\tT\t70.0\tPASS\tDP=52;NS=2;AN=3;AC=2;AF=0.6667;AQ=700\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0:55:22:22:.:.:0,55:PASS\t1/1:60:30:.:0,30:1:700,90,0:PASS"
        );
        // 4. chrY:5000000 (non-PAR -> Male haploid `1`, Female ploidy=0 missing `.`, NS=1, AN=1, AC=1, AF=1, DP=20)
        assert_eq!(
            lines[3],
            "chrY\t5000000\t.\tA\tG\t60.0\tPASS\tDP=20;NS=1;AN=1;AC=1;AF=1;AQ=600\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1:50:20:.:0,20:1:600,0:PASS\t.:.:.:.:.:.:.:."
        );
        // 5. chrM:1000 (mitochondrial -> both haploid, NS=2, AN=2, AC=1, AF=0.5)
        assert_eq!(
            lines[4],
            "chrM\t1000\t.\tT\tC\t50.0\tPASS\tDP=140;NS=2;AN=2;AC=1;AF=0.5;AQ=500\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1:45:80:.:0,80:1:500,0:PASS\t0:40:60:60:.:.:0,400:PASS"
        );

        // Now verify BCF2 (.bcf) binary output for the exact same mixed-ploidy cohort!
        let bcf_config = MergeConfig {
            input_gvcfs: vec![male_path, female_path],
            output_vcf: bcf_out_path.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::Csi,
            target_regions: None,
            ploidy_config,
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };
        let bcf_stats = run_merge_pipeline(&bcf_config)?;
        assert_eq!(bcf_stats.total_variant_sites, 5);

        let mut bcf_reader = noodles::bcf::io::Reader::new(File::open(&bcf_out_path)?);
        let bcf_header = bcf_reader.read_header()?;
        let bcf_records: Vec<_> = bcf_reader
            .records()
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(bcf_records.len(), 5);

        use noodles::vcf::variant::io::Write as _;
        let mut vcf_reencoded = Vec::new();
        {
            let mut vcf_writer = noodles::vcf::io::Writer::new(&mut vcf_reencoded);
            for bcf_rec in &bcf_records {
                let rec_buf = noodles::vcf::variant::RecordBuf::try_from_variant_record(
                    &bcf_header,
                    bcf_rec,
                )?;
                vcf_writer.write_variant_record(&bcf_header, &rec_buf)?;
            }
        }
        let bcf_as_vcf = String::from_utf8(vcf_reencoded)?;
        let bcf_lines: Vec<&str> = bcf_as_vcf.lines().collect();
        assert_eq!(bcf_lines.len(), 5);
        assert!(
            bcf_lines[1]
                .ends_with("\t1:60:25:.:0,25:1:800,0:PASS\t0/1:42:30:.:15,15:0.5:450,0,420:PASS")
        );
        assert!(
            bcf_lines[2].ends_with("\t0:55:22:22:.:.:0,55:PASS\t1/1:60:30:.:0,30:1:700,90,0:PASS")
        );
        assert!(
            bcf_lines[3].starts_with(
                "chrY\t5000000\t.\tA\tG\t60\tPASS\tDP=20;NS=1;AN=1;AC=1;AF=1;AQ=600\t"
            )
        );
        assert!(bcf_lines[4].ends_with("\t1:45:80:.:0,80:1:500,0:PASS\t0:40:60:60:.:.:0,400:PASS"));

        Ok(())
    }

    #[test]
    fn test_sex_map_and_haploid_contigs_reject_diploid_upstream_gvcfs() -> Result<()> {
        use crate::ploidy::SampleSex;

        let dir = tempdir()?;
        let male_dip_x_path = dir.path().join("MALE_DIP_X.g.vcf.gz");
        let chrm_dip_path = dir.path().join("CHRM_DIP.g.vcf.gz");
        let out_path = dir.path().join("should_fail.vcf.gz");

        let male_dip_x_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrX,length=10000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMALE_XY
chrX\t5000000\t.\tG\tA,<*>\t80.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:25:12,13,0:0.52,0:500,0,480,550,520,990
";
        let chrm_dip_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chrM\t1000\t.\tT\tC,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:80:40,40,0:0.5,0:500,0,500,600,600,900
";
        write_indexed_gvcf_from_str(&male_dip_x_path, male_dip_x_vcf)?;
        write_indexed_gvcf_from_str(&chrm_dip_path, chrm_dip_vcf)?;

        // 1. `--sex-map` on a male sample with diploid non-PAR chrX call must error
        let mut sex_ploidy = PloidyConfig::new();
        sex_ploidy.set_sample_sex("MALE_XY", SampleSex::Male);
        let sex_cfg = MergeConfig {
            input_gvcfs: vec![male_dip_x_path.clone()],
            output_vcf: out_path.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::None,
            target_regions: None,
            ploidy_config: sex_ploidy,
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };
        let sex_err = run_merge_pipeline(&sex_cfg)
            .expect_err("expected diploid male chrX call to fail when --sex-map is set");
        assert!(sex_err.to_string().contains("MALE_XY"));
        assert!(sex_err.to_string().contains("chrX"));

        // 2. `--haploid-contigs chrM` on a sample with diploid chrM call must error
        let mut hap_ploidy = PloidyConfig::new();
        hap_ploidy.add_haploid_contigs_str("chrM");
        let hap_cfg = MergeConfig {
            input_gvcfs: vec![chrm_dip_path.clone()],
            output_vcf: out_path.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::None,
            target_regions: None,
            ploidy_config: hap_ploidy,
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };
        let hap_err = run_merge_pipeline(&hap_cfg)
            .expect_err("expected diploid chrM call to fail when --haploid-contigs chrM is set");
        assert!(hap_err.to_string().contains("chrM"));

        // 3. Without `--sex-map` or `--haploid-contigs`, both merge cleanly preserving diploid 0/1
        let default_cfg = MergeConfig {
            input_gvcfs: vec![male_dip_x_path, chrm_dip_path],
            output_vcf: out_path,
            base_pvcf: None,
            index_format: OutputIndexFormat::None,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 10_000_000,
            window_size: 1_000_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };
        let stats = run_merge_pipeline(&default_cfg)?;
        assert_eq!(stats.total_variant_sites, 2);

        Ok(())
    }

    #[test]
    fn test_cohort_info_and_filter_columns_in_vcf_and_bcf() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");
        let vcf_out_path = dir.path().join("filtered_cohort.vcf.gz");
        let bcf_out_path = dir.path().join("filtered_cohort.bcf");

        // Five sites on chr1:
        // - pos=1000: PASS phased site (0|1 with PS=950 in S1 and uncalled candidate T, RefBlock with DP=29, MIN_DP=25 in S2) -> FILTER=PASS, DP=59, UNCALLED=T
        // - pos=2000: LowQual variant call (QUAL=12, DP=10, NS=2, AN=4, AC=1, AF=0.25) -> FILTER=LowQual;LowDP, S1 FT=LowQual
        // - pos=3000: PASS variant record with GT=0/0 (AC=0 across cohort) -> FILTER=RefCall
        // - pos=3400: PacBio homopolymer stutter indel (REF=C, ALT=CA,CAA,<*> with GT=0/1 in S1) -> FILTER=Homopolymer, ALT=CA, UNCALLED=CAA
        // - pos=4000: PASS variant in S1 (QUAL=50, DP=30), S2 missing (NS=1/2 = 0.5 < 0.8) -> FILTER=LowCallRate
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1000\t.\tA\tG,T,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t0|1:50:30:15,15,0,0:0.5,0,0:600,0,580,610,605,900,650,620,910,990:950
chr1\t2000\t.\tC\tT,<*>\t12.0\tLowQual\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:12:5:3,2,0:0.4,0:120,0,100,140,130,300
chr1\t3000\t.\tG\tA,<*>\t25.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/0:25:20:20,0,0:0,0:0,25,250,30,260,300
chr1\t3400\t.\tC\tCA,CAA,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:24:11,10,3,0:0.4167,0.125,0:380,0,350,390,370,700,420,400,720,990
chr1\t4000\t.\tT\tC,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:500,0,480,550,520,990
";

        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=1500\tGT:DP:GQ:MIN_DP:PL\t0/0:29:45:25:0,45,450
chr1\t1501\t.\tN\t<*>\t0\t.\tEND=2500\tGT:GQ:MIN_DP:PL\t0/0:15:5:0,15,150
chr1\t2501\t.\tN\t<*>\t0\t.\tEND=3500\tGT:GQ:MIN_DP:PL\t0/0:40:22:0,40,400
";

        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;

        let filter_config = FilterConfig {
            min_qual: 20.0,
            min_dp: 15,
            min_call_rate: 0.8,
            max_homopolymer_alleles: 2,
            min_aq: 0,
            spanning_deletions: true,
        };

        for out_path in [&vcf_out_path, &bcf_out_path] {
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone()],
                output_vcf: out_path.clone(),
                base_pvcf: None,
                index_format: OutputIndexFormat::Tbi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config,
                macro_region_size: 10_000,
                window_size: 10_000,
                max_memtable_mb: 32,
                verbose: false,
                io_config: IoConfig::default(),
            };
            let stats = run_merge_pipeline(&cfg)?;
            assert_eq!(stats.total_variant_sites, 5);
        }

        // 1. Strictly parse the `.vcf.gz` output with `noodles::vcf::io::Reader` to verify zero header/record parse errors
        let mut vcf_reader =
            noodles::vcf::io::Reader::new(bgzf::io::Reader::new(File::open(&vcf_out_path)?));
        let vcf_header = vcf_reader.read_header()?;
        let mut parsed_vcf_records = Vec::new();
        for res in vcf_reader.record_bufs(&vcf_header) {
            let rec = res?;
            parsed_vcf_records.push(rec);
        }
        assert_eq!(parsed_vcf_records.len(), 5);

        // 2. Strictly parse the `.bcf` output with `noodles::bcf::io::Reader` and verify identical filters & INFO
        let mut bcf_reader = noodles::bcf::io::Reader::new(File::open(&bcf_out_path)?);
        let bcf_header = bcf_reader.read_header()?;
        let mut parsed_bcf_records = Vec::new();
        for res in bcf_reader.records() {
            let rec = res?;
            let rec_buf =
                noodles::vcf::variant::RecordBuf::try_from_variant_record(&bcf_header, &rec)?;
            parsed_bcf_records.push(rec_buf);
        }
        assert_eq!(parsed_bcf_records.len(), parsed_vcf_records.len());
        for (bcf_rec, vcf_rec) in parsed_bcf_records.iter().zip(parsed_vcf_records.iter()) {
            assert_eq!(
                bcf_rec.reference_sequence_name(),
                vcf_rec.reference_sequence_name()
            );
            assert_eq!(bcf_rec.variant_start(), vcf_rec.variant_start());
            assert_eq!(bcf_rec.filters(), vcf_rec.filters());
            // Note: BCF v2.2 encodes a 1-element integer array with count=1 (`0x11`/`0x12`/`0x13`),
            // which `noodles-bcf` decodes as `Value::Integer(v)` for non-reserved `Number=A` tags
            // such as `AQ`, whereas `noodles-vcf` decodes it as `Value::Array(Integer([Some(v)]))`.
            assert_eq!(bcf_rec.info().keys().count(), vcf_rec.info().keys().count());
            for k in vcf_rec.info().keys() {
                let vcf_val = vcf_rec.info().get(k).unwrap_or_else(|| {
                    panic!("missing INFO key {k} in VCF record");
                });
                let bcf_val = bcf_rec.info().get(k).unwrap_or_else(|| {
                    panic!("missing INFO key {k} in BCF record");
                });
                if k == "AQ" {
                    use noodles::vcf::variant::record_buf::info::field::{Value, value::Array};
                    match (bcf_val, vcf_val) {
                        (Some(Value::Integer(a)), Some(Value::Array(Array::Integer(b))))
                            if b.as_slice() == [Some(*a)] => {}
                        _ => assert_eq!(bcf_val, vcf_val),
                    }
                } else {
                    assert_eq!(bcf_val, vcf_val);
                }
            }
        }

        // 3. Check raw VCF lines for exact FILTER, INFO, and FORMAT (FT, MIN_DP, PS) strings
        let mut raw_reader = bgzf::io::Reader::new(File::open(&vcf_out_path)?);
        let mut raw_text = String::new();
        raw_reader.read_to_string(&mut raw_text)?;
        let lines: Vec<&str> = raw_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(lines.len(), 5);
        assert_eq!(
            lines[0],
            "chr1\t1000\t.\tA\tG\t60.0\tPASS\tDP=59;NS=2;AN=4;AC=1;AF=0.25;AQ=600;UNCALLED=T\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|1:50:30:.:15,15:0.5:600,0,580:PASS:950\t0/0:45:29:25:.:.:0,45,450:PASS:."
        );
        assert_eq!(
            lines[1],
            "chr1\t2000\t.\tC\tT\t12.0\tLowQual;LowDP\tDP=10;NS=2;AN=4;AC=1;AF=0.25;AQ=120\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:12:5:.:3,2:0.4:120,0,100:LowQual\t0/0:15:5:5:.:.:0,15,150:PASS"
        );
        assert_eq!(
            lines[2],
            "chr1\t3000\t.\tG\tA\t25.0\tRefCall\tDP=42;NS=2;AN=4;AC=0;AF=0;AQ=0\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/0:25:20:.:20,0:0:0,25,250:PASS\t0/0:40:22:22:.:.:0,40,400:PASS"
        );
        assert_eq!(
            lines[3],
            "chr1\t3400\t.\tC\tCA\t45.0\tHomopolymer\tDP=46;NS=2;AN=4;AC=1;AF=0.25;AQ=380;UNCALLED=CAA\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:40:24:.:11,10:0.4167:380,0,350:PASS\t0/0:40:22:22:.:.:0,40,400:PASS"
        );
        assert_eq!(
            lines[4],
            "chr1\t4000\t.\tT\tC\t50.0\tLowCallRate\tDP=30;NS=1;AN=2;AC=1;AF=0.5;AQ=500\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:45:30:.:15,15:0.5:500,0,480:PASS\t./.:.:.:.:.:.:0,0,0:."
        );

        // 4. Re-serialize decoded BCF2 records to VCF text via `noodles::vcf::io::Writer` and verify `FT`, `MIN_DP`, and `PS`
        use noodles::vcf::variant::io::Write as _;
        let mut bcf_reencoded = Vec::new();
        {
            let mut vcf_writer = noodles::vcf::io::Writer::new(&mut bcf_reencoded);
            for rec_buf in &parsed_bcf_records {
                vcf_writer.write_variant_record(&bcf_header, rec_buf)?;
            }
        }
        let bcf_as_vcf = String::from_utf8(bcf_reencoded)?;
        let bcf_lines: Vec<&str> = bcf_as_vcf.lines().collect();
        assert_eq!(bcf_lines.len(), 5);
        assert!(
            bcf_lines[0].ends_with(
                "\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|1:50:30:.:15,15:0.5:600,0,580:PASS:950\t0/0:45:29:25:.:.:0,45,450:PASS:."
            )
        );
        assert!(
            bcf_lines[1].ends_with(
                "\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:12:5:.:3,2:0.4:120,0,100:LowQual\t0/0:15:5:5:.:.:0,15,150:PASS"
            )
        );
        assert!(
            bcf_lines[3].starts_with(
                "chr1\t3400\t.\tC\tCA\t45\tHomopolymer\tDP=46;NS=2;AN=4;AC=1;AF=0.25;AQ=380;UNCALLED=CAA\t"
            )
        );
        assert!(
            bcf_lines[4].ends_with(
                "\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:45:30:.:15,15:0.5:500,0,480:PASS\t./.:.:.:.:.:.:0,0,0:."
            )
        );

        Ok(())
    }

    #[test]
    fn test_spanning_deletions_across_window_boundaries_in_vcf_and_bcf() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");
        let vcf_out_path = dir.path().join("spanning_cohort.vcf.gz");
        let bcf_out_path = dir.path().join("spanning_cohort.bcf");

        // Test both same-window and cross-window overlapping alleles (with window_size = 1000):
        // 1. Same-window overlap (Window 0: 1..=1000):
        //    - S1 has a 3bp deletion at chr1:500 (REF=ACGT, ALT=A, spans 500..=503, GT=0|1, PS=500)
        //    - S2 has RefBlock 1..=501, SNP at chr1:502 (REF=G, ALT=T, GT=0/1), RefBlock 503..=998
        // 2. Cross-window overlap (crossing boundary 1000 -> 1001):
        //    - S1 has a 4bp deletion at chr1:999 (REF=ACGTA, ALT=A, spans 999..=1003, GT=1/1)
        //    - S2 has RefBlock 503..=1001, SNP at chr1:1002 in Window 1 (REF=T, ALT=C, GT=0/1), RefBlock 1003..=2000
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=2000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
chr1\t500\t.\tACGT\tA,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t0|1:48:30:15,15,0:0.5,0:400,0,380,420,430,900:500
chr1\t504\t.\tN\t<*>\t0\t.\tEND=998\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
chr1\t999\t.\tACGTA\tA,<*>\t80.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:28:0,28,0:1,0:800,80,0,820,90,990
chr1\t1004\t.\tN\t<*>\t0\t.\tEND=2000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
";

        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=2000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=501\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
chr1\t502\t.\tG\tT,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:26:13,13,0:0.5,0:350,0,320,400,380,900
chr1\t503\t.\tN\t<*>\t0\t.\tEND=1001\tGT:DP:GQ:MIN_DP:PL\t0/0:32:48:29:0,48,480
chr1\t1002\t.\tT\tC,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:46:24:12,12,0:0.5,0:360,0,340,410,390,900
chr1\t1003\t.\tN\t<*>\t0\t.\tEND=2000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
";

        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;

        for out_path in [&vcf_out_path, &bcf_out_path] {
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone()],
                output_vcf: out_path.clone(),
                base_pvcf: None,
                index_format: OutputIndexFormat::Tbi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config: FilterConfig::default(),
                macro_region_size: 10_000,
                window_size: 1_000,
                max_memtable_mb: 32,
                verbose: false,
                io_config: IoConfig::default(),
            };
            let stats = run_merge_pipeline(&cfg)?;
            assert_eq!(stats.total_variant_sites, 4);
        }

        let mut raw_reader = bgzf::io::Reader::new(File::open(&vcf_out_path)?);
        let mut raw_text = String::new();
        raw_reader.read_to_string(&mut raw_text)?;
        let lines: Vec<&str> = raw_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(lines.len(), 4);

        // 1. chr1:500 (S1=0|1 deletion ACGT->A, S2=0/0 bridged across SNP at 502)
        assert_eq!(
            lines[0],
            "chr1\t500\t.\tACGT\tA\t60.0\tPASS\tDP=56;NS=2;AN=4;AC=1;AF=0.25;AQ=400\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|1:48:30:.:15,15:0.5:400,0,380:PASS:500\t0/0:45:26:26:.:.:0,48,480:PASS:."
        );
        // 2. chr1:502 (ALT=T,*, S1=0|2 spanning deletion with PS=500, S2=0/1 T)
        assert_eq!(
            lines[1],
            "chr1\t502\t.\tG\tT,*\t50.0\tPASS\tDP=56;NS=2;AN=4;AC=1,1;AF=0.25,0.25;AQ=350,400\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|2:48:30:.:15,0,15:0,0.5:400,420,900,0,430,380:PASS:500\t0/1:45:26:.:13,13,0:0.5,0:350,0,320,400,380,900:PASS:."
        );
        // 3. chr1:999 (crosses boundary 1000->1001: S1=1/1 deletion ACGTA->A, S2=0/0)
        assert_eq!(
            lines[2],
            "chr1\t999\t.\tACGTA\tA\t80.0\tPASS\tDP=60;NS=2;AN=4;AC=2;AF=0.5;AQ=800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1/1:60:28:.:0,28:1:800,80,0:PASS\t0/0:48:32:29:.:.:0,48,480:PASS"
        );
        // 4. chr1:1002 in Window 1 (ALT=C,*, S1=2/2 spanning deletion from Window 0, S2=0/1 C)
        assert_eq!(
            lines[3],
            "chr1\t1002\t.\tT\tC,*\t55.0\tPASS\tDP=52;NS=2;AN=4;AC=1,2;AF=0.25,0.5;AQ=360,800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t2/2:60:28:.:0,0,28:0,1:800,820,990,80,90,0:PASS\t0/1:46:24:.:12,12,0:0.5,0:360,0,340,410,390,900:PASS"
        );

        // Verify BCF2 output decodes identically via noodles::bcf::io::Reader
        let mut bcf_reader = noodles::bcf::io::Reader::new(File::open(&bcf_out_path)?);
        let bcf_header = bcf_reader.read_header()?;
        let mut bcf_reencoded = Vec::new();
        {
            use noodles::vcf::variant::io::Write as _;
            let mut vcf_writer = noodles::vcf::io::Writer::new(&mut bcf_reencoded);
            for res in bcf_reader.records() {
                let rec = res?;
                let rec_buf =
                    noodles::vcf::variant::RecordBuf::try_from_variant_record(&bcf_header, &rec)?;
                vcf_writer.write_variant_record(&bcf_header, &rec_buf)?;
            }
        }
        let bcf_as_vcf = String::from_utf8(bcf_reencoded)?;
        let bcf_lines: Vec<&str> = bcf_as_vcf.lines().collect();
        assert_eq!(bcf_lines.len(), 4);
        assert!(bcf_lines[1].starts_with(
            "chr1\t502\t.\tG\tT,*\t50\tPASS\tDP=56;NS=2;AN=4;AC=1,1;AF=0.25,0.25;AQ=350,400\t"
        ));
        assert!(bcf_lines[3].starts_with(
            "chr1\t1002\t.\tT\tC,*\t55\tPASS\tDP=52;NS=2;AN=4;AC=1,2;AF=0.25,0.5;AQ=360,800\t"
        ));

        // Now verify `spanning_deletions: false` (`--no-spanning-deletions`) omits `*`
        let no_span_vcf = dir.path().join("no_spanning_cohort.vcf.gz");
        let no_span_cfg = MergeConfig {
            input_gvcfs: vec![s1_path, s2_path],
            output_vcf: no_span_vcf.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::None,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig {
                spanning_deletions: false,
                ..FilterConfig::default()
            },
            macro_region_size: 10_000,
            window_size: 1_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };
        let no_span_stats = run_merge_pipeline(&no_span_cfg)?;
        assert_eq!(no_span_stats.total_variant_sites, 4);

        let mut ns_reader = bgzf::io::Reader::new(File::open(&no_span_vcf)?);
        let mut ns_text = String::new();
        ns_reader.read_to_string(&mut ns_text)?;
        let ns_lines: Vec<&str> = ns_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(ns_lines.len(), 4);
        assert!(ns_lines[1].starts_with("chr1\t502\t.\tG\tT\t50.0\tPASS\tDP=56;NS=2;AN=4;AC=1;AF=0.25;AQ=350\t"));
        assert!(ns_lines[3].starts_with("chr1\t1002\t.\tT\tC\t55.0\tPASS\tDP=52;NS=2;AN=4;AC=1;AF=0.25;AQ=360\t"));
        assert!(!ns_lines[1].contains('*'));
        assert!(!ns_lines[3].contains('*'));

        Ok(())
    }

    #[test]
    fn test_pvcf_incremental_update_strategy1_exact_and_strategy3_fast() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");
        let s3_path = dir.path().join("S3.g.vcf.gz");
        let s4_clean_path = dir.path().join("S4_clean.g.vcf.gz");

        // Window size = 1000 bp:
        // - Window 0 (1..=1000):
        //   * pos=500: S1 has 0/1 A->G; S2 has RefBlock; S3 has RefBlock -> CLEAN site
        //   * pos=998..=1001: S1 has 0/1 3bp deletion ACGT->A spanning across window boundary!
        // - Window 1 (1001..=2000):
        //   * pos=1001: S2 has 0/1 C->T (overlapping S1's spanning deletion * -> ALT=T,*) -> CLEAN site for S3 RefBlock
        //   * pos=1500: S1 has 0/1 G->A; S2 has RefBlock; S3 introduces novel allele G->C -> DIRTY allele-expansion site!
        // - Window 2 (2001..=3000):
        //   * pos=2500: S1 & S2 have RefBlocks; S3 introduces brand-new site T->G -> DIRTY new site!
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=4000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
chr1\t500\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:500,0,480,550,520,990
chr1\t501\t.\tN\t<*>\t0\t.\tEND=997\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
chr1\t998\t.\tACGT\tA,<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:32:16,16,0:0.5,0:650,0,620,700,680,990
chr1\t1002\t.\tN\t<*>\t0\t.\tEND=1499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,50,500
chr1\t1500\t.\tG\tA,C,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:28:14,14,0,0:0.5,0,0:550,0,520,580,560,990,610,600,980,990
chr1\t1501\t.\tN\t<*>\t0\t.\tEND=3000\tGT:DP:GQ:MIN_DP:PL\t0/0:34:52:29:0,55,550
";

        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=4000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=1000\tGT:DP:GQ:MIN_DP:PL\t0/0:26:42:22:0,42,420
chr1\t1001\t.\tC\tT,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:600,0,580,640,620,990
chr1\t1002\t.\tN\t<*>\t0\t.\tEND=3000\tGT:DP:GQ:MIN_DP:PL\t0/0:28:46:24:0,46,460
";

        let s3_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=4000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr1\t1\t.\tN\t<*>\t0\t.\tEND=1499\tGT:DP:GQ:MIN_DP:PL\t0/0:32:50:27:0,50,500
chr1\t1500\t.\tG\tC,<*>\t72.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:54:36:18,18,0:0.5,0:720,0,690,760,740,990
chr1\t1501\t.\tN\t<*>\t0\t.\tEND=2499\tGT:DP:GQ:MIN_DP:PL\t0/0:31:48:25:0,48,480
chr1\t2500\t.\tT\tG,<*>\t80.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:40:0,40,0:1,0:800,120,0,840,140,990
";

        let s4_clean_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=4000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS4
chr1\t1\t.\tN\t<*>\t0\t.\tEND=499\tGT:DP:GQ:MIN_DP:PL\t0/0:24:40:20:0,40,400
chr1\t500\t.\tA\tG,<*>\t48.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:44:28:14,14,0:0.5,0:480,0,450,520,500,990
chr1\t501\t.\tN\t<*>\t0\t.\tEND=3000\tGT:DP:GQ:MIN_DP:PL\t0/0:24:40:20:0,40,400
";

        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;
        write_indexed_gvcf_from_str(&s3_path, s3_vcf)?;
        write_indexed_gvcf_from_str(&s4_clean_path, s4_clean_vcf)?;

        // 1. Build base 2-sample cohort in both .vcf.gz and .bcf formats
        let base_vcf_path = dir.path().join("base_2.vcf.gz");
        let base_bcf_path = dir.path().join("base_2.bcf");
        for out_path in [&base_vcf_path, &base_bcf_path] {
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone()],
                output_vcf: out_path.clone(),
                base_pvcf: None,
                index_format: OutputIndexFormat::Tbi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config: FilterConfig::default(),
                macro_region_size: 4_000,
                window_size: 1_000,
                max_memtable_mb: 32,
                verbose: false,
                io_config: IoConfig::default(),
            };
            let stats = run_merge_pipeline(&cfg)?;
            assert_eq!(stats.total_variant_sites, 4);
        }

        // 2. Full 3-sample merge from scratch (ground truth)
        let full_vcf_path = dir.path().join("full_3.vcf.gz");
        let full_bcf_path = dir.path().join("full_3.bcf");
        for out_path in [&full_vcf_path, &full_bcf_path] {
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone(), s3_path.clone()],
                output_vcf: out_path.clone(),
                base_pvcf: None,
                index_format: OutputIndexFormat::Tbi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config: FilterConfig::default(),
                macro_region_size: 4_000,
                window_size: 1_000,
                max_memtable_mb: 32,
                verbose: false,
                io_config: IoConfig::default(),
            };
            let stats = run_merge_pipeline(&cfg)?;
            assert_eq!(stats.total_variant_sites, 5);
        }

        // 3. Strategy 1: Incremental update from base_2 + [S1, S2, S3] (both VCF.GZ and BCF)
        let inc_vcf_path = dir.path().join("inc_3.vcf.gz");
        let inc_bcf_path = dir.path().join("inc_3.bcf");
        for (base_path, inc_path) in [
            (&base_vcf_path, &inc_vcf_path),
            (&base_bcf_path, &inc_bcf_path),
        ] {
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone(), s3_path.clone()],
                output_vcf: inc_path.clone(),
                base_pvcf: Some(base_path.clone()),
                index_format: OutputIndexFormat::Tbi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config: FilterConfig::default(),
                macro_region_size: 4_000,
                window_size: 1_000,
                max_memtable_mb: 32,
                verbose: false,
                io_config: IoConfig::default(),
            };
            let stats = run_merge_pipeline(&cfg)?;
            assert_eq!(stats.num_samples, 3);
            assert_eq!(stats.total_variant_sites, 5);
        }

        let read_vcf_text = |path: &std::path::Path| -> Result<String> {
            let mut r = bgzf::io::Reader::new(File::open(path)?);
            let mut txt = String::new();
            r.read_to_string(&mut txt)?;
            Ok(txt)
        };
        assert_eq!(
            read_vcf_text(&inc_vcf_path)?,
            read_vcf_text(&full_vcf_path)?
        );

        // Verify BCF Strategy 1 matches full 3-sample BCF record-for-record
        let read_bcf_as_lines = |path: &std::path::Path| -> Result<Vec<String>> {
            use noodles::vcf::variant::io::Write as _;
            let mut reader = noodles::bcf::io::Reader::new(File::open(path)?);
            let header = reader.read_header()?;
            let mut out = Vec::new();
            {
                let mut writer = noodles::vcf::io::Writer::new(&mut out);
                for res in reader.records() {
                    let rec = res?;
                    let rec_buf =
                        noodles::vcf::variant::RecordBuf::try_from_variant_record(&header, &rec)?;
                    writer.write_variant_record(&header, &rec_buf)?;
                }
            }
            Ok(String::from_utf8(out)?
                .lines()
                .map(str::to_string)
                .collect())
        };
        assert_eq!(
            read_bcf_as_lines(&inc_bcf_path)?,
            read_bcf_as_lines(&full_bcf_path)?
        );

        // 4. Clean-window only update: S4 only carries existing alleles/RefBlocks -> zero reads on S1/S2!
        let clean_only_out = dir.path().join("clean_only_3.vcf.gz");
        let clean_only_cfg = MergeConfig {
            input_gvcfs: vec![s4_clean_path.clone()],
            output_vcf: clean_only_out.clone(),
            base_pvcf: Some(base_vcf_path.clone()),
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 4_000,
            window_size: 1_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        };
        let clean_only_stats = run_merge_pipeline(&clean_only_cfg)?;
        assert_eq!(clean_only_stats.num_samples, 3);
        assert_eq!(clean_only_stats.total_variant_sites, 4);

        let full_clean_only = dir.path().join("full_clean_only_3.vcf.gz");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![s1_path, s2_path, s4_clean_path],
            output_vcf: full_clean_only.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 4_000,
            window_size: 1_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        })?;
        assert_eq!(
            read_vcf_text(&clean_only_out)?,
            read_vcf_text(&full_clean_only)?
        );

        // 5. Strategy 3 (Fast pVCF-Only Update Mode): pass ONLY S3.g.vcf.gz with --pVCF base_2.vcf.gz
        let fast_out = dir.path().join("fast_3.vcf.gz");
        let fast_stats = run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![s3_path],
            output_vcf: fast_out.clone(),
            base_pvcf: Some(base_vcf_path),
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 4_000,
            window_size: 1_000,
            max_memtable_mb: 32,
            verbose: false,
            io_config: IoConfig::default(),
        })?;
        assert_eq!(fast_stats.num_samples, 3);
        assert_eq!(fast_stats.total_variant_sites, 5);

        let fast_text = read_vcf_text(&fast_out)?;
        let fast_lines: Vec<&str> = fast_text.lines().filter(|l| !l.starts_with('#')).collect();
        let full_text = read_vcf_text(&full_vcf_path)?;
        let full_lines: Vec<&str> = full_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(fast_lines.len(), 5);
        // Clean sites (pos 500, 998, 1001) match full merge 100% identically!
        assert_eq!(fast_lines[0], full_lines[0]);
        assert_eq!(fast_lines[1], full_lines[1]);
        assert_eq!(fast_lines[2], full_lines[2]);
        // Allele-expanded site (pos 1500): S1 had uncalled candidate C in S1.g.vcf.gz (which was pruned to UNCALLED=C in base_2),
        // and S2 was a RefBlock whose PLs expand identically to full merge!
        assert!(fast_lines[3].starts_with("chr1\t1500\t.\tG\tA,C\t72.0\tPASS\tDP=92;NS=3;AN=6;AC=1,1;AF=0.1667,0.1667;AQ=550,720\t"));
        assert!(fast_lines[3].contains("\t0/0:46:28:24:.:.:0,46,460,46,460,460:PASS\t"));
        assert!(fast_lines[3].ends_with("\t0/2:54:36:.:18,0,18:0,0.5:720,760,990,0,740,690:PASS"));
        // Brand-new site (pos 2500): S1 and S2 are missing (./.), S3 is 1/1 -> NS=1, AN=2, AC=2
        assert_eq!(
            fast_lines[4],
            "chr1\t2500\t.\tT\tG\t80.0\tPASS\tDP=40;NS=1;AN=2;AC=2;AF=1;AQ=800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t./.:.:.:.:.:.:0,0,0:.\t./.:.:.:.:.:.:0,0,0:.\t1/1:60:40:.:0,40:1:800,120,0:PASS"
        );

        Ok(())
    }

    #[test]
    fn test_streaming_matches_indexed_bit_for_bit_across_batch_boundaries_and_missing_contigs()
    -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("HG001.g.vcf.gz");
        let s2_path = dir.path().join("HG002.g.vcf.gz");
        let s3_path = dir.path().join("HG003.g.vcf.gz");

        // HG001: RefBlock 1..=130000 spanning 3 consecutive 50kb batches, plus SNP on chr1:130001 and chr2:1000.
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=150000>
##contig=<ID=chr2,length=50000>
##contig=<ID=chr3,length=50000>
##contig=<ID=chrEmpty,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001
chr1\t1\t.\tN\t<*>\t0\t.\tEND=130000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t130001\t.\tC\tT,<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:52:34:17,17,0:0.5,0:650,0,610,680,640,990
chr1\t130002\t.\tA\t<*>\t0\t.\tEND=150000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr2\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr2\t1000\t.\tA\tG,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:32:16,16,0:0.5,0:550,0,520,600,580,990
chr2\t1001\t.\tC\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
chr3\t1\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:32:50:28:0,60,600
";

        // HG002: deletion at chr1:49999 (49999..=50003) crossing Batch 1 -> Batch 2 boundary,
        // completely missing chr2, and carrying a SNP on chr3:2500.
        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=150000>
##contig=<ID=chr2,length=50000>
##contig=<ID=chr3,length=50000>
##contig=<ID=chrEmpty,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002
chr1\t1\t.\tN\t<*>\t0\t.\tEND=49998\tGT:DP:GQ:MIN_DP:PL\t0/0:25:40:20:0,50,500
chr1\t49999\t.\tACGTA\tA,<*>\t72.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:720,0,680,750,710,990
chr1\t50004\t.\tG\t<*>\t0\t.\tEND=150000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr3\t1\t.\tN\t<*>\t0\t.\tEND=2499\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
chr3\t2500\t.\tG\tA,<*>\t62.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:620,0,580,650,610,990
chr3\t2501\t.\tT\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
";

        // HG003: SNP at chr1:50002 (Batch 2), overlapped by HG002's Batch-1 deletion -> spanning '*'.
        let s3_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=150000>
##contig=<ID=chr2,length=50000>
##contig=<ID=chr3,length=50000>
##contig=<ID=chrEmpty,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG003
chr1\t1\t.\tN\t<*>\t0\t.\tEND=50001\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:30:0,65,650
chr1\t50002\t.\tT\tG,<*>\t90.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:40:0,40,0:1,0:900,120,0,900,120,900
chr1\t50003\t.\tA\t<*>\t0\t.\tEND=150000\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:30:0,65,650
chr2\t1\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:35:50:30:0,70,700
chr3\t1\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:35:50:30:0,70,700
";

        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;
        write_indexed_gvcf_from_str(&s3_path, s3_vcf)?;

        let indexed_cfg = IoConfig {
            mode: IoMode::Indexed,
            read_buffer_kb: Some(4),
            io_concurrency: Some(0),
            io_threads: None,
            compute_threads: None,
            read_ahead_blocks: Some(0),
            prefetch_batches: 0,
            async_writer: false,
            compression_level: DEFAULT_BGZF_COMPRESSION_LEVEL,
            ..IoConfig::default()
        };
        let stream_ring_cfg = IoConfig {
            mode: IoMode::Stream,
            read_buffer_kb: Some(4),
            io_concurrency: Some(2),
            io_threads: Some(2),
            compute_threads: Some(2),
            read_ahead_blocks: Some(3),
            prefetch_batches: 1,
            async_writer: true,
            compression_level: DEFAULT_BGZF_COMPRESSION_LEVEL,
            ..IoConfig::default()
        };
        let stream_sync_cfg = IoConfig {
            mode: IoMode::Stream,
            read_buffer_kb: Some(4),
            io_concurrency: Some(2),
            io_threads: Some(2),
            compute_threads: Some(2),
            read_ahead_blocks: Some(0),
            prefetch_batches: 1,
            async_writer: true,
            compression_level: DEFAULT_BGZF_COMPRESSION_LEVEL,
            ..IoConfig::default()
        };

        let run_with_io = |out_name: &str, io_config: IoConfig| -> Result<(PathBuf, MergeStats)> {
            let out_path = dir.path().join(out_name);
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone(), s3_path.clone()],
                output_vcf: out_path.clone(),
                base_pvcf: None,
                index_format: OutputIndexFormat::Tbi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config: FilterConfig::default(),
                macro_region_size: 50_000,
                window_size: 50_000,
                max_memtable_mb: 32,
                verbose: false,
                io_config,
            };
            let stats = run_merge_pipeline(&cfg)?;
            Ok((out_path, stats))
        };

        let read_bgzf_bytes = |path: &std::path::Path| -> Result<Vec<u8>> {
            let mut reader = bgzf::io::Reader::new(File::open(path)?);
            let mut bytes = Vec::new();
            reader.read_to_end(&mut bytes)?;
            Ok(bytes)
        };

        let (indexed_vcf_path, indexed_vcf_stats) =
            run_with_io("indexed.vcf.gz", indexed_cfg)?;
        let indexed_vcf = String::from_utf8(read_bgzf_bytes(&indexed_vcf_path)?)?;

        for (name, stream_cfg) in [
            ("stream_ring.vcf.gz", stream_ring_cfg),
            ("stream_sync.vcf.gz", stream_sync_cfg),
        ] {
            let (stream_vcf_path, stream_vcf_stats) = run_with_io(name, stream_cfg)?;
            let stream_vcf = String::from_utf8(read_bgzf_bytes(&stream_vcf_path)?)?;
            assert_eq!(stream_vcf, indexed_vcf);
            assert_eq!(indexed_vcf_stats.total_variant_sites, 5);
            assert_eq!(stream_vcf_stats.total_variant_sites, 5);
            assert_eq!(stream_vcf_stats.total_seeks, 0);
            assert!(stream_vcf_stats.total_pread_calls > 0);
            assert!(stream_vcf_stats.total_pread_bytes > 0);
        }
        assert!(indexed_vcf_stats.total_seeks > 0);

        let chr1_50002_line = indexed_vcf
            .lines()
            .find(|l| l.starts_with("chr1\t50002\t"))
            .expect("expected chr1:50002 line");
        assert!(
            chr1_50002_line.contains("\tT\tG,*\t") || chr1_50002_line.contains("\tT\t*,G\t"),
            "expected spanning '*' allele across batch boundary at chr1:50002, got: {chr1_50002_line}"
        );

        let (indexed_bcf_path, indexed_bcf_stats) = run_with_io("indexed.bcf", indexed_cfg)?;
        let (stream_bcf_path, stream_bcf_stats) =
            run_with_io("stream_ring.bcf", stream_ring_cfg)?;
        let indexed_bcf_bytes = read_bgzf_bytes(&indexed_bcf_path)?;
        let stream_bcf_bytes = read_bgzf_bytes(&stream_bcf_path)?;
        assert_eq!(stream_bcf_bytes, indexed_bcf_bytes);
        assert_eq!(indexed_bcf_stats.total_variant_sites, 5);
        assert_eq!(stream_bcf_stats.total_variant_sites, 5);
        assert_eq!(stream_bcf_stats.total_seeks, 0);

        Ok(())
    }

    #[test]
    fn test_streaming_out_of_order_contigs_falls_back_to_indexed() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");

        // S1 stores chr1 then chr2; S2 stores chr2 then chr1 (non-monotonic cohort contig order).
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##contig=<ID=chr2,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1000\t.\tA\tG,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:32:16,16,0:0.5,0:550,0,520,600,580,990
chr2\t1\t.\tN\t<*>\t0\t.\tEND=100000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
";
        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr2,length=100000>
##contig=<ID=chr1,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr2\t2000\t.\tC\tT,<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:55:36:0,36,0:1,0:650,100,0,650,100,650
chr1\t1\t.\tN\t<*>\t0\t.\tEND=100000\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
";
        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;

        let run_cfg = |out_name: &str, mode: IoMode| -> Result<(String, MergeStats)> {
            let out_path = dir.path().join(out_name);
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone()],
                output_vcf: out_path.clone(),
                base_pvcf: None,
                index_format: OutputIndexFormat::Tbi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config: FilterConfig::default(),
                macro_region_size: 100_000,
                window_size: 100_000,
                max_memtable_mb: 32,
                verbose: false,
                io_config: IoConfig {
                    mode,
                    ..IoConfig::default()
                },
            };
            let stats = run_merge_pipeline(&cfg)?;
            let mut reader = bgzf::io::Reader::new(File::open(&out_path)?);
            let mut text = String::new();
            reader.read_to_string(&mut text)?;
            Ok((text, stats))
        };

        let (auto_vcf, auto_stats) = run_cfg("auto.vcf.gz", IoMode::Auto)?;
        let (indexed_vcf, indexed_stats) = run_cfg("indexed.vcf.gz", IoMode::Indexed)?;
        assert_eq!(auto_vcf, indexed_vcf);
        assert_eq!(auto_stats.total_variant_sites, 2);
        assert_eq!(
            auto_stats.total_variant_sites,
            indexed_stats.total_variant_sites
        );
        assert!(auto_stats.total_seeks > 0);

        Ok(())
    }

    #[test]
    fn test_sort_streams_for_ingest_low_buf_then_ewma_then_sample_idx() {
        // Items are popped from the tail of the Vec (`pop()`), so highest-priority item must be LAST.
        // Low-buf (< 512 KiB) pops first (smallest buf first), then highest EWMA first, then smallest sample_idx.
        let mut items = vec![
            (0usize, 2_000_000usize),
            (1usize, 2_000_000usize),
            (2usize, 100_000usize),
            (3usize, 2_000_000usize),
            (4usize, 0usize),
        ];
        let ewma = [5_000u64, 50_000, 100, 5_000, 10];
        sort_streams_for_ingest(&mut items, |&b| b, Some(&ewma));

        let pop_order: Vec<usize> = items.iter().rev().map(|&(idx, _)| idx).collect();
        assert_eq!(pop_order, vec![4, 2, 1, 0, 3]);

        // Batch 0 tie-break when all EWMA = 0 and buffers are full -> ascending sample_idx pops first
        let mut batch0 = vec![(0, 2_000_000), (1, 2_000_000), (2, 2_000_000)];
        sort_streams_for_ingest(&mut batch0, |&b| b, None);
        let pop0: Vec<usize> = batch0.iter().rev().map(|&(idx, _)| idx).collect();
        assert_eq!(pop0, vec![0, 1, 2]);
    }

    #[test]
    fn test_split_regions_for_batch_budget_coalesces_30mb_stubs() {
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr4".to_string(),
            length: Some(120_000_000),
        }];
        let macro_regions = plan_macro_regions_with_targets(&contigs, 30_000_000, 100_000, None);
        assert_eq!(macro_regions.len(), 4);

        // 1,200 total windows / 11 windows/batch = 109 x 11-window regions + 1 x 1-window tail
        // (zero mid-contig 300 % 11 = 3-window stubs!)
        let split = split_regions_for_batch_budget(&macro_regions, 11);
        let batches = build_macro_batches(&split, 11);
        assert_eq!(batches.len(), 110);
        for b in &batches[..109] {
            let wins: usize = b
                .iter()
                .map(|r| {
                    let (sw, ew) = r.window_id_range();
                    (ew - sw + 1) as usize
                })
                .sum();
            assert_eq!(wins, 11);
        }
        let (sw, ew) = batches[109][0].window_id_range();
        assert_eq!(ew - sw + 1, 1);
    }

    #[test]
    fn test_auto_sizing_1000_plus_samples_and_cgroup_cap() {
        assert_eq!(est_bytes_per_sample_window(100_000), 256 * 1024);
        assert_eq!(est_bytes_per_sample_window(50_000), 128 * 1024);
        assert_eq!(est_bytes_per_sample_window(25_000), 64 * 1024);
        assert_eq!(est_bytes_per_sample_window(1), 16 * 1024);

        assert_eq!(auto_window_size_for_cohort(10), 100_000);
        assert_eq!(auto_window_size_for_cohort(365), 100_000);
        assert_eq!(auto_window_size_for_cohort(499), 100_000);
        assert_eq!(auto_window_size_for_cohort(500), 50_000);
        assert_eq!(auto_window_size_for_cohort(1200), 50_000);
        assert_eq!(auto_window_size_for_cohort(1500), 25_000);

        // <= 500 samples stays at 256 MiB default
        assert_eq!(auto_memtable_mb_with_limit(365, 100_000, None), 256);
        // 1,200 samples @ 50kb -> 1200 * 128KiB * 2 = 300 MiB -> rounds to 320 MiB (> 1 win = 150 MiB)
        assert_eq!(auto_memtable_mb_with_limit(1200, 50_000, None), 320);
        // 4,000 samples @ 25kb -> 4000 * 64KiB * 2 = 500 MiB -> rounds to 512 MiB
        assert_eq!(auto_memtable_mb_with_limit(4000, 25_000, None), 512);
        // Cgroup cap at 2 GiB (limit_mb / 8 = 256) caps large cohort memtable
        assert_eq!(
            auto_memtable_mb_with_limit(4000, 25_000, Some(2 * 1024 * 1024 * 1024)),
            256
        );
        // Cgroup 64 GiB leaves 512 MiB uncapped
        assert_eq!(
            auto_memtable_mb_with_limit(4000, 25_000, Some(64 * 1024 * 1024 * 1024)),
            512
        );
    }

    #[test]
    fn test_wavefront_matches_sync_across_many_batches_and_windows() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");

        let mut s1 = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=200000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        );
        let mut s2 = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=200000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n",
        );

        let mut cur = 1u32;
        for w in 0..16u32 {
            let var_pos = cur + 200 + (w * 37);
            if w % 3 != 1 {
                if var_pos > cur {
                    s1.push_str(&format!(
                        "chr1\t{}\t.\tA\t<*>\t0\t.\tEND={}\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:45:24:26:0,50,500\n",
                        cur, var_pos - 1
                    ));
                }
                s1.push_str(&format!(
                    "chr1\t{}\t.\tC\tT,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:500,0,480,550,530,990\n",
                    var_pos
                ));
                cur = var_pos + 1;
            }
            let block_end = (w + 1) * 10_000;
            if cur <= block_end {
                s1.push_str(&format!(
                    "chr1\t{}\t.\tG\t<*>\t0\t.\tEND={}\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:45:24:26:0,50,500\n",
                    cur, block_end
                ));
                cur = block_end + 1;
            }
        }
        s2.push_str(
            "chr1\t1\t.\tA\t<*>\t0\t.\tEND=160000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:42:22:24:0,48,480\n",
        );

        write_indexed_gvcf_from_str(&s1_path, &s1)?;
        write_indexed_gvcf_from_str(&s2_path, &s2)?;

        let run_bcf = |name: &str, io_config: IoConfig| -> Result<(Vec<u8>, MergeStats)> {
            let out_path = dir.path().join(name);
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone()],
                output_vcf: out_path.clone(),
                base_pvcf: None,
                index_format: OutputIndexFormat::Csi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config: FilterConfig::default(),
                macro_region_size: 40_000,
                window_size: 10_000,
                max_memtable_mb: 32,
                verbose: false,
                io_config,
            };
            let stats = run_merge_pipeline(&cfg)?;
            let mut reader = bgzf::io::Reader::new(File::open(&out_path)?);
            let mut bytes = Vec::new();
            reader.read_to_end(&mut bytes)?;
            Ok((bytes, stats))
        };

        let sync_cfg = IoConfig {
            prefetch_batches: 0,
            async_writer: false,
            ..IoConfig::default()
        };
        let wavefront_shared_cfg = IoConfig {
            prefetch_batches: 1,
            async_writer: true,
            io_threads: None,
            compute_threads: None,
            ..IoConfig::default()
        };

        let (sync_bytes, sync_stats) = run_bcf("sync.bcf", sync_cfg)?;
        let (wf_bytes, wf_stats) = run_bcf("wavefront.bcf", wavefront_shared_cfg)?;
        assert_eq!(sync_bytes, wf_bytes);
        assert_eq!(sync_stats.total_variant_sites, wf_stats.total_variant_sites);
        assert!(sync_stats.total_variant_sites > 0);
        assert!(!IoConfig::default().output_sync_file_range);

        Ok(())
    }
}
