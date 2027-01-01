pub mod export;
pub mod genotyper;
pub mod index;
pub mod norm;
pub mod parser;
pub mod pl;
pub mod ploidy;
pub mod pvcf;
pub mod schema;
pub mod store;
pub mod unifier;
pub mod writer;

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicU8, AtomicU64, AtomicUsize, Ordering};
use std::time::Instant;

use anyhow::{Context, Result, bail};
use rayon::prelude::*;

use crate::genotyper::{
    DefaultDeepVariantAggregator, FilterConfig, MergedSiteRecord, VariantIdMode,
    genotype_window_with_config,
};
use crate::index::MacroRegion;
use crate::index::{
    ContigInfo, IoCounters, RingPrefetcher, RingReaderStats, STREAM_SPAN_COALESCE_GAP_BYTES,
    SampleDataset, SampleStreamState, TargetInterval, TargetRegions, load_cohort_metadata_full,
    overlaps_sorted_intervals, plan_macro_regions_with_targets, plan_sample_stream_spans,
    read_sample_intervals, read_sample_macro_region, read_sample_sub_region_with_options,
    resolve_window_emit_targets, samples_are_monotonically_ordered,
};
use crate::norm::{NormWindowSpec, normalize_window_table_in_place, open_and_validate_fasta};
use crate::ploidy::{ContigPloidyContext, ContigPloidyKind, PloidyConfig};
use crate::pvcf::{
    BasePvcfDataset, classify_window_dirty_intervals, preserve_base_pvcf_uncalled_alts,
    read_pvcf_macro_region, synthesize_existing_sample_window_buffer,
    update_clean_sites_with_new_samples,
};
use crate::schema::PackedWindowBuffer;
use crate::store::{
    AsyncStoreWriter, EncodedTileBatch, PrefetchedRegionTiles, StoreOptions, StoreReader,
    StoreSampleInput, StoreWriteBatchTiming, StoreWriter, recommended_store_prefetch_depth,
    recommended_store_writer_queue_depth, same_file_path,
};
use crate::unifier::{UnifiedSite, UnifiedWindow, is_qualifying_variant, unify_window_sites_with_carriers};
use crate::writer::{
    CohortVcfWriter, DEFAULT_BGZF_COMPRESSION_LEVEL, EncodedWindowChunk, OutputIndexFormat,
    WriterBatchTiming, adaptive_site_par_chunk_size, bgzf_compression_level,
    encode_indexed_window_records_for_format_with_options, encode_site_slice_indexed_for_format,
};

/// Maximum coordinate supported by the Tabix (`.tbi`) linear/binning index ($2^{29}$ bp).
pub const TABIX_MAX_CONTIG_LEN: u32 = 1 << 29;

/// Input reading strategy for Phase 1 cohort gVCF ingestion.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum IoMode {
    /// Automatically sort `--regions`/`-r`/`-R` into cohort VCF order and stream all
    /// whole-genome and targeted passes through `RingPrefetcher` when input gVCFs have
    /// monotonically ordered contigs (scoped to targeted contigs when `--regions`/`-r`/`-R` is
    /// set); warns and falls back to `.tbi`/`.csi` indexed reads when non-monotonic.
    #[default]
    Auto,
    /// Prefer asynchronous ring streaming for whole-genome and `--regions`/`-r`/`-R` passes
    /// (warns and falls back to indexed when gVCFs have non-monotonic contig orders — scoped to
    /// targeted contigs when `--regions`/`-r`/`-R` is set — or ring read-ahead is disabled).
    Stream,
    /// Force per-batch `.tbi`/`.csi` indexed reads.
    Indexed,
}

/// Configurable I/O, buffering, and concurrency parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IoConfig {
    /// Input reading strategy (`Auto`, `Stream`, or `Indexed`).
    pub mode: IoMode,
    /// Per-sample sequential read buffer size in KiB (`None` = auto: 4096 KiB in stream mode,
    /// or stripe-aligned power-of-two in `64..=4096 KiB` when `memory_budget_bytes` is set; `64 KiB` in indexed mode).
    pub read_buffer_kb: Option<usize>,
    /// Adaptive streaming I/O concurrency (`false` = default fixed `min(threads, samples)` ring readers;
    /// `true` = opt-in dynamic scaling from `min(threads, samples)` up to `2 * min(threads, samples)`
    /// while bounded by wall-clock throughput and stepping down on sustained congestion).
    pub adaptive_io: bool,
    /// Per-sample asynchronous read-ahead ring buffer depth in blocks of `read_buffer_kb`
    /// (`None` = auto: `1` block in stream mode, or scaled within `memory_budget_bytes` when set; `Some(0)` = indexed path).
    pub read_ahead_blocks: Option<usize>,
    /// BGZF output compression level (`0` = uncompressed BGZF, `1` = fastest, `4` = fast default, up to `9`).
    pub compression_level: u8,
}

impl Default for IoConfig {
    fn default() -> Self {
        Self {
            mode: IoMode::Auto,
            read_buffer_kb: None,
            adaptive_io: false,
            read_ahead_blocks: None,
            compression_level: DEFAULT_BGZF_COMPRESSION_LEVEL,
        }
    }
}

/// Configuration for the `GLobster` DeepVariant gVCF-to-pVCF merge pipeline.
#[derive(Debug, Clone)]
pub struct MergeConfig {
    /// Paths to indexed single-sample DeepVariant `.g.vcf.gz` files.
    pub input_gvcfs: Vec<PathBuf>,
    /// Output population VCF/BCF path (`.vcf.gz` / `.bgz` or `.bcf`).
    pub output_vcf: PathBuf,
    /// Optional path to an existing indexed population VCF/BCF (`.vcf.gz`, `.bgz`, or `.bcf`)
    /// for incremental `N+M` cohort updates.
    pub base_pvcf: Option<PathBuf>,
    /// Optional path to an existing `.glst` binary gVCF store file (`--store`).
    pub input_store: Option<PathBuf>,
    /// Optional output `.glst` binary gVCF store file (`--write-store`) to create or append.
    pub write_store: Option<PathBuf>,
    /// Format and compression options for `.glst` store creation/appending.
    pub store_options: StoreOptions,
    /// On-the-fly index format to write alongside `.vcf.gz` output (default: `Tbi`).
    pub index_format: OutputIndexFormat,
    /// Optional target genomic regions (`-r` / `-R`) to restrict merging.
    pub target_regions: Option<TargetRegions>,
    /// Ploidy, sex chromosome (`chrX`/`chrY`), PAR (`PAR1`/`PAR2`), and haploid contig configuration.
    pub ploidy_config: PloidyConfig,
    /// Site-level `FILTER` (`PASS` / `<REASON>`) quality control thresholds.
    pub filter_config: FilterConfig,
    /// Genomic Macro-Region size in base pairs (default: 33,554,432 bp).
    pub macro_region_size: u32,
    /// Genomic Micro-Window size in base pairs (default: 131,072 bp).
    pub window_size: u32,
    /// Optional total process memory budget in bytes (`None` = unthrottled throughput-first defaults).
    pub memory_budget_bytes: Option<u64>,
    /// Allow non-gVCF single-sample VCF inputs missing symbolic `<*>` / `<NON_REF>` alleles
    /// (non-carrier sites without reference blocks default to `./.` and inflate `AF`).
    pub allow_vcf: bool,
    /// Optional indexed reference FASTA (`.fa`/`.fasta` with `.fai`, or BGZF `.fa.gz` with
    /// `.fai` + `.gzi`) used for in-memory left-alignment and parsimony trimming before site
    /// clustering (`.glst` stores always archive raw input records).
    pub fasta_path: Option<PathBuf>,
    /// Emit detailed per-batch progress and phase timing updates to `stderr`.
    pub verbose: bool,
    /// I/O reading mode, read-buffer size, and concurrency settings.
    pub io_config: IoConfig,
}

impl Default for MergeConfig {
    fn default() -> Self {
        Self {
            input_gvcfs: Vec::new(),
            output_vcf: PathBuf::from("merged.vcf.gz"),
            base_pvcf: None,
            input_store: None,
            write_store: None,
            store_options: StoreOptions::default(),
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 33_554_432,
            window_size: 131_072,
            memory_budget_bytes: None,
            allow_vcf: false,
            fasta_path: None,
            verbose: false,
            io_config: IoConfig::default(),
        }
    }
}

/// Summary of rare Micro-Window boundary edge cases observed during a merge run.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct WindowBoundaryWarnings {
    /// Emitted sites whose `REF` span extended past `window_end` (reference-block coverage
    /// beyond `window_end` was clamped at `window_end`).
    pub right_clamped_sites: usize,
    /// Largest overhang past `window_end` (in bp) among right-clamped sites.
    pub max_right_overhang_bp: u32,
    /// Example locus `(contig, pos, end_pos, win_end)` of the largest right-clamped site
    /// (ties broken deterministically by earliest `(contig_id, pos)`).
    pub max_right_example: Option<(String, u32, u32, u32)>,
    /// Under `-r/-R`, distinct upstream qualifying multi-base variant positions starting in an
    /// unqueried/non-emitting preceding window (`pos < win_start <= end_pos`) that overlapped a
    /// target interval and were not emitted (downstream `*` spanning alleles still apply when enabled).
    pub left_omitted_sites: usize,
    /// Deterministic earliest `(contig, pos, end_pos, win_start)` example of a left-omitted site.
    pub left_omitted_example: Option<(String, u32, u32, u32)>,
}

impl WindowBoundaryWarnings {
    /// Prints a single-line summary warning to `stderr` for each triggered boundary edge case.
    pub fn emit_stderr(&self, emit_right_clamped: bool, spanning_deletions: bool) {
        if emit_right_clamped
            && self.right_clamped_sites > 0
            && let Some((ref contig, pos, end_pos, win_end)) = self.max_right_example
        {
            eprintln!(
                "[globster] Warning: {} emitted site(s) extended past a window_end boundary (max overhang {} bp, e.g. {}:{}-{} past window_end {}); reference-block coverage beyond window_end was not evaluated.",
                self.right_clamped_sites, self.max_right_overhang_bp, contig, pos, end_pos, win_end
            );
        }
        if self.left_omitted_sites > 0
            && let Some((ref contig, pos, end_pos, win_start)) = self.left_omitted_example
        {
            if spanning_deletions {
                eprintln!(
                    "[globster] Warning: {} upstream multi-base variant(s) overlapped a target region from a preceding window and were not emitted (e.g. {}:{}-{} before window_start {}; downstream spanning '*' alleles were still applied).",
                    self.left_omitted_sites, contig, pos, end_pos, win_start
                );
            } else {
                eprintln!(
                    "[globster] Warning: {} upstream multi-base variant(s) overlapped a target region from a preceding window and were not emitted (e.g. {}:{}-{} before window_start {}).",
                    self.left_omitted_sites, contig, pos, end_pos, win_start
                );
            }
        }
    }
}

fn trimmed_qualifying_ref_len(
    var: &crate::schema::VariantRecord,
    eff_ploidy: crate::ploidy::EffectivePloidy,
) -> usize {
    let ref_bytes = var.ref_bytes();
    if ref_bytes.is_empty() {
        return 0;
    }
    let has_called = var.iter_alts().enumerate().any(|(idx, alt)| {
        alt != ref_bytes
            && crate::unifier::is_local_allele_called(var, idx + 1, eff_ploidy)
    });
    if !has_called && var.filter != crate::schema::FilterStatus::Pass {
        return 0;
    }
    let mut trim = ref_bytes.len() - 1;
    let mut any = false;
    let mut has_concrete = false;
    let mut has_symbolic_angle = false;
    for (idx, alt) in var.iter_alts().enumerate() {
        if has_called && !crate::unifier::is_local_allele_called(var, idx + 1, eff_ploidy) {
            continue;
        }
        if alt == ref_bytes {
            continue;
        }
        any = true;
        if alt.starts_with(b"<") {
            has_symbolic_angle = true;
            continue;
        }
        if alt == b"*" {
            continue;
        }
        has_concrete = true;
        let max_common = trim.min(alt.len().saturating_sub(1));
        let mut common = 0usize;
        while common < max_common
            && ref_bytes[ref_bytes.len() - 1 - common] == alt[alt.len() - 1 - common]
        {
            common += 1;
        }
        trim = common;
    }
    if !any {
        0
    } else if has_symbolic_angle || !has_concrete {
        ref_bytes.len()
    } else {
        ref_bytes.len() - trim
    }
}

#[derive(Default)]
struct BoundaryWarningState {
    summary: WindowBoundaryWarnings,
    max_right_key: Option<(u16, u32)>,
    left_example_key: Option<(u16, u32)>,
    seen_left: HashSet<(u16, u32)>,
}

#[derive(Default)]
struct BoundaryWarningTracker {
    state: Mutex<BoundaryWarningState>,
}

impl BoundaryWarningTracker {
    fn observe_right_clamped_sites(
        &self,
        contig_id: u16,
        contig_name: &str,
        win_end: u32,
        sites: &[UnifiedSite],
    ) {
        let mut hits: Vec<(u32, u32)> = Vec::new();
        for site in sites {
            let end_pos = site.end_pos();
            if end_pos > win_end {
                hits.push((site.pos, end_pos));
            }
        }
        if !hits.is_empty() {
            self.record_right_clamped_batch(contig_id, contig_name, win_end, &hits);
        }
    }

    fn observe_right_clamped_records(
        &self,
        contig_id: u16,
        contig_name: &str,
        win_end: u32,
        records: &[MergedSiteRecord],
    ) {
        let mut hits: Vec<(u32, u32)> = Vec::new();
        for rec in records {
            let end_pos = rec.site.end_pos();
            if end_pos > win_end {
                hits.push((rec.site.pos, end_pos));
            }
        }
        if !hits.is_empty() {
            self.record_right_clamped_batch(contig_id, contig_name, win_end, &hits);
        }
    }

    #[cold]
    #[optimize(size)]
    fn record_right_clamped_batch(
        &self,
        contig_id: u16,
        contig_name: &str,
        win_end: u32,
        hits: &[(u32, u32)],
    ) {
        let mut guard = self.state.lock().unwrap();
        for &(pos, end_pos) in hits {
            let overhang = end_pos - win_end;
            guard.summary.right_clamped_sites += 1;
            let key = (contig_id, pos);
            let replace = overhang > guard.summary.max_right_overhang_bp
                || (overhang == guard.summary.max_right_overhang_bp
                    && guard.max_right_key.is_none_or(|prev| key < prev));
            if replace {
                guard.summary.max_right_overhang_bp = overhang;
                guard.max_right_key = Some(key);
                guard.summary.max_right_example =
                    Some((contig_name.to_string(), pos, end_pos, win_end));
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn observe_left_omitted_buffers(
        &self,
        contig_id: u16,
        contig_name: &str,
        win_start: u32,
        window_size: u32,
        sample_windows: &[PackedWindowBuffer],
        win_targets: &[TargetInterval],
        contig_targets: &[TargetInterval],
        ploidy_ctx: Option<&ContigPloidyContext>,
    ) {
        if win_start <= 1 || win_targets.is_empty() || window_size == 0 {
            return;
        }
        let is_autosomal = ploidy_ctx.is_none_or(|ctx| ctx.kind() == ContigPloidyKind::Autosomal);
        let mut hits: Vec<(u32, u32)> = Vec::new();
        for (s_idx, sample_buf) in sample_windows.iter().enumerate() {
            for var in &sample_buf.variants {
                if var.pos >= win_start {
                    break;
                }
                let raw_end = var.end_pos();
                if raw_end < win_start || !is_qualifying_variant(var) {
                    continue;
                }
                let eff_ploidy = if is_autosomal {
                    if var.is_haploid() {
                        crate::ploidy::EffectivePloidy::Haploid
                    } else {
                        crate::ploidy::EffectivePloidy::Diploid
                    }
                } else {
                    ploidy_ctx
                        .unwrap()
                        .effective_ploidy_for_sample(s_idx, var.pos, raw_end, var.is_haploid())
                };
                if eff_ploidy == crate::ploidy::EffectivePloidy::Zero {
                    continue;
                }
                let trimmed_len = trimmed_qualifying_ref_len(var, eff_ploidy);
                if trimmed_len == 0 {
                    continue;
                }
                let end_pos = var.pos + (trimmed_len as u32).saturating_sub(1);
                if end_pos < win_start || !overlaps_sorted_intervals(win_targets, var.pos, end_pos)
                {
                    continue;
                }
                let owner_win_end = (var.pos.saturating_sub(1) / window_size)
                    .saturating_add(1)
                    .saturating_mul(window_size);
                if !overlaps_sorted_intervals(contig_targets, var.pos, owner_win_end) {
                    hits.push((var.pos, end_pos));
                }
            }
        }
        if !hits.is_empty() {
            self.record_left_omitted_batch(contig_id, contig_name, win_start, &hits);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn observe_left_omitted_pvcf_spanning(
        &self,
        contig_id: u16,
        contig_name: &str,
        win_start: u32,
        window_size: u32,
        spanning_records: &[MergedSiteRecord],
        win_targets: &[TargetInterval],
        contig_targets: &[TargetInterval],
    ) {
        if win_start <= 1 || win_targets.is_empty() || window_size == 0 || spanning_records.is_empty() {
            return;
        }
        let mut hits: Vec<(u32, u32)> = Vec::new();
        for rec in spanning_records {
            let pos = rec.site.pos;
            if pos >= win_start {
                continue;
            }
            let end_pos = rec.site.end_pos();
            if end_pos < win_start || !overlaps_sorted_intervals(win_targets, pos, end_pos) {
                continue;
            }
            let owner_win_end = (pos.saturating_sub(1) / window_size)
                .saturating_add(1)
                .saturating_mul(window_size);
            if !overlaps_sorted_intervals(contig_targets, pos, owner_win_end) {
                hits.push((pos, end_pos));
            }
        }
        if !hits.is_empty() {
            self.record_left_omitted_batch(contig_id, contig_name, win_start, &hits);
        }
    }

    #[cold]
    #[optimize(size)]
    fn record_left_omitted_batch(
        &self,
        contig_id: u16,
        contig_name: &str,
        win_start: u32,
        hits: &[(u32, u32)],
    ) {
        let mut guard = self.state.lock().unwrap();
        for &(pos, end_pos) in hits {
            let key = (contig_id, pos);
            if guard.seen_left.insert(key) {
                guard.summary.left_omitted_sites += 1;
            }
            let replace = match guard.left_example_key {
                None => true,
                Some(prev) if key < prev => true,
                Some(prev) if key == prev => guard
                    .summary
                    .left_omitted_example
                    .as_ref()
                    .is_some_and(|(_, _, prev_end, prev_win_start)| {
                        end_pos > *prev_end
                            || (end_pos == *prev_end && win_start < *prev_win_start)
                    }),
                Some(_) => false,
            };
            if replace {
                guard.left_example_key = Some(key);
                guard.summary.left_omitted_example =
                    Some((contig_name.to_string(), pos, end_pos, win_start));
            }
        }
    }

    fn observe_unified_window(
        &self,
        slot: &WindowSlot,
        window_size: u32,
        sample_windows: &[PackedWindowBuffer],
        unified: &UnifiedWindow,
        target_regions: Option<&TargetRegions>,
        ploidy_ctx: &ContigPloidyContext,
    ) {
        self.observe_right_clamped_sites(
            slot.contig_id,
            &slot.contig_name,
            slot.win_end,
            &unified.sites,
        );
        if let Some(win_targets) = slot.win_targets.as_deref()
            && let Some(contig_targets) =
                target_regions.and_then(|tr| tr.contig_intervals(&slot.contig_name))
        {
            self.observe_left_omitted_buffers(
                slot.contig_id,
                &slot.contig_name,
                slot.win_start,
                window_size,
                sample_windows,
                win_targets,
                contig_targets,
                Some(ploidy_ctx),
            );
        }
    }

    fn into_summary(self) -> WindowBoundaryWarnings {
        self.state.into_inner().unwrap().summary
    }
}

const SAMPLE_SAW_REF_BLOCK: u8 = 0x01;
const SAMPLE_SAW_VARIANT: u8 = 0x02;

/// Summary of input coverage anomalies observed across ingested samples.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct InputCoverageWarnings {
    /// Number of ingested input samples that contained at least one variant record
    /// (`variants > 0`) but zero `<*>` / `<NON_REF>` reference blocks (`ref_blocks == 0`).
    pub variant_only_samples: usize,
    /// Deterministic first sample name (in input order) with `variants > 0` and `ref_blocks == 0`.
    pub variant_only_example: Option<String>,
}

impl InputCoverageWarnings {
    /// Prints a single-line summary warning to `stderr` when any ingested sample had variant
    /// records without reference blocks.
    pub fn emit_stderr(&self, allow_vcf: bool) {
        if self.variant_only_samples == 0 {
            return;
        }
        let example = self.variant_only_example.as_deref().unwrap_or("?");
        if allow_vcf {
            eprintln!(
                "[globster] Warning: --allow-vcf active: {} input sample(s) contained variant records without reference blocks (e.g. '{}'); non-carrier genotypes in those samples are emitted as './.' rather than '0/0' (inflating AF).",
                self.variant_only_samples, example
            );
        } else {
            eprintln!(
                "[globster] Warning: {} input sample(s) contained variant records but zero '<*>'/'<NON_REF>' reference blocks (e.g. '{}'); non-carrier genotypes in those samples cannot be distinguished from missing data and will be emitted as './.' (inflating AF).",
                self.variant_only_samples, example
            );
        }
    }
}

struct SampleCoverageTracker {
    flags: Vec<AtomicU8>,
}

impl SampleCoverageTracker {
    fn new(num_samples: usize) -> Self {
        Self {
            flags: (0..num_samples).map(|_| AtomicU8::new(0)).collect(),
        }
    }

    #[inline]
    fn observe(&self, sample_idx: usize, bits: u8) {
        if bits != 0 {
            self.flags[sample_idx].fetch_or(bits, Ordering::Relaxed);
        }
    }

    fn into_summary(self, sample_names: &[String]) -> InputCoverageWarnings {
        let mut variant_only_samples = 0usize;
        let mut variant_only_example = None;
        for (idx, flag) in self.flags.into_iter().enumerate() {
            if flag.into_inner() == SAMPLE_SAW_VARIANT {
                variant_only_samples += 1;
                if variant_only_example.is_none() {
                    variant_only_example = sample_names.get(idx).cloned();
                }
            }
        }
        InputCoverageWarnings {
            variant_only_samples,
            variant_only_example,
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
    pub boundary_warnings: WindowBoundaryWarnings,
    pub input_warnings: InputCoverageWarnings,
}

const SUB_REGION_WINDOWS: u32 = 32;
const AUTO_WINDOW_DEFAULT: u32 = 131_072;

/// Estimates per-sample per-window memory consumption at exact `2 bytes/bp`
/// (with a `256 KiB` baseline at `131,072 bp` and a `16 KiB` floor).
#[inline]
pub fn est_bytes_per_sample_window(window_size: u32) -> usize {
    (window_size.max(1) as u64)
        .saturating_mul(2)
        .max(16 * 1024) as usize
}

/// Chooses `--window-size` when the user does not override it.
///
/// By default (`memory_budget_bytes == None`), returns `131,072 bp` across all cohort sizes
/// for maximum genotyping/encoding throughput. When `--memory-budget` is set, steps down
/// along power-of-two window sizes (`131,072` -> `65,536` -> `32,768` -> `16,384` -> `8,192`)
/// so `4` buffered windows fit within `(budget / 20).max(64 MiB)`.
#[inline]
pub fn auto_window_size_with_budget(
    num_samples: usize,
    memory_budget_bytes: Option<u64>,
) -> u32 {
    let Some(budget) = memory_budget_bytes else {
        return AUTO_WINDOW_DEFAULT;
    };
    let batch_memtable_cap = (budget / 20).max(64 * 1024 * 1024);
    let samples = num_samples.max(1) as u64;
    for w in [131_072u32, 65_536, 32_768, 16_384, 8_192] {
        let four_wins = 4u64
            .saturating_mul(samples)
            .saturating_mul(est_bytes_per_sample_window(w) as u64);
        if four_wins <= batch_memtable_cap {
            return w;
        }
    }
    8_192
}

/// Detects the effective process memory limit in bytes (Linux cgroup limit, falling back to
/// `/proc/meminfo` `MemTotal:`; `None` on non-Linux platforms).
#[inline]
pub fn detect_memory_limit_bytes() -> Option<u64> {
    #[cfg(target_os = "linux")]
    {
        read_linux_cgroup_memory_limit_bytes().or_else(read_linux_meminfo_total_bytes)
    }
    #[cfg(not(target_os = "linux"))]
    {
        None
    }
}

/// Pure helper computing auto `--memtable-mb` given `num_samples`, `window_size`, `num_threads`,
/// and an optional explicit `--memory-budget` in bytes.
///
/// Without a budget, targets `clamp(num_threads / 2, 12, 32)` windows per batch to saturate
/// multi-core genotyping/encoding and amortize per-batch barriers (`>= 256 MiB`, rounded to 64 MiB).
/// When `memory_budget_bytes` is set, caps batch footprint near `budget / 20` while keeping at
/// least `2` windows in memory where `budget / 8` permits.
#[inline]
pub fn auto_memtable_mb_with_budget(
    num_samples: usize,
    window_size: u32,
    num_threads: usize,
    memory_budget_bytes: Option<u64>,
) -> usize {
    let target_windows = (num_threads / 2).clamp(12, 32);
    let per_win_bytes = num_samples
        .max(1)
        .saturating_mul(est_bytes_per_sample_window(window_size));
    let target_mb = per_win_bytes
        .saturating_mul(target_windows)
        .div_ceil(1024 * 1024)
        .div_ceil(64)
        .saturating_mul(64)
        .max(256);

    let Some(budget) = memory_budget_bytes else {
        return target_mb;
    };

    let budget_mb = usize::try_from(budget / (1024 * 1024)).unwrap_or(usize::MAX);
    let cap_mb = ((budget_mb / 20) / 64 * 64).max(64);
    let hard_cap_mb = (budget_mb / 8).max(64);
    let two_win_mb = per_win_bytes
        .saturating_mul(2)
        .div_ceil(1024 * 1024)
        .div_ceil(64)
        .saturating_mul(64);

    target_mb
        .min(cap_mb)
        .max(two_win_mb.min(hard_cap_mb))
        .max(64)
}

/// Automatically tuned input buffer size and read-ahead ring depth for Phase 1 ingestion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AutoStreamIoParams {
    pub buf_cap: usize,
    pub read_ahead_blocks: usize,
}

#[inline]
const fn floor_pow2(v: usize) -> usize {
    if v == 0 {
        0
    } else {
        1usize << (usize::BITS - 1 - v.leading_zeros())
    }
}

/// Pure helper computing stripe-aligned `buf_cap` (`4096 KiB` default, or power-of-two in
/// `64 KiB..=4096 KiB` under a `--memory-budget`) and `read_ahead_blocks` (`0..=4`).
#[inline]
pub fn auto_stream_io_params_with_budget(
    num_samples: usize,
    use_stream: bool,
    has_cached_fds: bool,
    memory_budget_bytes: Option<u64>,
    override_buf_kb: Option<usize>,
    override_read_ahead: Option<usize>,
) -> AutoStreamIoParams {
    if !use_stream {
        return AutoStreamIoParams {
            buf_cap: override_buf_kb.map_or(64 * 1024, |kb| kb.max(4) * 1024),
            read_ahead_blocks: 0,
        };
    }

    let Some(budget) = memory_budget_bytes else {
        return AutoStreamIoParams {
            buf_cap: override_buf_kb.map_or(4 * 1024 * 1024, |kb| kb.max(4) * 1024),
            read_ahead_blocks: if !has_cached_fds {
                0
            } else {
                override_read_ahead.unwrap_or(1)
            },
        };
    };

    const MIB: u64 = 1024 * 1024;
    const GIB: u64 = 1024 * MIB;
    let ring_budget_u64 = (budget / 4).clamp(64 * MIB, 16 * GIB);
    let ring_budget_bytes = usize::try_from(ring_budget_u64).unwrap_or(usize::MAX);
    let per_sample_budget = ring_budget_bytes / num_samples.max(1);
    let can_ring = has_cached_fds && override_read_ahead != Some(0);

    let buf_cap = if let Some(kb) = override_buf_kb {
        kb.max(4) * 1024
    } else if can_ring {
        if per_sample_budget < 128 * 1024 {
            64 * 1024
        } else {
            floor_pow2((per_sample_budget / 2).clamp(64 * 1024, 4 * 1024 * 1024))
        }
    } else {
        floor_pow2(per_sample_budget.clamp(64 * 1024, 4 * 1024 * 1024))
    };

    let read_ahead_blocks = if !has_cached_fds {
        0
    } else if let Some(ra) = override_read_ahead {
        ra
    } else if override_buf_kb.is_none() && per_sample_budget < 128 * 1024 {
        0
    } else {
        let fit_ra = (per_sample_budget / buf_cap).saturating_sub(1);
        let max_ra = (4 * 1024 * 1024 / buf_cap).clamp(1, 4);
        fit_ra.clamp(1, max_ra)
    };

    AutoStreamIoParams {
        buf_cap,
        read_ahead_blocks,
    }
}

#[inline]
fn trim_allocator_memory_startup() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    unsafe {
        let _ = libc::malloc_trim(0);
    }
}

/// Parses total physical RAM in bytes from Linux `/proc/meminfo` (`MemTotal:` in KiB).
#[cfg(any(target_os = "linux", test))]
#[inline]
fn parse_meminfo_total_bytes(meminfo: &str) -> Option<u64> {
    for line in meminfo.lines() {
        if let Some(rest) = line.strip_prefix("MemTotal:") {
            let kb = rest.split_whitespace().next()?.parse::<u64>().ok()?;
            return kb.checked_mul(1024);
        }
    }
    None
}

#[cfg(target_os = "linux")]
fn read_linux_meminfo_total_bytes() -> Option<u64> {
    let meminfo = std::fs::read_to_string("/proc/meminfo").ok()?;
    parse_meminfo_total_bytes(&meminfo)
}

#[cfg(target_os = "linux")]
fn scan_cgroup_ancestors(
    root: &std::path::Path,
    rel: &str,
    limit_file: &str,
    unlimited_sentinel: u64,
) -> Option<u64> {
    let rel = rel.trim().trim_start_matches('/');
    let mut dir = if rel.is_empty() {
        root.to_path_buf()
    } else {
        root.join(rel)
    };
    let mut min_limit: Option<u64> = None;
    while dir.starts_with(root) {
        if let Ok(s) = std::fs::read_to_string(dir.join(limit_file)) {
            let trimmed = s.trim();
            if trimmed != "max"
                && let Ok(v) = trimmed.parse::<u64>()
                && v < unlimited_sentinel
            {
                min_limit = Some(min_limit.map_or(v, |prev| prev.min(v)));
            }
        }
        if dir == root {
            break;
        }
        match dir.parent() {
            Some(parent) => dir = parent.to_path_buf(),
            None => break,
        }
    }
    min_limit
}

#[cfg(target_os = "linux")]
fn read_linux_cgroup_memory_limit_bytes() -> Option<u64> {
    const UNLIMITED_SENTINEL: u64 = 1u64 << 60;
    let cgroup = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    let mut min_limit: Option<u64> = None;
    let mut update_min = |v: Option<u64>| {
        if let Some(v) = v {
            min_limit = Some(min_limit.map_or(v, |prev| prev.min(v)));
        }
    };
    for line in cgroup.lines() {
        if let Some(rel) = line.strip_prefix("0::") {
            update_min(scan_cgroup_ancestors(
                std::path::Path::new("/sys/fs/cgroup"),
                rel,
                "memory.max",
                UNLIMITED_SENTINEL,
            ));
        } else if let Some((_, rest)) = line.split_once(':')
            && let Some((controllers, rel)) = rest.split_once(':')
            && controllers.split(',').any(|c| c == "memory")
        {
            update_min(scan_cgroup_ancestors(
                std::path::Path::new("/sys/fs/cgroup/memory"),
                rel,
                "memory.limit_in_bytes",
                UNLIMITED_SENTINEL,
            ));
        }
    }
    min_limit
}

fn format_memory_usage() -> String {
    #[cfg(target_os = "linux")]
    if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
        let parse_kb = |prefix: &str| {
            status
                .lines()
                .find_map(|l| l.strip_prefix(prefix))
                .and_then(|r| r.split_whitespace().next())
                .and_then(|s| s.parse::<u64>().ok())
        };
        if let Some(rss) = parse_kb("VmRSS:") {
            let peak = parse_kb("VmHWM:");
            return match peak {
                Some(p) => format!(", rss={:.0} MiB (peak={:.0} MiB)", rss as f64 / 1024.0, p as f64 / 1024.0),
                None => format!(", rss={:.0} MiB", rss as f64 / 1024.0),
            };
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
        if force
            || self
                .last_refresh
                .is_none_or(|t| t.elapsed() >= std::time::Duration::from_secs(1))
        {
            self.cached = format_memory_usage();
            self.last_refresh = Some(Instant::now());
        }
        &self.cached
    }
}

struct VerboseLogGate {
    last_log: Option<Instant>,
    last_bucket_5pct: i16,
}

impl VerboseLogGate {
    fn new() -> Self {
        Self {
            last_log: None,
            last_bucket_5pct: -1,
        }
    }

    fn should_log_at(&mut self, idx: usize, total: usize, pct: f64, now: Instant) -> bool {
        let bucket = (pct / 5.0).floor() as i16;
        let emit = idx == 0
            || idx + 1 >= total
            || total <= 20
            || bucket > self.last_bucket_5pct
            || self
                .last_log
                .is_none_or(|t| now.saturating_duration_since(t) >= std::time::Duration::from_secs(10));
        if emit {
            self.last_log = Some(now);
            self.last_bucket_5pct = self.last_bucket_5pct.max(bucket);
        }
        emit
    }

    fn should_log(&mut self, idx: usize, total: usize, pct: f64) -> bool {
        self.should_log_at(idx, total, pct, Instant::now())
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
    win_start: u32,
    win_end: u32,
    win_targets: Option<Vec<TargetInterval>>,
    overlaps_targets: bool,
    overlaps_fetch: bool,
}

struct IngestTask<'a> {
    sample: &'a SampleDataset,
    sample_idx: usize,
    contig_name: &'a str,
    window_size: u32,
    sub_start: u32,
    sub_end: u32,
    target_intervals: Option<&'a [TargetInterval]>,
    region_slot_base: usize,
    region_start_win: u32,
}

/// Default estimated memtable ceiling (32 GiB) for unbudgeted `--pvcf` sub-regions.
/// Keeps small/medium cohorts (`N <= 512` at 131,072 bp windows) at full 33.55 Mb (256 windows)
/// with zero extra `.tbi`/`.csi` seeks on Lustre, while bounding large cohorts (e.g. `N = 2,507`
/// -> 52 windows = 6.82 Mb) deterministically across Linux and macOS without OOMing.
const PVCF_DEFAULT_MEMTABLE_BYTES: u64 = 32 * 1024 * 1024 * 1024;

/// Returns the maximum Micro-Windows per batch that fit within `byte_budget` for `num_samples`,
/// `window_size`, and `macro_region_size`.
fn windows_for_byte_budget(
    num_samples: usize,
    window_size: u32,
    macro_region_size: u32,
    byte_budget: u64,
) -> usize {
    let raw_max_windows = (macro_region_size / window_size.max(1)).max(1) as usize;
    let per_win_bytes = num_samples
        .max(1)
        .saturating_mul(est_bytes_per_sample_window(window_size)) as u64;
    usize::try_from(byte_budget / per_win_bytes)
        .unwrap_or(raw_max_windows)
        .clamp(1, raw_max_windows)
}

/// Computes the maximum number of Micro-Windows per execution batch for `num_samples`
/// given `window_size`, `macro_region_size`, `num_threads`, and optional `memory_budget_bytes`.
fn compute_max_batch_windows(
    num_samples: usize,
    window_size: u32,
    macro_region_size: u32,
    num_threads: usize,
    memory_budget_bytes: Option<u64>,
) -> usize {
    let memtable_mb =
        auto_memtable_mb_with_budget(num_samples, window_size, num_threads, memory_budget_bytes);
    let memtable_bytes = (memtable_mb.max(16) as u64) * 1024 * 1024;
    windows_for_byte_budget(num_samples, window_size, macro_region_size, memtable_bytes)
}

/// Computes the maximum Micro-Windows per indexed `--pvcf` sub-region for `num_samples` (`N + M`)
/// given `window_size`, `macro_region_size`, `num_threads`, and optional `memory_budget_bytes`.
///
/// Honors `memory_budget_bytes` identically to `run_merge_pipeline`. When unset, applies a
/// deterministic 32 GiB safety ceiling (`PVCF_DEFAULT_MEMTABLE_BYTES`) rather than probing host
/// RAM or capping down to `12..=32` windows, keeping small/medium cohorts unsplit on Lustre.
fn compute_pvcf_max_batch_windows(
    num_samples: usize,
    window_size: u32,
    macro_region_size: u32,
    num_threads: usize,
    memory_budget_bytes: Option<u64>,
) -> usize {
    if memory_budget_bytes.is_some() {
        compute_max_batch_windows(
            num_samples,
            window_size,
            macro_region_size,
            num_threads,
            memory_budget_bytes,
        )
    } else {
        windows_for_byte_budget(
            num_samples,
            window_size,
            macro_region_size,
            PVCF_DEFAULT_MEMTABLE_BYTES,
        )
    }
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

fn build_macro_batches(
    macro_regions: &[MacroRegion],
    max_batch_windows: usize,
) -> Vec<&[MacroRegion]> {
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
    emit_targets: Option<&TargetRegions>,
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
            let overlaps_fetch = region.window_overlaps_targets(win_id);
            let (overlaps_targets, win_targets) =
                resolve_window_emit_targets(emit_targets, &region.contig_name, win_start, win_end);
            slots.push(WindowSlot {
                batch_contig_idx,
                contig_id: region.contig_id,
                contig_name: region.contig_name.clone(),
                win_start,
                win_end,
                win_targets,
                overlaps_targets,
                overlaps_fetch,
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

#[derive(Debug, Clone, Copy, PartialEq)]
enum AdaptiveIoAction {
    None,
    StepUp {
        from: usize,
        to: usize,
        baseline_bps: f64,
    },
    Keep {
        limit: usize,
        baseline_bps: f64,
        probe_bps: f64,
    },
    Revert {
        from: usize,
        to: usize,
        baseline_bps: f64,
        probe_bps: f64,
        cooldown: usize,
    },
    StepDown {
        from: usize,
        to: usize,
        baseline_bps: f64,
        best_bps: f64,
        cooldown: usize,
    },
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum AdaptiveIoPhase {
    Monitoring {
        stall_streak: usize,
    },
    Baseline {
        bps_sum: f64,
        count: usize,
        stall_count: usize,
    },
    Probing {
        prev_limit: usize,
        baseline_bps: f64,
        settle_remaining: usize,
        probe_bps_sum: f64,
        probe_count: usize,
    },
    Cooldown {
        remaining: usize,
    },
}

#[derive(Debug, Clone)]
struct AdaptiveIoController {
    enabled: bool,
    initial_limit: usize,
    cur_limit: usize,
    max_limit: usize,
    best_bps: f64,
    step: usize,
    revert_streak: u32,
    phase: AdaptiveIoPhase,
}

impl AdaptiveIoController {
    const MIN_PREAD_CALLS: u64 = 4;
    const STALL_IO_WAIT_PCT: f64 = 5.0;
    const STALL_WAIT_NS: u64 = 50_000_000;
    const STALL_STREAK_TRIGGER: usize = 3;
    const BASELINE_BATCHES: usize = 4;
    const PROBE_SETTLE_BATCHES: usize = 1;
    const PROBE_BATCHES: usize = 4;
    const PROBE_GAIN_RATIO: f64 = 1.08;
    const CONGESTION_STEP_DOWN_RATIO: f64 = 0.70;
    const KEEP_COOLDOWN: usize = 2;
    const REVERT_COOLDOWN: usize = 32;
    const MAX_REVERT_BACKOFF_SHIFT: u32 = 3;
    const DEFAULT_STEP: usize = 8;

    fn new(enabled: bool, initial_limit: usize, max_limit: usize) -> Self {
        let initial_limit = initial_limit.max(1);
        let max_limit = max_limit.max(initial_limit);
        Self {
            enabled: enabled && max_limit > initial_limit,
            initial_limit,
            cur_limit: initial_limit,
            max_limit,
            best_bps: 0.0,
            step: Self::DEFAULT_STEP,
            revert_streak: 0,
            phase: AdaptiveIoPhase::Monitoring { stall_streak: 0 },
        }
    }

    fn clamp_spawn_ceiling(&mut self, actual: usize, prev: usize) {
        self.max_limit = actual.max(1);
        self.initial_limit = self.initial_limit.min(self.max_limit);
        self.cur_limit = actual.min(self.max_limit);
        if actual <= prev {
            self.phase = AdaptiveIoPhase::Monitoring { stall_streak: 0 };
        }
    }

    fn observe_batch(
        &mut self,
        stats: &BatchIngestStats,
        reader_stats: RingReaderStats,
    ) -> AdaptiveIoAction {
        if !self.enabled {
            return AdaptiveIoAction::None;
        }

        let valid_io = reader_stats.pread_calls >= Self::MIN_PREAD_CALLS
            && reader_stats.pread_ns > 0
            && reader_stats.pread_bytes > 0
            && stats.counters.pread_calls >= Self::MIN_PREAD_CALLS
            && stats.counters.pread_bytes > 0
            && stats.ingest_wall_secs > 0.0;
        let effective_bps = if valid_io {
            let wall_bps = (stats.counters.pread_bytes as f64) / stats.ingest_wall_secs;
            let littles_law_bps = (self.cur_limit as f64)
                * (reader_stats.pread_bytes as f64)
                / (reader_stats.pread_ns as f64 / 1e9);
            wall_bps.min(littles_law_bps)
        } else {
            0.0
        };

        let io_wait_pct = if stats.task_total_ns_sum > 0 {
            (stats.counters.io_stall_ns as f64) * 100.0 / (stats.task_total_ns_sum as f64)
        } else {
            0.0
        };
        let is_stalling =
            io_wait_pct >= Self::STALL_IO_WAIT_PCT && stats.counters.wait_ns >= Self::STALL_WAIT_NS;

        match &mut self.phase {
            AdaptiveIoPhase::Monitoring { stall_streak } => {
                if self.cur_limit >= self.max_limit && self.cur_limit <= self.initial_limit {
                    *stall_streak = 0;
                    return AdaptiveIoAction::None;
                }
                if is_stalling && valid_io {
                    *stall_streak += 1;
                    if *stall_streak >= Self::STALL_STREAK_TRIGGER {
                        self.phase = AdaptiveIoPhase::Baseline {
                            bps_sum: 0.0,
                            count: 0,
                            stall_count: 0,
                        };
                    }
                } else if !is_stalling {
                    *stall_streak = 0;
                }
                AdaptiveIoAction::None
            }
            AdaptiveIoPhase::Baseline {
                bps_sum,
                count,
                stall_count,
            } => {
                if !valid_io {
                    return AdaptiveIoAction::None;
                }
                *bps_sum += effective_bps;
                *count += 1;
                if is_stalling {
                    *stall_count += 1;
                }
                if *count < Self::BASELINE_BATCHES {
                    return AdaptiveIoAction::None;
                }
                if *stall_count == 0 {
                    self.phase = AdaptiveIoPhase::Monitoring { stall_streak: 0 };
                    return AdaptiveIoAction::None;
                }
                let baseline_bps = *bps_sum / (*count as f64);
                let prev_limit = self.cur_limit;
                if self.cur_limit > self.initial_limit
                    && self.best_bps > 0.0
                    && baseline_bps < self.best_bps * Self::CONGESTION_STEP_DOWN_RATIO
                {
                    let next_limit = self
                        .cur_limit
                        .saturating_sub(self.step)
                        .max(self.initial_limit);
                    self.cur_limit = next_limit;
                    self.revert_streak = 0;
                    self.phase = AdaptiveIoPhase::Cooldown {
                        remaining: Self::REVERT_COOLDOWN,
                    };
                    return AdaptiveIoAction::StepDown {
                        from: prev_limit,
                        to: next_limit,
                        baseline_bps,
                        best_bps: self.best_bps,
                        cooldown: Self::REVERT_COOLDOWN,
                    };
                }
                self.best_bps = self.best_bps.max(baseline_bps);
                if self.cur_limit >= self.max_limit {
                    self.phase = AdaptiveIoPhase::Monitoring { stall_streak: 0 };
                    return AdaptiveIoAction::None;
                }
                let next_limit = (self.cur_limit + self.step).min(self.max_limit);
                self.cur_limit = next_limit;
                self.phase = AdaptiveIoPhase::Probing {
                    prev_limit,
                    baseline_bps,
                    settle_remaining: Self::PROBE_SETTLE_BATCHES,
                    probe_bps_sum: 0.0,
                    probe_count: 0,
                };
                AdaptiveIoAction::StepUp {
                    from: prev_limit,
                    to: next_limit,
                    baseline_bps,
                }
            }
            AdaptiveIoPhase::Probing {
                prev_limit,
                baseline_bps,
                settle_remaining,
                probe_bps_sum,
                probe_count,
            } => {
                if *settle_remaining > 0 {
                    *settle_remaining -= 1;
                    return AdaptiveIoAction::None;
                }
                if !valid_io {
                    return AdaptiveIoAction::None;
                }
                *probe_bps_sum += effective_bps;
                *probe_count += 1;
                if *probe_count < Self::PROBE_BATCHES {
                    return AdaptiveIoAction::None;
                }
                let base = *baseline_bps;
                let prev = *prev_limit;
                let probe_bps = *probe_bps_sum / (*probe_count as f64);
                let required_bps = base.max(self.best_bps) * Self::PROBE_GAIN_RATIO;
                if probe_bps >= required_bps {
                    let limit = self.cur_limit;
                    self.best_bps = self.best_bps.max(probe_bps);
                    self.revert_streak = 0;
                    self.phase = AdaptiveIoPhase::Cooldown {
                        remaining: Self::KEEP_COOLDOWN,
                    };
                    AdaptiveIoAction::Keep {
                        limit,
                        baseline_bps: base,
                        probe_bps,
                    }
                } else {
                    let from = self.cur_limit;
                    let cooldown = Self::REVERT_COOLDOWN
                        << self.revert_streak.min(Self::MAX_REVERT_BACKOFF_SHIFT);
                    self.revert_streak = self.revert_streak.saturating_add(1);
                    self.cur_limit = prev;
                    self.phase = AdaptiveIoPhase::Cooldown {
                        remaining: cooldown,
                    };
                    AdaptiveIoAction::Revert {
                        from,
                        to: prev,
                        baseline_bps: base,
                        probe_bps,
                        cooldown,
                    }
                }
            }
            AdaptiveIoPhase::Cooldown { remaining } => {
                if *remaining > 1 {
                    *remaining -= 1;
                } else {
                    self.phase = AdaptiveIoPhase::Monitoring { stall_streak: 0 };
                }
                AdaptiveIoAction::None
            }
        }
    }
}

fn apply_adaptive_io_observation(
    controller: &mut AdaptiveIoController,
    ring: Option<&RingPrefetcher>,
    batch_idx: usize,
    stats: &BatchIngestStats,
    verbose: bool,
) {
    let reader_stats = ring.map(RingPrefetcher::take_reader_stats).unwrap_or_default();
    match controller.observe_batch(stats, reader_stats) {
        AdaptiveIoAction::None => {}
        AdaptiveIoAction::StepUp {
            from,
            to,
            baseline_bps,
        } => {
            let applied = if let Some(r) = ring {
                let actual = r.set_active_reader_limit(to);
                if actual < to {
                    controller.clamp_spawn_ceiling(actual, from);
                }
                actual
            } else {
                to
            };
            if verbose {
                if applied < to {
                    eprintln!(
                        "[globster] [batch {}] Adaptive I/O: OS thread spawn ceiling capped active readers at {applied} (requested {to})",
                        batch_idx + 1,
                    );
                }
                if applied > from {
                    eprintln!(
                        "[globster] [batch {}] Adaptive I/O: stepping up {} -> {} (baseline {:.0} MiB/s)",
                        batch_idx + 1,
                        from,
                        applied,
                        baseline_bps / (1024.0 * 1024.0),
                    );
                }
            }
        }
        AdaptiveIoAction::Keep {
            limit,
            baseline_bps,
            probe_bps,
        } => {
            if verbose {
                eprintln!(
                    "[globster] [batch {}] Adaptive I/O: keeping {} ({:.0} -> {:.0} MiB/s)",
                    batch_idx + 1,
                    limit,
                    baseline_bps / (1024.0 * 1024.0),
                    probe_bps / (1024.0 * 1024.0),
                );
            }
        }
        AdaptiveIoAction::Revert {
            from,
            to,
            baseline_bps,
            probe_bps,
            cooldown,
        } => {
            if let Some(r) = ring {
                r.set_active_reader_limit(to);
            }
            if verbose {
                eprintln!(
                    "[globster] [batch {}] Adaptive I/O: reverting {} -> {} (saturated {:.0} vs {:.0} MiB/s; cooldown {} batches)",
                    batch_idx + 1,
                    from,
                    to,
                    probe_bps / (1024.0 * 1024.0),
                    baseline_bps / (1024.0 * 1024.0),
                    cooldown,
                );
            }
        }
        AdaptiveIoAction::StepDown {
            from,
            to,
            baseline_bps,
            best_bps,
            cooldown,
        } => {
            if let Some(r) = ring {
                r.set_active_reader_limit(to);
            }
            if verbose {
                eprintln!(
                    "[globster] [batch {}] Adaptive I/O: stepping down {} -> {} (congested {:.0} vs best {:.0} MiB/s; cooldown {} batches)",
                    batch_idx + 1,
                    from,
                    to,
                    baseline_bps / (1024.0 * 1024.0),
                    best_bps / (1024.0 * 1024.0),
                    cooldown,
                );
            }
        }
    }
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

struct BatchWriter<'a, 'scope> {
    tx: std::sync::mpsc::SyncSender<WriteBatch>,
    handle: std::thread::ScopedJoinHandle<'scope, Result<f64>>,
    last_timing: &'a WriterTimingAtomics,
}

impl<'a, 'scope> BatchWriter<'a, 'scope> {
    fn send_or_write(&mut self, batch: WriteBatch) -> Result<(bool, f64, usize, WriterBatchTiming)> {
        self.last_timing.inc_queued();
        let t_wait = Instant::now();
        if self.tx.send(batch).is_err() {
            self.last_timing.dec_queued();
            return Ok((false, 0.0, 0, WriterBatchTiming::default()));
        }
        let wait_secs = t_wait.elapsed().as_secs_f64();
        let q = self.last_timing.queued_len();
        Ok((true, wait_secs, q, self.last_timing.load()))
    }

    fn finish(self) -> Result<f64> {
        drop(self.tx);
        self.handle.join().expect("background writer thread panicked")
    }
}

type RegionWindowChunk = (usize, u32, Vec<(u32, PackedWindowBuffer)>);

struct IngestTaskOutput {
    sample_idx: usize,
    task_ns: u64,
    bytes_consumed: u64,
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

#[inline]
fn warn_non_monotonic_gvcfs(has_targets: bool) {
    let scope = if has_targets {
        "target contigs"
    } else {
        "contig order"
    };
    eprintln!(
        "[globster] Warning: input gVCFs have non-monotonic {scope}; falling back to indexed mode (slower random I/O)."
    );
}

fn build_stream_contig_ranks<'a>(
    contigs: &'a [ContigInfo],
    targets: Option<&TargetRegions>,
) -> HashMap<&'a [u8], usize> {
    contigs
        .iter()
        .enumerate()
        .filter(|(_, c)| targets.is_none_or(|t| t.contains_contig(&c.name)))
        .map(|(i, c)| (c.name.as_bytes(), i))
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn spawn_sample_ring(
    samples: &mut [SampleDataset],
    macro_regions: &[MacroRegion],
    has_targets: bool,
    buf_cap: usize,
    read_ahead_blocks: usize,
    initial_readers: usize,
    max_readers: usize,
    trim_startup: bool,
) -> Result<RingPrefetcher> {
    let spans = if has_targets {
        let coalesce_gap = (buf_cap as u64).min(STREAM_SPAN_COALESCE_GAP_BYTES);
        let planned = plan_sample_stream_spans(samples, macro_regions, coalesce_gap)?;
        for s in samples.iter_mut() {
            s.index.strip_to_metadata_only();
        }
        if trim_startup {
            trim_allocator_memory_startup();
        }
        Some(planned)
    } else {
        None
    };
    RingPrefetcher::new_with_spans(
        samples,
        buf_cap,
        read_ahead_blocks,
        initial_readers,
        max_readers,
        spans.as_deref(),
    )
}

fn build_batch_slots_and_region_plans<'a>(
    batch_regions: &'a [MacroRegion],
    emit_targets: Option<&TargetRegions>,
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
            let overlaps_fetch = region.window_overlaps_targets(win_id);
            let (overlaps_targets, win_targets) =
                resolve_window_emit_targets(emit_targets, &region.contig_name, win_start, win_end);
            slots.push(WindowSlot {
                batch_contig_idx,
                contig_id: region.contig_id,
                contig_name: region.contig_name.clone(),
                win_start,
                win_end,
                win_targets,
                overlaps_targets,
                overlaps_fetch,
            });
        }

        for (run_start_win, sub_start, sub_end) in region.active_window_sub_ranges() {
            region_plans.push(BatchRegionPlan {
                region_slot_base: region_slot_base + (run_start_win - start_win) as usize,
                region_start_win: run_start_win,
                contig_name: &region.contig_name,
                target_rank: region.contig_id as usize,
                start: sub_start,
                end: sub_end,
                window_size: region.window_size,
            });
        }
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
    mut task_outputs: Vec<IngestTaskOutput>,
    sample_coverage: &SampleCoverageTracker,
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
    task_outputs.sort_unstable_by_key(|o| o.sample_idx);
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
        let mut cov_bits = 0u8;
        for (region_slot_base, region_start_win, sparse) in out.region_chunks {
            for (win_id, buf) in sparse {
                let slot_idx = region_slot_base + (win_id - region_start_win) as usize;
                if !buf.ref_blocks.is_empty() {
                    cov_bits |= SAMPLE_SAW_REF_BLOCK;
                }
                if !buf.variants.is_empty() {
                    cov_bits |= SAMPLE_SAW_VARIANT;
                    slot_has_variants[slot_idx] = true;
                }
                table[slot_idx][out.sample_idx] = buf;
            }
        }
        sample_coverage.observe(out.sample_idx, cov_bits);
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

#[inline]
fn batch_window_count(batch_regions: &[MacroRegion]) -> usize {
    batch_regions
        .iter()
        .map(|r| {
            let (sw, ew) = r.window_id_range();
            (ew - sw + 1) as usize
        })
        .sum()
}

#[inline]
fn should_run_in_cur_buffered_wave(slot_ready_or_done: bool, cur_rem_bytes: usize) -> bool {
    slot_ready_or_done || cur_rem_bytes > 0
}

#[inline]
fn ingest_pool_thread_count(num_threads: usize, num_samples: usize, use_stream: bool) -> usize {
    if use_stream {
        num_threads.min(num_samples.max(1))
    } else {
        num_threads
    }
    .max(1)
}

fn build_ingest_thread_pool(
    num_threads: usize,
) -> std::result::Result<rayon::ThreadPool, rayon::ThreadPoolBuildError> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(num_threads.max(1))
        .thread_name(|i| format!("globster-ing-{i}"))
        .build()
}

#[allow(clippy::too_many_arguments)]
fn ingest_batch_in_memory<'a>(
    batch_idx: usize,
    batch_regions: &[MacroRegion],
    emit_targets: Option<&TargetRegions>,
    samples: &'a [SampleDataset],
    sample_names: &[String],
    contig_ranks: &HashMap<&[u8], usize>,
    ploidy_config: &PloidyConfig,
    split_large_regions: bool,
    buf_cap: usize,
    ring: Option<&'a RingPrefetcher>,
    sample_streams: Option<&mut Vec<(usize, SampleStreamState<'a>)>>,
    sample_ewma_ns: Option<&mut [u64]>,
    sample_ewma_bytes_per_win: Option<&mut [usize]>,
    next_batch_windows: usize,
    sample_coverage: &SampleCoverageTracker,
) -> Result<Option<IngestedBatch>> {
    let t_ingest = Instant::now();
    let batch_desc = describe_batch_regions(batch_regions);

    if let Some(streams) = sample_streams {
        let (slots, ploidy_contexts, region_plans) = build_batch_slots_and_region_plans(
            batch_regions,
            emit_targets,
            sample_names,
            ploidy_config,
        );
        if slots.is_empty() {
            return Ok(None);
        }
        let num_tasks = streams.len();

        let run_one_stream = |sample_idx: usize,
                              mut stream: SampleStreamState<'a>|
         -> Result<((usize, SampleStreamState<'a>), IngestTaskOutput)> {
            let t_task = Instant::now();
            let pos_before = stream.total_bytes_consumed();
            let mut sample_counters = IoCounters::default();
            let mut region_chunks = Vec::with_capacity(region_plans.len());
            let sample_name = &samples[sample_idx].sample_name;
            for rp in &region_plans {
                let (sparse, c) = stream
                    .read_region(
                        rp.contig_name,
                        rp.target_rank,
                        contig_ranks,
                        rp.start,
                        rp.end,
                        rp.window_size,
                    )
                    .with_context(|| {
                        format!(
                            "in sample '{}' ({})",
                            samples[sample_idx].sample_name,
                            samples[sample_idx].vcf_path.display()
                        )
                    })?;
                sample_counters.add_assign(c);
                for (_, buf) in &sparse {
                    ploidy_config.validate_sample_window(rp.contig_name, sample_name, buf)?;
                }
                if !sparse.is_empty() {
                    region_chunks.push((rp.region_slot_base, rp.region_start_win, sparse));
                }
            }
            let bytes_consumed = stream.total_bytes_consumed().saturating_sub(pos_before);
            let out = IngestTaskOutput {
                sample_idx,
                task_ns: t_task.elapsed().as_nanos() as u64,
                bytes_consumed,
                counters: sample_counters,
                region_chunks,
            };
            Ok(((sample_idx, stream), out))
        };

        let run_stream_wave = |mut wave: Vec<(usize, SampleStreamState<'a>)>|
         -> Result<Vec<((usize, SampleStreamState<'a>), IngestTaskOutput)>> {
            let wave_len = wave.len();
            if wave_len == 0 {
                return Ok(Vec::new());
            }
            if wave_len == 1 {
                let (sample_idx, stream) = wave.pop().unwrap();
                return Ok(vec![run_one_stream(sample_idx, stream)?]);
            }
            let queue = Mutex::new(wave);
            let aborted = AtomicBool::new(false);
            let results = (0..wave_len)
                .into_par_iter()
                .with_max_len(1)
                .map(
                    |_| -> Result<Option<((usize, SampleStreamState<'a>), IngestTaskOutput)>> {
                        if aborted.load(Ordering::Relaxed) {
                            return Ok(None);
                        }
                        let next = queue.lock().unwrap().pop();
                        let Some((sample_idx, stream)) = next else {
                            return Ok(None);
                        };
                        match run_one_stream(sample_idx, stream) {
                            Ok(done) => Ok(Some(done)),
                            Err(e) => {
                                aborted.store(true, Ordering::Relaxed);
                                Err(e)
                            }
                        }
                    },
                )
                .collect::<Result<Vec<_>>>()?;
            Ok(results.into_iter().flatten().collect())
        };

        let slot_count = slots.len().max(1);
        let ring = ring.expect("stream mode requires RingPrefetcher");
        let mut ready_streams = Vec::with_capacity(num_tasks);
        let mut pending_streams = Vec::new();
        for (sample_idx, stream) in std::mem::take(streams) {
            let ewma_per_win = sample_ewma_bytes_per_win
                .as_deref()
                .and_then(|s| s.get(sample_idx).copied())
                .unwrap_or(0);
            let expected_bytes = ewma_per_win.saturating_mul(slot_count);
            let cur_rem = stream.cur_buf_remaining();
            let is_ready = stream.is_eof()
                || ring.slot_has_ready_or_done(sample_idx)
                || (expected_bytes > 0
                    && cur_rem >= expected_bytes.saturating_add(expected_bytes / 4));
            if is_ready {
                ready_streams.push((sample_idx, stream));
            } else {
                pending_streams.push((sample_idx, stream));
            }
        }

        if !pending_streams.is_empty() {
            pending_streams.sort_unstable_by_key(|(sample_idx, stream)| {
                let ewma_per_win = sample_ewma_bytes_per_win
                    .as_deref()
                    .and_then(|s| s.get(*sample_idx).copied())
                    .unwrap_or(0);
                let expected = ewma_per_win.saturating_mul(slot_count).max(16 * 1024) as u64;
                let runway = (stream.cur_buf_remaining() as u64).saturating_mul(1024) / expected;
                (runway, *sample_idx)
            });
            let pending_indices: Vec<usize> =
                pending_streams.iter().map(|(idx, _)| *idx).collect();
            ring.mark_urgent(&pending_indices);
        }

        let sort_by_cpu_ewma = |wave: &mut [(usize, SampleStreamState<'a>)]| {
            wave.sort_unstable_by_key(|(sample_idx, _)| {
                let ewma = sample_ewma_ns
                    .as_deref()
                    .and_then(|s| s.get(*sample_idx).copied())
                    .unwrap_or(0);
                (ewma, std::cmp::Reverse(*sample_idx))
            });
        };

        sort_by_cpu_ewma(&mut ready_streams);
        let mut completed = run_stream_wave(ready_streams)?;

        if !pending_streams.is_empty() {
            let mut cur_buffered_wave = Vec::new();
            let mut empty_pending = Vec::new();
            for (sample_idx, stream) in pending_streams {
                if should_run_in_cur_buffered_wave(
                    ring.slot_has_ready_or_done(sample_idx),
                    stream.cur_buf_remaining(),
                ) {
                    cur_buffered_wave.push((sample_idx, stream));
                } else {
                    empty_pending.push((sample_idx, stream));
                }
            }
            pending_streams = empty_pending;

            if !cur_buffered_wave.is_empty() {
                cur_buffered_wave.sort_unstable_by_key(|(sample_idx, _)| {
                    let ewma = sample_ewma_ns
                        .as_deref()
                        .and_then(|s| s.get(*sample_idx).copied())
                        .unwrap_or(0);
                    (
                        ring.slot_has_ready_or_done(*sample_idx),
                        ewma,
                        std::cmp::Reverse(*sample_idx),
                    )
                });
                let wave2_done = run_stream_wave(cur_buffered_wave)?;
                completed.extend(wave2_done);
            }
        }

        while !pending_streams.is_empty() {
            let pending_indices: Vec<usize> =
                pending_streams.iter().map(|(idx, _)| *idx).collect();
            let t_defer = Instant::now();
            let mut ready_ids = ring.wait_for_any_ready(&pending_indices);
            let defer_ns = t_defer.elapsed().as_nanos() as u64;

            let mut wave_streams = if ready_ids.is_empty() {
                std::mem::take(&mut pending_streams)
            } else {
                ready_ids.sort_unstable();
                let mut wave = Vec::with_capacity(ready_ids.len());
                let mut still_pending =
                    Vec::with_capacity(pending_streams.len().saturating_sub(ready_ids.len()));
                for entry in pending_streams {
                    if ready_ids.binary_search(&entry.0).is_ok() {
                        wave.push(entry);
                    } else {
                        still_pending.push(entry);
                    }
                }
                pending_streams = still_pending;
                if wave.is_empty() {
                    std::mem::take(&mut pending_streams)
                } else {
                    wave
                }
            };

            sort_by_cpu_ewma(&mut wave_streams);
            let mut wave_done = run_stream_wave(wave_streams)?;
            if defer_ns > 0 {
                for (_, out) in &mut wave_done {
                    out.counters.wait_ns += defer_ns;
                    out.counters.io_stall_ns += defer_ns;
                    out.task_ns += defer_ns;
                }
            }
            completed.extend(wave_done);
        }

        let slot_count_u64 = slot_count as u64;
        if let Some(ewma) = sample_ewma_ns {
            for (_, out) in &completed {
                if let Some(slot) = ewma.get_mut(out.sample_idx) {
                    let cpu_ns = out.task_ns.saturating_sub(out.counters.io_stall_ns);
                    let per_win = (cpu_ns / slot_count_u64).max(1);
                    *slot = if *slot == 0 {
                        per_win
                    } else {
                        (*slot * 3 + per_win) / 4
                    };
                }
            }
        }

        let mut ewma_bytes_opt = sample_ewma_bytes_per_win;
        if let Some(ewma_bytes) = ewma_bytes_opt.as_deref_mut() {
            for (_, out) in &completed {
                if out.bytes_consumed > 0
                    && let Some(slot) = ewma_bytes.get_mut(out.sample_idx)
                {
                    let per_win_bytes = (out.bytes_consumed as usize).div_ceil(slot_count);
                    *slot = if *slot == 0 {
                        per_win_bytes
                    } else if per_win_bytes > *slot {
                        (*slot + per_win_bytes) / 2
                    } else {
                        (*slot * 3 + per_win_bytes) / 4
                    };
                }
            }
        }

        let mut task_outputs = Vec::with_capacity(completed.len());
        streams.reserve(completed.len());
        let next_wins = if next_batch_windows > 0 {
            next_batch_windows
        } else {
            slot_count
        };
        let mut hints = Vec::with_capacity(completed.len());
        for ((sample_idx, stream), out) in completed {
            let ewma_per_win = ewma_bytes_opt
                .as_deref()
                .and_then(|s| s.get(sample_idx).copied())
                .unwrap_or(0);
            hints.push((
                sample_idx,
                stream.cur_buf_remaining(),
                ewma_per_win.saturating_mul(next_wins),
            ));
            streams.push((sample_idx, stream));
            task_outputs.push(out);
        }
        ring.update_batch_hints(&hints);

        return Ok(Some(assemble_ingested_batch(
            batch_idx,
            batch_desc,
            num_tasks,
            t_ingest,
            slots,
            ploidy_contexts,
            samples,
            task_outputs,
            sample_coverage,
        )));
    }

    let (slots, ploidy_contexts, tasks) = build_batch_slots_and_tasks(
        batch_regions,
        emit_targets,
        samples,
        sample_names,
        ploidy_config,
        split_large_regions,
    );
    if slots.is_empty() {
        return Ok(None);
    }
    let num_tasks = tasks.len();
    let task_outputs = tasks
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
                bytes_consumed: 0,
                counters,
                region_chunks,
            })
        })
        .collect::<Result<Vec<_>>>()?;

    Ok(Some(assemble_ingested_batch(
        batch_idx,
        batch_desc,
        num_tasks,
        t_ingest,
        slots,
        ploidy_contexts,
        samples,
        task_outputs,
        sample_coverage,
    )))
}

struct PipelineAccumulators {
    total_variant_sites: usize,
    next_seq_id: u64,
    ingest_parse_secs: f64,
    genotype_encode_secs: f64,
    total_counters: IoCounters,
    completed_windows: usize,
    fasta_clamped_records: usize,
    store_aborted: bool,
}

impl Default for PipelineAccumulators {
    fn default() -> Self {
        Self {
            total_variant_sites: 0,
            next_seq_id: 1,
            ingest_parse_secs: 0.0,
            genotype_encode_secs: 0.0,
            total_counters: IoCounters::default(),
            completed_windows: 0,
            fasta_clamped_records: 0,
            store_aborted: false,
        }
    }
}

fn finalize_cohort_and_store(
    vcf_writer: CohortVcfWriter,
    async_store_writer: Option<AsyncStoreWriter>,
    store_aborted: bool,
    verbose: bool,
) -> Result<(Option<PathBuf>, f64)> {
    if store_aborted {
        if let Some(st) = async_store_writer {
            st.abort()?;
        }
        bail!("background .glst store writer terminated unexpectedly");
    }
    if verbose {
        eprintln!("[globster] Finalizing output stream and writing index...");
    }
    let t_finish = Instant::now();
    let output_index_path = vcf_writer.finish_with_index()?;
    if let Some(st) = async_store_writer {
        let (store_stats, store_wr_secs) = st.finish()?;
        if verbose {
            eprintln!(
                "[globster] Wrote .glst store ({} batch(es), {} tile(s), {:.2} MiB, async_wr={:.2}s)",
                store_stats.batches_written,
                store_stats.tiles_written,
                store_stats.bytes_written as f64 / (1024.0 * 1024.0),
                store_wr_secs,
            );
        }
    }
    Ok((output_index_path, t_finish.elapsed().as_secs_f64()))
}

/// Resolved contig table and pipeline-to-store contig ID mapping for `--write-store`.
struct StoreContigPlan {
    /// Contigs written to the `.glst` store header and batch headers (dense IDs `0..k`).
    contigs: Vec<ContigInfo>,
    /// Maps a pipeline `contig_id` (from the full cohort contig table) to its store `contig_id`.
    pipeline_to_store_id: Vec<Option<u16>>,
}

impl StoreContigPlan {
    #[inline]
    fn lookup_contig_id(&self, pipeline_cid: u16) -> Option<u16> {
        self.pipeline_to_store_id
            .get(pipeline_cid as usize)
            .copied()
            .flatten()
    }

    #[inline]
    fn map_contig_id(&self, pipeline_cid: u16) -> Result<u16> {
        self.lookup_contig_id(pipeline_cid).ok_or_else(|| {
            anyhow::anyhow!(
                "internal error: pipeline contig_id {} is absent from .glst store contig plan",
                pipeline_cid
            )
        })
    }
}

/// Builds a `StoreContigPlan` whose store header contains `target_contigs` (re-indexed `0..k`,
/// taking the max contig `length` when `pipeline_contigs` has a larger or backfilled length) and
/// maps `pipeline_contigs` IDs to their corresponding store IDs.
fn build_store_contig_plan(
    pipeline_contigs: &[ContigInfo],
    target_contigs: &[ContigInfo],
) -> StoreContigPlan {
    let pipeline_len_by_name: HashMap<&str, Option<u32>> = pipeline_contigs
        .iter()
        .map(|c| (c.name.as_str(), c.length))
        .collect();
    let mut store_contigs = Vec::with_capacity(target_contigs.len());
    let mut store_id_by_name: HashMap<&str, u16> = HashMap::with_capacity(target_contigs.len());
    for (idx, c) in target_contigs.iter().enumerate() {
        let store_id = idx as u16;
        let pipeline_len = pipeline_len_by_name
            .get(c.name.as_str())
            .copied()
            .flatten();
        let length = match (c.length, pipeline_len) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        };
        store_contigs.push(ContigInfo {
            id: store_id,
            name: c.name.clone(),
            length,
        });
        store_id_by_name.insert(c.name.as_str(), store_id);
    }
    let max_pipeline_id = pipeline_contigs
        .iter()
        .map(|c| c.id as usize)
        .max()
        .unwrap_or(0);
    let mut pipeline_to_store_id = vec![None; pipeline_contigs.len().max(max_pipeline_id + 1)];
    for c in pipeline_contigs {
        if let Some(&store_id) = store_id_by_name.get(c.name.as_str()) {
            pipeline_to_store_id[c.id as usize] = Some(store_id);
        }
    }
    StoreContigPlan {
        contigs: store_contigs,
        pipeline_to_store_id,
    }
}

/// Validates `target_regions` (when present) for `--write-store` at `write_path` and returns the
/// filtered `StoreContigPlan` covering only the requested whole contigs (or all `pipeline_contigs`
/// when `target_regions` is `None`).
fn plan_write_store_contigs(
    write_path: &Path,
    pipeline_contigs: &[ContigInfo],
    target_regions: Option<&TargetRegions>,
) -> Result<StoreContigPlan> {
    if let Some(tr) = target_regions {
        tr.validate_whole_contigs(pipeline_contigs)
            .with_context(|| {
                format!(
                    "cannot use --write-store ({}) with --regions/-r/-R",
                    write_path.display()
                )
            })?;
        let filtered: Vec<ContigInfo> = pipeline_contigs
            .iter()
            .filter(|c| tr.contains_contig(&c.name))
            .cloned()
            .collect();
        Ok(build_store_contig_plan(pipeline_contigs, &filtered))
    } else {
        Ok(build_store_contig_plan(pipeline_contigs, pipeline_contigs))
    }
}

/// Returns `true` when `a` and `b` contain the exact same set of contig names (ignoring order).
fn store_contig_sets_match(a: &[ContigInfo], b: &[ContigInfo]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let set_a: HashSet<&str> = a.iter().map(|c| c.name.as_str()).collect();
    let set_b: HashSet<&str> = b.iter().map(|c| c.name.as_str()).collect();
    set_a == set_b
}

/// Formats up to 6 contig names from `contigs` for concise error messages.
fn format_contig_names(contigs: &[ContigInfo]) -> String {
    const MAX_SHOWN: usize = 6;
    if contigs.len() <= MAX_SHOWN {
        contigs
            .iter()
            .map(|c| c.name.as_str())
            .collect::<Vec<_>>()
            .join(", ")
    } else {
        let head = contigs
            .iter()
            .take(MAX_SHOWN)
            .map(|c| c.name.as_str())
            .collect::<Vec<_>>()
            .join(", ");
        format!("{head}, ... (+{} more)", contigs.len() - MAX_SHOWN)
    }
}

/// Verifies that appending `new_samples` (with optional `target_regions`) into an existing store
/// at `existing_path` whose contig table is `existing_contigs` will not create an asymmetric
/// store, returning the append `StoreContigPlan` preserving `existing_contigs` order.
fn resolve_append_store_plan(
    existing_path: &Path,
    existing_contigs: &[ContigInfo],
    pipeline_contigs: &[ContigInfo],
    requested_plan: &StoreContigPlan,
    target_regions: Option<&TargetRegions>,
    new_samples: &[SampleDataset],
) -> Result<StoreContigPlan> {
    if target_regions.is_some() {
        if !store_contig_sets_match(existing_contigs, &requested_plan.contigs) {
            bail!(
                "cannot append to .glst store {} (contigs: [{}]) with mismatched --regions/-r/-R contigs [{}]; pass matching whole-contig --regions or write to a new --write-store path",
                existing_path.display(),
                format_contig_names(existing_contigs),
                format_contig_names(&requested_plan.contigs)
            );
        }
        return Ok(build_store_contig_plan(pipeline_contigs, existing_contigs));
    }

    let existing_set: HashSet<&str> = existing_contigs.iter().map(|c| c.name.as_str()).collect();
    let extra_active: Vec<&ContigInfo> = pipeline_contigs
        .iter()
        .filter(|c| {
            !existing_set.contains(c.name.as_str())
                && new_samples.iter().any(|s| s.index.has_contig_data(&c.name))
        })
        .collect();
    if !extra_active.is_empty() {
        let extra_names: Vec<ContigInfo> = extra_active.into_iter().cloned().collect();
        let region_hint = if existing_contigs.len() <= 6 {
            let list: String = existing_contigs
                .iter()
                .map(|c| c.name.as_str())
                .collect::<Vec<_>>()
                .join(",");
            format!("pass matching --regions/-r/-R (e.g. -r {list})")
        } else {
            format!(
                "pass matching --regions/-R covering all {} store contigs",
                existing_contigs.len()
            )
        };
        bail!(
            "cannot append to .glst store {} (contigs: [{}]) because new input gVCFs contain data on additional contig(s) [{}]; {} or rebuild from raw gVCFs",
            existing_path.display(),
            format_contig_names(existing_contigs),
            format_contig_names(&extra_names),
            region_hint
        );
    }
    Ok(build_store_contig_plan(pipeline_contigs, existing_contigs))
}

/// Validates store options, `tile_size`, and sample-name uniqueness before creating output VCF/BCF
/// files when appending `new_samples` to an existing store opened as `existing`.
fn validate_append_target_preconditions(
    existing: &StoreReader,
    new_samples: &[SampleDataset],
    window_size: u32,
    options: StoreOptions,
) -> Result<()> {
    options.validate()?;
    if new_samples.is_empty() {
        return Ok(());
    }
    if existing.tile_size() != window_size {
        bail!(
            "cannot append to store {} with tile_size={} (requested tile_size={})",
            existing.path().display(),
            existing.tile_size(),
            window_size
        );
    }
    for s in new_samples {
        if existing.sample_index(&s.sample_name).is_some() {
            bail!(
                "cannot append duplicate sample '{}' to store {}",
                s.sample_name,
                existing.path().display()
            );
        }
    }
    Ok(())
}

/// Converts `samples` into `StoreSampleInput`s, taking their buffered raw header lines.
fn take_store_sample_inputs(samples: &mut [SampleDataset]) -> Vec<StoreSampleInput> {
    samples
        .iter_mut()
        .map(|s| StoreSampleInput {
            sample_name: s.sample_name.clone(),
            provenance: s.provenance.clone(),
            raw_header_lines: s.raw_header_lines.take(),
        })
        .collect()
}

/// Verifies that every contig in `requested_contigs` exists in `existing_contigs` when building a
/// new subset `.glst` store at `write_path` from an existing `--store` at `existing_path`.
fn validate_subset_rebuild_contigs(
    existing_path: &Path,
    existing_contigs: &[ContigInfo],
    write_path: &Path,
    requested_contigs: &[ContigInfo],
) -> Result<()> {
    let existing_set: HashSet<&str> = existing_contigs.iter().map(|c| c.name.as_str()).collect();
    for c in requested_contigs {
        if !existing_set.contains(c.name.as_str()) {
            bail!(
                "cannot write .glst store {} from --store {} for --regions/-r/-R contig '{}', which is not present in {} (contigs: [{}])",
                write_path.display(),
                existing_path.display(),
                c.name,
                existing_path.display(),
                format_contig_names(existing_contigs)
            );
        }
    }
    Ok(())
}

struct HeldWindowSlot {
    slot: WindowSlot,
    ploidy_ctx: ContigPloidyContext,
    has_variants: bool,
    sample_buffers: Vec<PackedWindowBuffer>,
    is_emitted_contig_continuation: bool,
    pending_right_migrations: Vec<(usize, crate::schema::VariantRecord)>,
}

fn prepend_held_window_slot(
    held: HeldWindowSlot,
    slots: &mut Vec<WindowSlot>,
    ploidy_contexts: &mut Vec<ContigPloidyContext>,
    slot_has_variants: &mut Vec<bool>,
    table: &mut Vec<Vec<PackedWindowBuffer>>,
) -> (bool, Vec<(usize, crate::schema::VariantRecord)>) {
    let mut held_slot = held.slot;
    let first_is_cont = held.is_emitted_contig_continuation;
    if slots.first().is_some_and(|s| s.contig_id == held_slot.contig_id) {
        held_slot.batch_contig_idx = slots[0].batch_contig_idx;
    } else {
        for s in slots.iter_mut() {
            s.batch_contig_idx += 1;
        }
        held_slot.batch_contig_idx = 0;
        ploidy_contexts.insert(0, held.ploidy_ctx);
    }
    slots.insert(0, held_slot);
    slot_has_variants.insert(0, held.has_variants);
    table.insert(0, held.sample_buffers);
    (first_is_cont, held.pending_right_migrations)
}

fn pop_held_window_slot(
    slots: &mut Vec<WindowSlot>,
    ploidy_contexts: &[ContigPloidyContext],
    slot_has_variants: &mut Vec<bool>,
    table: &mut Vec<Vec<PackedWindowBuffer>>,
    first_is_cont: bool,
    pending_right_migrations: Vec<(usize, crate::schema::VariantRecord)>,
) -> Option<HeldWindowSlot> {
    if !slots.last().is_some_and(|s| s.overlaps_fetch) {
        return None;
    }
    let mut tail_slot = slots.pop()?;
    let tail_has_vars = slot_has_variants.pop()?;
    let tail_bufs = table.pop()?;
    let tail_is_cont = if let Some(prev) = slots.last() {
        prev.overlaps_fetch
            && prev.contig_id == tail_slot.contig_id
            && u64::from(prev.win_end) + 1 == u64::from(tail_slot.win_start)
    } else {
        first_is_cont
    };
    let tail_ploidy = ploidy_contexts[tail_slot.batch_contig_idx].clone();
    tail_slot.batch_contig_idx = 0;
    Some(HeldWindowSlot {
        slot: tail_slot,
        ploidy_ctx: tail_ploidy,
        has_variants: tail_has_vars,
        sample_buffers: tail_bufs,
        is_emitted_contig_continuation: tail_is_cont,
        pending_right_migrations,
    })
}

#[inline]
fn update_last_emitted_fetched_contig(
    last_emitted: &mut Option<(u16, u32)>,
    emitted_slots: &[WindowSlot],
) {
    if let Some(last_fetched) = emitted_slots.iter().rfind(|s| s.overlaps_fetch) {
        *last_emitted = Some((last_fetched.contig_id, last_fetched.win_end));
    }
}

fn build_fasta_fetch_targets(
    emit_targets: Option<&TargetRegions>,
    fasta: Option<&crate::export::IndexedFasta>,
    active_contigs: &[ContigInfo],
    window_size: u32,
) -> Option<TargetRegions> {
    let (tr, fa) = (emit_targets?, fasta?);
    let pad_bp = (window_size / 2).max(1);
    let contig_lengths: HashMap<&str, u32> = active_contigs
        .iter()
        .filter_map(|c| {
            let len = fa
                .contig_length(&c.name)
                .and_then(|l| u32::try_from(l).ok())
                .or(c.length)?;
            Some((c.name.as_str(), len))
        })
        .collect();
    Some(tr.padded_right(pad_bp, &contig_lengths))
}

#[allow(clippy::too_many_arguments)]
fn normalize_batch_table(
    slots: &[WindowSlot],
    ploidy_contexts: &[ContigPloidyContext],
    slot_has_variants: &mut [bool],
    table: &mut [Vec<PackedWindowBuffer>],
    fasta: &crate::export::IndexedFasta,
    first_is_cont: bool,
    has_prepended_held: bool,
    prior_emitted_on_contig: Option<(u16, u32)>,
    inbound_from_prev_batch: Vec<(usize, crate::schema::VariantRecord)>,
) -> Result<(usize, Vec<(usize, crate::schema::VariantRecord)>)> {
    let specs: Vec<NormWindowSpec<'_>> = slots
        .iter()
        .enumerate()
        .map(|(i, s)| NormWindowSpec {
            contig_id: s.contig_id,
            contig_name: &s.contig_name,
            win_start: s.win_start,
            win_end: s.win_end,
            ploidy_ctx: Some(&ploidy_contexts[s.batch_contig_idx]),
            is_emitted_contig_continuation: i == 0 && first_is_cont,
            already_normalized: i == 0 && has_prepended_held,
            is_fetched: s.overlaps_fetch,
            prior_contig_floor: match prior_emitted_on_contig {
                Some((prev_cid, prev_end)) if prev_cid == s.contig_id => prev_end.saturating_add(1),
                _ => 1,
            },
        })
        .collect();
    normalize_window_table_in_place(
        &specs,
        slot_has_variants,
        table,
        fasta,
        inbound_from_prev_batch,
    )
}

fn emit_fasta_config_notes(
    target_regions: Option<&TargetRegions>,
    active_contigs: &[ContigInfo],
    window_size: u32,
) {
    if let Some(tr) = target_regions
        && tr.validate_whole_contigs(active_contigs).is_err()
    {
        let min_pad = (window_size / 2).max(1);
        eprintln!(
            "[globster] Note: --fasta is active with partial-contig --regions/-r/-R; 3' target edges are padded by at least {min_pad} bp (snapped to --window-size {window_size} bp) during ingest, though extreme repeats originating beyond the padded fetch window cannot shift left into the target interval."
        );
    }
    if window_size < 1_000 {
        eprintln!(
            "[globster] Note: --fasta is active with a small --window-size ({window_size} bp); cross-batch left-alignment lookbehind is bounded to 1 window ({window_size} bp)."
        );
    }
}

fn emit_fasta_seam_clamp_warning(clamped_records: usize, window_size: u32) {
    if clamped_records > 0 {
        eprintln!(
            "[globster] Warning: {clamped_records} variant record(s) reached the 1-window cross-batch lookbehind limit (--window-size {window_size} bp) during --fasta left-alignment and were clamped at a batch seam; increase --window-size or --macro-region-size for full left-alignment across long repeat tracts."
        );
    }
}

type EncodedBatchSlots = (Vec<Vec<(usize, EncodedWindowChunk)>>, usize);
type StoreLogInfo = (f64, f64, usize, StoreWriteBatchTiming);

fn encode_store_window_tiles(
    st: &AsyncStoreWriter,
    store_plan: &StoreContigPlan,
    slots: &[WindowSlot],
    window_size: u32,
    table: &[Vec<PackedWindowBuffer>],
    sample_start: usize,
) -> (Result<EncodedTileBatch>, f64) {
    let t_store = Instant::now();
    let encoded = slots
        .iter()
        .map(|s| {
            Ok((
                store_plan.map_contig_id(s.contig_id)?,
                (s.win_start - 1) / window_size,
                s.win_start,
            ))
        })
        .collect::<Result<Vec<(u16, u32, u32)>>>()
        .and_then(|meta| {
            st.encoder()
                .encode_window_tiles_slice(&meta, table, sample_start)
        });
    (encoded, t_store.elapsed().as_secs_f64())
}

fn format_store_log_note(info: Option<StoreLogInfo>, q_cap: usize) -> String {
    match info {
        Some((enc_s, wait_s, st_q, st_t)) => format!(
            ", store={:.2}s (wait={:.2}s, q={}/{}, prev_stwr={:.1}ms (write={:.1} reclaim={:.1}))",
            enc_s,
            wait_s,
            st_q,
            q_cap,
            st_t.total_us() as f64 / 1000.0,
            st_t.write_us as f64 / 1000.0,
            st_t.reclaim_us as f64 / 1000.0,
        ),
        None => String::new(),
    }
}

fn flatten_encoded_slots(
    per_slot: Vec<Vec<(usize, EncodedWindowChunk)>>,
    total_slices: usize,
) -> (usize, Vec<(usize, EncodedWindowChunk)>) {
    let mut batch_sites = 0usize;
    let mut chunks = Vec::with_capacity(total_slices);
    for (slot_idx, slot_chunks) in per_slot.into_iter().enumerate() {
        for (site_count, chunk) in slot_chunks {
            batch_sites += site_count;
            if !chunk.bytes.is_empty() {
                chunks.push((slot_idx, chunk));
            }
        }
    }
    (batch_sites, chunks)
}

#[allow(clippy::too_many_arguments)]
fn flush_held_window_slot(
    held: HeldWindowSlot,
    batch_writer: &mut BatchWriter<'_, '_>,
    window_size: u32,
    target_regions: Option<&TargetRegions>,
    filter_config: &FilterConfig,
    aggregator: &DefaultDeepVariantAggregator,
    output_format: crate::writer::OutputFormat,
    compression_level: u8,
    boundary_warnings: &BoundaryWarningTracker,
    next_seq_id: &mut u64,
    total_variant_sites: &mut usize,
    completed_windows: &mut usize,
    genotype_encode_secs: &mut f64,
) -> Result<bool> {
    let (per_slot_res, new_seq_id, geno_secs, _) = genotype_and_encode_batch_slots(
        std::slice::from_ref(&held.slot),
        std::slice::from_ref(&held.ploidy_ctx),
        &[held.has_variants],
        std::slice::from_ref(&held.sample_buffers),
        window_size,
        target_regions,
        filter_config,
        aggregator,
        output_format,
        compression_level,
        *next_seq_id,
        boundary_warnings,
    );
    *next_seq_id = new_seq_id;
    *genotype_encode_secs += geno_secs;
    let (per_slot, total_slices) = per_slot_res?;
    let (batch_sites, chunks) = flatten_encoded_slots(per_slot, total_slices);
    *total_variant_sites += batch_sites;
    let (writer_ok, _, _, _) = batch_writer.send_or_write(WriteBatch {
        contig_names: vec![held.slot.contig_name],
        chunks,
    })?;
    if !writer_ok {
        return Ok(false);
    }
    *completed_windows += 1;
    Ok(true)
}

#[allow(clippy::too_many_arguments)]
fn genotype_and_encode_batch_slots(
    slots: &[WindowSlot],
    ploidy_contexts: &[ContigPloidyContext],
    slot_has_variants: &[bool],
    table: &[Vec<PackedWindowBuffer>],
    window_size: u32,
    target_regions: Option<&TargetRegions>,
    filter_config: &FilterConfig,
    aggregator: &DefaultDeepVariantAggregator,
    output_format: crate::writer::OutputFormat,
    compression_level: u8,
    seq_id_start: u64,
    boundary_warnings: &BoundaryWarningTracker,
) -> (Result<EncodedBatchSlots>, u64, f64, f64) {
    let t_geno = Instant::now();
    let unify_max_us = AtomicU64::new(0);
    let unify_slot = |slot_idx: usize, sample_windows: &[PackedWindowBuffer]| -> Option<UnifiedWindow> {
        let slot = &slots[slot_idx];
        if !slot_has_variants[slot_idx] || !slot.overlaps_targets {
            return None;
        }
        let t_unify = Instant::now();
        let unified = unify_window_sites_with_carriers(
            sample_windows,
            slot.win_start,
            slot.win_end,
            slot.win_targets.as_deref(),
            Some(&ploidy_contexts[slot.batch_contig_idx]),
            filter_config.spanning_deletions,
        );
        unify_max_us.fetch_max(t_unify.elapsed().as_micros() as u64, Ordering::Relaxed);
        boundary_warnings.observe_unified_window(
            slot,
            window_size,
            sample_windows,
            &unified,
            target_regions,
            &ploidy_contexts[slot.batch_contig_idx],
        );
        Some(unified)
    };
    let encode_slot = |slot_idx: usize,
                       sample_windows: &[PackedWindowBuffer],
                       unified: &UnifiedWindow,
                       slot_base_id: u64|
     -> Result<Vec<(usize, EncodedWindowChunk)>> {
        let total_sites = unified.sites.len();
        if total_sites == 0 {
            return Ok(Vec::new());
        }
        let slot = &slots[slot_idx];
        let ploidy_ctx = Some(&ploidy_contexts[slot.batch_contig_idx]);
        let chunk_size = adaptive_site_par_chunk_size(sample_windows.len());
        let num_chunks = total_sites.div_ceil(chunk_size);
        let encode_range = |start: usize, end: usize| {
            let id_base = if slot_base_id == 0 {
                0
            } else {
                slot_base_id.saturating_add(start as u64)
            };
            encode_site_slice_indexed_for_format(
                slot.contig_id,
                &slot.contig_name,
                sample_windows,
                unified,
                start,
                end,
                slot.win_end,
                ploidy_ctx,
                filter_config,
                aggregator,
                output_format,
                compression_level,
                id_base,
            )
        };
        if num_chunks == 1 {
            return Ok(vec![encode_range(0, total_sites)?]);
        }
        (0..num_chunks)
            .into_par_iter()
            .with_max_len(1)
            .map(|chunk_idx| {
                let start = chunk_idx * chunk_size;
                encode_range(start, (start + chunk_size).min(total_sites))
            })
            .collect()
    };

    let (per_slot_res, new_next_seq_id) = if filter_config.id_mode == VariantIdMode::Sequential {
        let unified_slots: Vec<Option<UnifiedWindow>> = table
            .par_iter()
            .with_max_len(1)
            .enumerate()
            .map(|(i, sw)| unify_slot(i, sw))
            .collect();
        let mut cur_seq_id = seq_id_start;
        let mut slot_base_ids = Vec::with_capacity(slots.len());
        for u_opt in &unified_slots {
            slot_base_ids.push(cur_seq_id);
            if let Some(u) = u_opt {
                cur_seq_id = cur_seq_id.saturating_add(u.sites.len() as u64);
            }
        }
        let res: Result<Vec<Vec<(usize, EncodedWindowChunk)>>> = unified_slots
            .into_par_iter()
            .with_max_len(1)
            .enumerate()
            .map(|(i, u_opt)| match u_opt {
                Some(u) => encode_slot(i, &table[i], &u, slot_base_ids[i]),
                None => Ok(Vec::new()),
            })
            .collect();
        (res, cur_seq_id)
    } else {
        let res: Result<Vec<Vec<(usize, EncodedWindowChunk)>>> = table
            .par_iter()
            .with_max_len(1)
            .enumerate()
            .map(|(i, sw)| match unify_slot(i, sw) {
                Some(u) => encode_slot(i, sw, &u, 0),
                None => Ok(Vec::new()),
            })
            .collect();
        (res, seq_id_start)
    };

    let elapsed = t_geno.elapsed().as_secs_f64();
    let unify_max_ms = unify_max_us.load(Ordering::Relaxed) as f64 / 1000.0;
    match per_slot_res {
        Ok(per_slot) => {
            let total_slices = per_slot.iter().map(Vec::len).sum();
            (Ok((per_slot, total_slices)), new_next_seq_id, elapsed, unify_max_ms)
        }
        Err(e) => (Err(e), seq_id_start, elapsed, unify_max_ms),
    }
}

/// Executes the end-to-end `GLobster` parallel Macro-Region gVCF merge pipeline.
pub fn run_merge_pipeline(config: &MergeConfig) -> Result<MergeStats> {
    if let Some(ref write_path) = config.write_store
        && let Some(ref tr) = config.target_regions
    {
        tr.preflight_whole_contigs().with_context(|| {
            format!(
                "cannot use --write-store ({}) with --regions/-r/-R",
                write_path.display()
            )
        })?;
    }
    if let Some(pvcf_path) = &config.base_pvcf {
        return run_pvcf_update_pipeline(config, pvcf_path);
    }
    if let Some(store_dir) = &config.input_store {
        return run_store_merge_pipeline(config, store_dir);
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
    let capture_raw_headers =
        config.write_store.is_some() && config.store_options.include_raw_headers;
    let wants_stream = config.io_config.mode != IoMode::Indexed
        && config.io_config.read_ahead_blocks != Some(0);
    let keep_indexes = config.target_regions.is_some() || !wants_stream;
    let (cohort, mut use_stream, mut stream_fallback_reason) = if wants_stream {
        let meta =
            load_cohort_metadata_full(&config.input_gvcfs, keep_indexes, capture_raw_headers)?;
        if meta.is_monotonically_ordered_for_targets(config.target_regions.as_ref()) {
            if !keep_indexes {
                trim_allocator_memory_startup();
            }
            (meta, true, None)
        } else {
            let full_meta = if keep_indexes {
                meta
            } else {
                load_cohort_metadata_full(&config.input_gvcfs, true, capture_raw_headers)?
            };
            warn_non_monotonic_gvcfs(config.target_regions.is_some());
            (full_meta, false, None)
        }
    } else {
        (
            load_cohort_metadata_full(&config.input_gvcfs, true, capture_raw_headers)?,
            false,
            None,
        )
    };

    let active_contigs = cohort.active_contigs();
    let num_threads = rayon::current_num_threads().max(1);
    let mut has_cached_fds = cohort.samples.iter().any(|s| s.file.is_some());
    let mut io_params = auto_stream_io_params_with_budget(
        cohort.samples.len(),
        use_stream,
        has_cached_fds,
        config.memory_budget_bytes,
        config.io_config.read_buffer_kb,
        config.io_config.read_ahead_blocks,
    );
    let mut cohort = if use_stream && io_params.read_ahead_blocks == 0 {
        use_stream = false;
        stream_fallback_reason =
            Some("stream read-ahead disabled or file handles uncached; falling back to indexed mode");
        let full_meta = if keep_indexes {
            cohort
        } else {
            load_cohort_metadata_full(&config.input_gvcfs, true, capture_raw_headers)?
        };
        has_cached_fds = full_meta.samples.iter().any(|s| s.file.is_some());
        io_params = auto_stream_io_params_with_budget(
            full_meta.samples.len(),
            false,
            has_cached_fds,
            config.memory_budget_bytes,
            config.io_config.read_buffer_kb,
            config.io_config.read_ahead_blocks,
        );
        full_meta
    } else {
        cohort
    };
    let buf_cap = io_params.buf_cap;
    let read_ahead_blocks = io_params.read_ahead_blocks;
    if config.allow_vcf {
        for s in &mut cohort.samples {
            s.allow_vcf = true;
        }
    }

    let store_contig_plan: Option<StoreContigPlan> = if let Some(ref write_dir) = config.write_store
    {
        config.store_options.validate()?;
        Some(plan_write_store_contigs(
            write_dir,
            &cohort.contigs,
            config.target_regions.as_ref(),
        )?)
    } else {
        None
    };

    let fasta: Option<crate::export::IndexedFasta> = config
        .fasta_path
        .as_deref()
        .map(|p| open_and_validate_fasta(p, &active_contigs, config.target_regions.as_ref()))
        .transpose()?;
    if fasta.is_some() {
        emit_fasta_config_notes(
            config.target_regions.as_ref(),
            &active_contigs,
            config.window_size,
        );
    }
    let padded_fetch_targets = build_fasta_fetch_targets(
        config.target_regions.as_ref(),
        fasta.as_ref(),
        &active_contigs,
        config.window_size,
    );
    let macro_regions = plan_macro_regions_with_targets(
        &active_contigs,
        config.macro_region_size,
        config.window_size,
        padded_fetch_targets
            .as_ref()
            .or(config.target_regions.as_ref()),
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

    let provenance_inputs: Vec<crate::index::SampleCallerProvenance> =
        cohort.samples.iter().map(|s| s.provenance.clone()).collect();
    let mut extra_header_lines =
        crate::writer::build_cohort_provenance_lines(&provenance_inputs, &config.filter_config);
    if fasta.is_some() {
        extra_header_lines.push(String::from("##GLobster_fasta_norm=true"));
    }
    let header_metadata = crate::writer::HeaderMetadata {
        extra_header_lines,
        extra_info: config.filter_config.extra_info,
        emit_rnc: config.filter_config.emit_rnc,
        local_alleles: config.filter_config.local_alleles,
    };
    let mut vcf_writer = CohortVcfWriter::create_with_metadata(
        &config.output_vcf,
        &cohort.contigs,
        &sample_names,
        effective_index_format,
        config.io_config.compression_level,
        &header_metadata,
    )?;
    let store_writer: Option<StoreWriter> = if let Some(ref write_dir) = config.write_store {
        let store_plan = store_contig_plan
            .as_ref()
            .expect("store_contig_plan populated when write_store is Some");
        let store_inputs = take_store_sample_inputs(&mut cohort.samples);
        Some(StoreWriter::create(
            write_dir,
            &store_plan.contigs,
            &store_inputs,
            config.window_size,
            config.store_options,
        )?)
    } else {
        None
    };
    let store_writer_q_cap = recommended_store_writer_queue_depth(config.memory_budget_bytes);
    let async_store_writer: Option<AsyncStoreWriter> = store_writer
        .map(|sw| AsyncStoreWriter::spawn(sw, store_writer_q_cap))
        .transpose()?;
    let output_format = vcf_writer.output_format();
    let aggregator = DefaultDeepVariantAggregator;

    let mut acc = PipelineAccumulators::default();
    let mut write_index_secs = 0.0f64;

    let num_samples = cohort.samples.len();
    let max_batch_windows = compute_max_batch_windows(
        num_samples,
        config.window_size,
        config.macro_region_size,
        num_threads,
        config.memory_budget_bytes,
    );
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

    let use_ring = read_ahead_blocks > 0;

    let (ring_prefetcher, reader_bounds) = if use_ring {
        let initial_readers = num_threads.min(num_samples).max(1);
        let max_readers = if config.io_config.adaptive_io {
            initial_readers
                .saturating_mul(2)
                .min(num_samples)
                .max(initial_readers)
        } else {
            initial_readers
        };
        let ring = spawn_sample_ring(
            &mut cohort.samples,
            &macro_regions,
            config.target_regions.is_some(),
            buf_cap,
            read_ahead_blocks,
            initial_readers,
            max_readers,
            true,
        )?;
        (Some(ring), Some((initial_readers, max_readers)))
    } else {
        (None, None)
    };

    let ingest_threads = ingest_pool_thread_count(num_threads, num_samples, use_stream);
    let ingest_pool = if batches.is_empty() {
        None
    } else {
        match build_ingest_thread_pool(ingest_threads) {
            Ok(pool) => Some(pool),
            Err(err) => {
                if config.verbose {
                    eprintln!(
                        "[globster] Warning: failed spawning dedicated ingest pool ({ingest_threads} threads: {err}); falling back to shared Rayon pool"
                    );
                }
                None
            }
        }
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
        let io_desc = match (use_ring, reader_bounds, config.io_config.adaptive_io) {
            (true, Some((init, max_r)), true) if max_r > init => format!("{init}..{max_r} (adaptive)"),
            (true, Some((init, _)), _) => format!("{init}"),
            _ => format!("{num_threads} (shared)"),
        };
        let ingest_pool_desc = if ingest_pool.is_some() {
            ingest_threads.to_string()
        } else {
            String::from("shared")
        };
        let ring_desc = if use_ring {
            format!("{read_ahead_blocks}x{}KiB", buf_cap / 1024)
        } else {
            String::from("off")
        };
        let mut extra_flags = String::new();
        if let Some(budget) = config.memory_budget_bytes {
            if budget >= 1024 * 1024 * 1024 {
                extra_flags.push_str(&format!(
                    ", mem_budget={:.1}GiB",
                    budget as f64 / (1024.0 * 1024.0 * 1024.0)
                ));
            } else {
                extra_flags.push_str(&format!(", mem_budget={}MiB", budget / (1024 * 1024)));
            }
        }
        eprintln!(
            "[globster] Planned {} batch(es) across {} macro-region(s) (max {} windows/batch, window={} bp) | io_mode={}, buf={} KiB, io_readers={}, ingest_pool={}, ring={}, zlevel={}{}",
            total_batches,
            macro_regions.len(),
            max_batch_windows,
            config.window_size,
            if use_stream { "stream" } else { "indexed" },
            buf_cap / 1024,
            io_desc,
            ingest_pool_desc,
            ring_desc,
            config.io_config.compression_level,
            extra_flags,
        );
    }

    let split_large_regions = num_samples < num_threads * 4;
    let contig_ranks = build_stream_contig_ranks(&cohort.contigs, config.target_regions.as_ref());

    let last_writer_timing = WriterTimingAtomics::default();
    let last_writer_timing_ref = &last_writer_timing;
    let boundary_warnings = BoundaryWarningTracker::default();
    let boundary_warnings_ref = &boundary_warnings;
    let sample_coverage = SampleCoverageTracker::new(cohort.samples.len());
    let sample_coverage_ref = &sample_coverage;

    let loop_writer_secs = std::thread::scope(|scope| -> Result<f64> {
        let mut batch_writer = {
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
            BatchWriter {
                tx,
                handle,
                last_timing: last_writer_timing_ref,
            }
        };

        let mut mem_log = MemLogCache::new();
        let mut verbose_gate = VerboseLogGate::new();
        let async_store_ref = async_store_writer.as_ref();
        let store_plan_ref = store_contig_plan.as_ref();
        let fasta_ref = fasta.as_ref();
        let mut carry_slot: Option<HeldWindowSlot> = None;
        let mut last_emitted_on_contig: Option<(u16, u32)> = None;
        let mut process_in_memory_batch = |ingested: IngestedBatch,
                                           ingest_wait_secs: f64,
                                           batch_writer: &mut BatchWriter<'_, '_>,
                                           acc: &mut PipelineAccumulators,
                                           mem_log: &mut MemLogCache,
                                           verbose_gate: &mut VerboseLogGate|
         -> Result<bool> {
            let IngestedBatch {
                batch_idx,
                batch_desc,
                num_tasks,
                mut slots,
                mut ploidy_contexts,
                mut slot_has_variants,
                mut table,
                stats: ingest_stats,
            } = ingested;

            let orig_num_slots = slots.len();
            acc.ingest_parse_secs += ingest_stats.ingest_wall_secs;
            acc.total_counters.add_assign(ingest_stats.counters);
            let pct_before = if total_planned_windows > 0 {
                (acc.completed_windows as f64) * 100.0 / (total_planned_windows as f64)
            } else {
                0.0
            };

            if config.verbose && (batch_idx == 0 || total_batches <= 20) {
                let active_windows = (0..orig_num_slots)
                    .filter(|&i| slot_has_variants[i] && slots[i].overlaps_targets)
                    .count();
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
                    orig_num_slots,
                    format_ingest_diagnostics(&ingest_stats),
                    mem_log.get(false),
                );
            }

            let (store_log_info, per_slot_res, new_next_seq_id, batch_geno_secs, unify_max_ms) =
                if let Some(fa) = fasta_ref {
                    // Keep .glst pure: encode raw ingested buffers BEFORE in-memory normalization.
                    let store_log_info = if let Some(st) = async_store_ref {
                        let store_plan = store_plan_ref
                            .expect("store_contig_plan populated when async_store_writer is Some");
                        let (enc_res, store_enc_secs) = encode_store_window_tiles(
                            st,
                            store_plan,
                            &slots,
                            config.window_size,
                            &table,
                            0,
                        );
                        let (st_ok, st_wait_secs, st_q, st_timing) = st.send(enc_res?)?;
                        if !st_ok {
                            acc.store_aborted = true;
                            return Ok(false);
                        }
                        Some((store_enc_secs, st_wait_secs, st_q, st_timing))
                    } else {
                        None
                    };

                    let mut first_is_cont = false;
                    let mut has_prepended_held = false;
                    let mut inbound_right = Vec::new();
                    if let Some(held) = carry_slot.take() {
                        let contiguous = slots.first().is_some_and(|first| {
                            first.overlaps_fetch
                                && held.slot.contig_id == first.contig_id
                                && u64::from(held.slot.win_end) + 1 == u64::from(first.win_start)
                        });
                        if contiguous {
                            (first_is_cont, inbound_right) = prepend_held_window_slot(
                                held,
                                &mut slots,
                                &mut ploidy_contexts,
                                &mut slot_has_variants,
                                &mut table,
                            );
                            has_prepended_held = true;
                        } else {
                            let flushed_contig_end = (held.slot.contig_id, held.slot.win_end);
                            if !flush_held_window_slot(
                                held,
                                batch_writer,
                                config.window_size,
                                config.target_regions.as_ref(),
                                &config.filter_config,
                                &aggregator,
                                output_format,
                                config.io_config.compression_level,
                                boundary_warnings_ref,
                                &mut acc.next_seq_id,
                                &mut acc.total_variant_sites,
                                &mut acc.completed_windows,
                                &mut acc.genotype_encode_secs,
                            )? {
                                return Ok(false);
                            }
                            last_emitted_on_contig = Some(flushed_contig_end);
                        }
                    }

                    let (clamped, outbound_right) = normalize_batch_table(
                        &slots,
                        &ploidy_contexts,
                        &mut slot_has_variants,
                        &mut table,
                        fa,
                        first_is_cont,
                        has_prepended_held,
                        last_emitted_on_contig,
                        inbound_right,
                    )?;
                    acc.fasta_clamped_records += clamped;
                    carry_slot = pop_held_window_slot(
                        &mut slots,
                        &ploidy_contexts,
                        &mut slot_has_variants,
                        &mut table,
                        first_is_cont,
                        outbound_right,
                    );
                    if slots.is_empty() {
                        return Ok(true);
                    }
                    update_last_emitted_fetched_contig(&mut last_emitted_on_contig, &slots);

                    let (per_slot_res, new_seq_id, geno_secs, unify_max_ms) =
                        genotype_and_encode_batch_slots(
                            &slots,
                            &ploidy_contexts,
                            &slot_has_variants,
                            &table,
                            config.window_size,
                            config.target_regions.as_ref(),
                            &config.filter_config,
                            &aggregator,
                            output_format,
                            config.io_config.compression_level,
                            acc.next_seq_id,
                            boundary_warnings_ref,
                        );
                    (store_log_info, per_slot_res, new_seq_id, geno_secs, unify_max_ms)
                } else {
                    // Phase 2: Overlap .glst tile compression with per-window unification/genotyping.
                    let (store_out, (per_slot_res, new_seq_id, geno_secs, unify_max_ms)) =
                        rayon::join(
                            || {
                                async_store_ref.map(|st| {
                                    let store_plan = store_plan_ref.expect(
                                        "store_contig_plan populated when async_store_writer is Some",
                                    );
                                    encode_store_window_tiles(
                                        st,
                                        store_plan,
                                        &slots,
                                        config.window_size,
                                        &table,
                                        0,
                                    )
                                })
                            },
                            || {
                                genotype_and_encode_batch_slots(
                                    &slots,
                                    &ploidy_contexts,
                                    &slot_has_variants,
                                    &table,
                                    config.window_size,
                                    config.target_regions.as_ref(),
                                    &config.filter_config,
                                    &aggregator,
                                    output_format,
                                    config.io_config.compression_level,
                                    acc.next_seq_id,
                                    boundary_warnings_ref,
                                )
                            },
                        );
                    let store_log_info = if let (Some(st), Some((enc_res, store_enc_secs))) =
                        (async_store_ref, store_out)
                    {
                        let (st_ok, st_wait_secs, st_q, st_timing) = st.send(enc_res?)?;
                        if !st_ok {
                            acc.store_aborted = true;
                            return Ok(false);
                        }
                        Some((store_enc_secs, st_wait_secs, st_q, st_timing))
                    } else {
                        None
                    };
                    (store_log_info, per_slot_res, new_seq_id, geno_secs, unify_max_ms)
                };

            let emit_slots = slots.len();
            drop(table);
            acc.next_seq_id = new_next_seq_id;
            acc.genotype_encode_secs += batch_geno_secs;
            let (per_slot, total_slices) = per_slot_res?;
            let (batch_sites, chunks) = flatten_encoded_slots(per_slot, total_slices);
            acc.total_variant_sites += batch_sites;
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
            acc.completed_windows += emit_slots;

            if config.verbose {
                let pct_after = if total_planned_windows > 0 {
                    (acc.completed_windows as f64) * 100.0 / (total_planned_windows as f64)
                } else {
                    100.0
                };
                if verbose_gate.should_log(batch_idx, total_batches, pct_after) {
                    let store_note = format_store_log_note(store_log_info, store_writer_q_cap);
                    eprintln!(
                        "[globster] [batch {}/{} | {:.1}% | +{:.1}s] Completed {}: ingest={:.2}s (wait={:.2}s, {}), geno={:.2}s (unify_max={:.0}ms, slices={}), write_wait={:.2}s (q={}/{}, prev_writer={:.1}ms (idx={:.1} write={:.1} reclaim={:.1})){} | +{} sites (total: {} sites){}",
                        batch_idx + 1,
                        total_batches,
                        pct_after,
                        pipeline_start.elapsed().as_secs_f64(),
                        batch_desc,
                        ingest_stats.ingest_wall_secs,
                        ingest_wait_secs,
                        format_ingest_diagnostics(&ingest_stats),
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
                        store_note,
                        batch_sites,
                        acc.total_variant_sites,
                        mem_log.get(batch_idx + 1 == total_batches),
                    );
                }
            }
            Ok(true)
        };

        let ring_ref = ring_prefetcher.as_ref();
        let adaptive_enabled = use_ring && config.io_config.adaptive_io;
        let (adaptive_init, adaptive_max) = reader_bounds.unwrap_or((1, 1));
        let mut adaptive_io = AdaptiveIoController::new(adaptive_enabled, adaptive_init, adaptive_max);

        let (tx_ingest, rx_ingest) = std::sync::mpsc::sync_channel::<IngestedBatch>(1);
        let batches_ref = &batches;
        let emit_targets_ref = config.target_regions.as_ref();
        let samples_ref = &cohort.samples;
        let sample_names_ref = &sample_names;
        let contig_ranks_ref = &contig_ranks;
        let ploidy_ref = &config.ploidy_config;
        let allow_vcf = config.allow_vcf;
        let verbose = config.verbose;

        let ingest_handle = std::thread::Builder::new()
            .name(String::from("globster-ing"))
            .spawn_scoped(scope, move || -> Result<()> {
                let mut sample_ewma_ns = vec![0u64; samples_ref.len()];
                let mut sample_ewma_bytes_per_win = vec![0usize; samples_ref.len()];
                let mut streams = ring_ref.map(|ring| {
                    (0..samples_ref.len())
                        .map(|i| (i, SampleStreamState::new(i, ring).with_allow_vcf(allow_vcf)))
                        .collect::<Vec<_>>()
                });

                for (batch_idx, batch_regions) in batches_ref.iter().enumerate() {
                    let next_batch_windows = batches_ref
                        .get(batch_idx + 1)
                        .map_or(0, |next| batch_window_count(next));
                    let mut run_ingest = || {
                        ingest_batch_in_memory(
                            batch_idx,
                            batch_regions,
                            emit_targets_ref,
                            samples_ref,
                            sample_names_ref,
                            contig_ranks_ref,
                            ploidy_ref,
                            split_large_regions,
                            buf_cap,
                            ring_ref,
                            streams.as_mut(),
                            Some(&mut sample_ewma_ns),
                            Some(&mut sample_ewma_bytes_per_win),
                            next_batch_windows,
                            sample_coverage_ref,
                        )
                    };
                    let maybe_ingested = match ingest_pool.as_ref() {
                        Some(pool) => pool.install(run_ingest),
                        None => run_ingest(),
                    }?;
                    if let Some(ingested) = maybe_ingested {
                        apply_adaptive_io_observation(
                            &mut adaptive_io,
                            ring_ref,
                            batch_idx,
                            &ingested.stats,
                            verbose,
                        );
                        if tx_ingest.send(ingested).is_err() {
                            break;
                        }
                    }
                }
                Ok(())
            })
            .context("failed spawning background ingest thread")?;

        let mut loop_res: Result<()> = Ok(());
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
                &mut verbose_gate,
            ) {
                Ok(true) => {}
                Ok(false) => break,
                Err(e) => {
                    loop_res = Err(e);
                    break;
                }
            }
        }
        if loop_res.is_ok()
            && !acc.store_aborted
            && let Some(held) = carry_slot.take()
            && let Err(e) = flush_held_window_slot(
                held,
                &mut batch_writer,
                config.window_size,
                config.target_regions.as_ref(),
                &config.filter_config,
                &aggregator,
                output_format,
                config.io_config.compression_level,
                boundary_warnings_ref,
                &mut acc.next_seq_id,
                &mut acc.total_variant_sites,
                &mut acc.completed_windows,
                &mut acc.genotype_encode_secs,
            )
        {
            loop_res = Err(e);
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
    })?;
    write_index_secs += loop_writer_secs;

    let (output_index_path, finalize_secs) = finalize_cohort_and_store(
        vcf_writer,
        async_store_writer,
        acc.store_aborted,
        config.verbose,
    )?;
    write_index_secs += finalize_secs;
    let boundary_warnings = boundary_warnings.into_summary();
    boundary_warnings.emit_stderr(
        config.target_regions.is_some() || config.verbose,
        config.filter_config.spanning_deletions,
    );
    let input_warnings = sample_coverage.into_summary(&sample_names);
    input_warnings.emit_stderr(config.allow_vcf);
    emit_fasta_seam_clamp_warning(acc.fasta_clamped_records, config.window_size);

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
        boundary_warnings,
        input_warnings,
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

/// Reconciles aggregate caller provenance across existing base pVCF profiles
/// (`pvcf_provenance`), any supplied existing gVCF provenances (`supplied_existing`, full or
/// partial Strategy 1), and newly added samples (`new_provenance`) in O(N).
///
/// If a supplied existing gVCF's provenance does not match any profile in `pvcf_provenance`,
/// the remaining `num_unsupplied` slots are filled best-effort from `pvcf_provenance` while
/// preserving total sample count.
fn reconcile_pvcf_provenance(
    pvcf_provenance: &[crate::index::SampleCallerProvenance],
    supplied_existing: &[Option<&crate::index::SampleCallerProvenance>],
    new_provenance: &[&crate::index::SampleCallerProvenance],
) -> Vec<crate::index::SampleCallerProvenance> {
    let num_existing = supplied_existing.len();
    let mut supplied_counts: HashMap<&crate::index::SampleCallerProvenance, usize> =
        HashMap::new();
    let mut num_supplied = 0usize;
    for &prov in supplied_existing.iter().flatten() {
        *supplied_counts.entry(prov).or_insert(0) += 1;
        num_supplied += 1;
    }

    let num_unsupplied = num_existing.saturating_sub(num_supplied);
    let mut unsupplied_provs = Vec::with_capacity(num_unsupplied);
    for prov in pvcf_provenance {
        if let Some(rem) = supplied_counts.get_mut(prov)
            && *rem > 0
        {
            *rem -= 1;
            continue;
        }
        if unsupplied_provs.len() < num_unsupplied {
            unsupplied_provs.push(prov.clone());
        }
    }
    let mut unsupplied_iter = unsupplied_provs.into_iter();

    let mut out = Vec::with_capacity(num_existing + new_provenance.len());
    for prov_opt in supplied_existing {
        if let Some(prov) = prov_opt {
            out.push((*prov).clone());
        } else {
            out.push(unsupplied_iter.next().unwrap_or_default());
        }
    }
    out.extend(new_provenance.iter().map(|p| (*p).clone()));
    out
}

fn run_store_merge_pipeline(
    config: &MergeConfig,
    store_dir: &std::path::Path,
) -> Result<MergeStats> {
    let _ = bgzf_compression_level(config.io_config.compression_level)?;
    let pipeline_start = Instant::now();
    let t_meta = Instant::now();

    let store_reader = StoreReader::open(store_dir)?;
    let capture_raw_headers =
        config.write_store.is_some() && config.store_options.include_raw_headers;
    let new_cohort = if config.input_gvcfs.is_empty() {
        None
    } else {
        Some(load_cohort_metadata_full(
            &config.input_gvcfs,
            true,
            capture_raw_headers,
        )?)
    };

    let (raw_new_samples, new_contigs) = match new_cohort {
        Some(nc) => (nc.samples, nc.contigs),
        None => (Vec::new(), Vec::new()),
    };

    let contigs = if new_contigs.is_empty() {
        store_reader.contigs().to_vec()
    } else {
        unify_contigs_for_update(store_reader.contigs(), &new_contigs)
    };
    let requested_store_plan: Option<StoreContigPlan> =
        if let Some(ref write_path) = config.write_store {
            let plan = plan_write_store_contigs(
                write_path,
                &contigs,
                config.target_regions.as_ref(),
            )?;
            if !raw_new_samples.is_empty()
                && let Some(ref tr) = config.target_regions
            {
                tr.validate_whole_contigs(&new_contigs).with_context(|| {
                    format!(
                        "cannot append incoming gVCFs to --write-store ({}) with --regions/-r/-R",
                        write_path.display()
                    )
                })?;
            }
            Some(plan)
        } else {
            None
        };

    let mut new_samples: Vec<SampleDataset> = Vec::with_capacity(raw_new_samples.len());
    for mut s in raw_new_samples {
        if store_reader.sample_index(&s.sample_name).is_some() {
            bail!(
                "sample '{}' in input gVCFs already exists in store {}",
                s.sample_name,
                store_dir.display()
            );
        }
        s.sample_id = (store_reader.num_samples() + new_samples.len()) as u32;
        s.allow_vcf = config.allow_vcf;
        new_samples.push(s);
    }
    let active_contigs: Vec<ContigInfo> = contigs
        .iter()
        .filter(|c| {
            store_reader.has_contig_data(&c.name)
                || new_samples.iter().any(|s| s.index.has_contig_data(&c.name))
        })
        .cloned()
        .collect();
    let fasta: Option<crate::export::IndexedFasta> = config
        .fasta_path
        .as_deref()
        .map(|p| open_and_validate_fasta(p, &active_contigs, config.target_regions.as_ref()))
        .transpose()?;
    if fasta.is_some() {
        emit_fasta_config_notes(
            config.target_regions.as_ref(),
            &active_contigs,
            config.window_size,
        );
    }
    let padded_fetch_targets = build_fasta_fetch_targets(
        config.target_regions.as_ref(),
        fasta.as_ref(),
        &active_contigs,
        config.window_size,
    );

    let macro_regions = plan_macro_regions_with_targets(
        &active_contigs,
        config.macro_region_size,
        config.window_size,
        padded_fetch_targets
            .as_ref()
            .or(config.target_regions.as_ref()),
    );
    let metadata_load_secs = t_meta.elapsed().as_secs_f64();

    let num_store = store_reader.num_samples();
    let num_new = new_samples.len();
    let total_samples = num_store + num_new;
    let mut all_sample_names = Vec::with_capacity(total_samples);
    all_sample_names.extend(store_reader.sample_names().iter().cloned());
    all_sample_names.extend(new_samples.iter().map(|s| s.sample_name.clone()));

    let mut provenance_inputs = Vec::with_capacity(total_samples);
    provenance_inputs.extend(store_reader.sample_provenance().iter().cloned());
    provenance_inputs.extend(new_samples.iter().map(|s| s.provenance.clone()));

    let effective_index_format = if config.index_format == OutputIndexFormat::Tbi
        && contigs
            .iter()
            .any(|c| c.length.unwrap_or(0) > TABIX_MAX_CONTIG_LEN)
    {
        OutputIndexFormat::Csi
    } else {
        config.index_format
    };

    let mut extra_header_lines =
        crate::writer::build_cohort_provenance_lines(&provenance_inputs, &config.filter_config);
    if fasta.is_some() {
        extra_header_lines.push(String::from("##GLobster_fasta_norm=true"));
    }
    let header_metadata = crate::writer::HeaderMetadata {
        extra_header_lines,
        extra_info: config.filter_config.extra_info,
        emit_rnc: config.filter_config.emit_rnc,
        local_alleles: config.filter_config.local_alleles,
    };
    // Validate store write/append contig compatibility before creating the output VCF/BCF.
    enum StoreWriteMode {
        InPlaceAppend(StoreContigPlan),
        CloneAppend(StoreContigPlan),
        RebuildCreate(StoreContigPlan),
    }
    let store_write_mode: Option<StoreWriteMode> = if let Some(ref write_path) = config.write_store
    {
        config.store_options.validate()?;
        let req_plan = requested_store_plan
            .expect("requested_store_plan populated when write_store is Some");
        if same_file_path(store_dir, write_path) {
            let append_plan = resolve_append_store_plan(
                store_dir,
                store_reader.contigs(),
                &contigs,
                &req_plan,
                config.target_regions.as_ref(),
                &new_samples,
            )?;
            validate_append_target_preconditions(
                &store_reader,
                &new_samples,
                config.window_size,
                config.store_options,
            )?;
            Some(StoreWriteMode::InPlaceAppend(append_plan))
        } else if config.target_regions.is_none() {
            let append_plan = resolve_append_store_plan(
                store_dir,
                store_reader.contigs(),
                &contigs,
                &req_plan,
                None,
                &new_samples,
            )?;
            if config.window_size == store_reader.tile_size()
                && config.store_options.external_index == store_reader.external_index()
            {
                Some(StoreWriteMode::CloneAppend(append_plan))
            } else {
                Some(StoreWriteMode::RebuildCreate(append_plan))
            }
        } else {
            validate_subset_rebuild_contigs(
                store_dir,
                store_reader.contigs(),
                write_path,
                &req_plan.contigs,
            )?;
            if store_contig_sets_match(store_reader.contigs(), &req_plan.contigs)
                && config.window_size == store_reader.tile_size()
                && config.store_options.external_index == store_reader.external_index()
            {
                let append_plan = build_store_contig_plan(&contigs, store_reader.contigs());
                Some(StoreWriteMode::CloneAppend(append_plan))
            } else {
                Some(StoreWriteMode::RebuildCreate(req_plan))
            }
        }
    } else {
        None
    };

    let mut vcf_writer = CohortVcfWriter::create_with_metadata(
        &config.output_vcf,
        &contigs,
        &all_sample_names,
        effective_index_format,
        config.io_config.compression_level,
        &header_metadata,
    )?;
    let output_format = vcf_writer.output_format();
    let aggregator = DefaultDeepVariantAggregator;

    let mut active_store_plan: Option<StoreContigPlan> = None;
    let store_writer: Option<(StoreWriter, bool)> = if let (Some(write_path), Some(mode)) =
        (config.write_store.as_ref(), store_write_mode)
    {
        match mode {
            StoreWriteMode::InPlaceAppend(plan) => {
                if new_samples.is_empty() {
                    None
                } else {
                    let new_inputs = take_store_sample_inputs(&mut new_samples);
                    let sw = StoreWriter::open_for_append(
                        write_path,
                        &plan.contigs,
                        &new_inputs,
                        config.window_size,
                        config.store_options,
                    )?;
                    active_store_plan = Some(plan);
                    Some((sw, true))
                }
            }
            StoreWriteMode::CloneAppend(plan) => {
                if new_samples.is_empty() {
                    StoreWriter::copy_store(store_dir, write_path)?;
                    None
                } else {
                    let new_inputs = take_store_sample_inputs(&mut new_samples);
                    let sw = StoreWriter::clone_and_open_for_append(
                        store_dir,
                        write_path,
                        &plan.contigs,
                        &new_inputs,
                        config.window_size,
                        config.store_options,
                    )?;
                    active_store_plan = Some(plan);
                    Some((sw, true))
                }
            }
            StoreWriteMode::RebuildCreate(plan) => {
                let mut all_inputs: Vec<StoreSampleInput> = (0..num_store)
                    .map(|i| StoreSampleInput {
                        sample_name: store_reader.sample_names()[i].clone(),
                        provenance: store_reader.sample_provenance()[i].clone(),
                        raw_header_lines: store_reader.export_sample_raw_header(i),
                    })
                    .collect();
                all_inputs.extend(take_store_sample_inputs(&mut new_samples));
                let sw = StoreWriter::create(
                    write_path,
                    &plan.contigs,
                    &all_inputs,
                    config.window_size,
                    config.store_options,
                )?;
                active_store_plan = Some(plan);
                Some((sw, false))
            }
        }
    } else {
        None
    };
    let store_writer_q_cap = recommended_store_writer_queue_depth(config.memory_budget_bytes);
    let async_store_writer: Option<(AsyncStoreWriter, usize)> = store_writer
        .map(|(sw, append_only_new)| -> Result<(AsyncStoreWriter, usize)> {
            let sample_start = if append_only_new { num_store } else { 0 };
            Ok((
                AsyncStoreWriter::spawn(sw, store_writer_q_cap)?,
                sample_start,
            ))
        })
        .transpose()?;

    let num_threads = rayon::current_num_threads().max(1);
    let max_batch_windows = compute_max_batch_windows(
        total_samples.max(1),
        config.window_size,
        config.macro_region_size,
        num_threads,
        config.memory_budget_bytes,
    );
    let exec_regions = split_regions_for_batch_budget(&macro_regions, max_batch_windows);
    let batches = build_macro_batches(&exec_regions, max_batch_windows);
    let total_batches = batches.len();
    let total_planned_windows: usize = batches.iter().map(|b| batch_window_count(b)).sum();

    let store_smap: Vec<(usize, usize)> = (0..num_store).map(|i| (i, i)).collect();
    let wants_new_stream = if !new_samples.is_empty()
        && config.io_config.mode != IoMode::Indexed
        && config.io_config.read_ahead_blocks != Some(0)
    {
        if samples_are_monotonically_ordered(&new_samples, &contigs, config.target_regions.as_ref())
        {
            true
        } else {
            warn_non_monotonic_gvcfs(config.target_regions.is_some());
            false
        }
    } else {
        false
    };
    let store_prefetch_depth = recommended_store_prefetch_depth(config.memory_budget_bytes);
    let ingest_threads = ingest_pool_thread_count(num_threads, total_samples, wants_new_stream);
    let ingest_pool = if batches.is_empty() {
        None
    } else {
        build_ingest_thread_pool(ingest_threads).ok()
    };
    let store_io_pool = if batches.is_empty() {
        None
    } else {
        rayon::ThreadPoolBuilder::new()
            .num_threads(num_threads.min(8).max(1))
            .thread_name(|i| format!("globster-st-io-{i}"))
            .build()
            .ok()
    };
    let new_has_cached_fds = new_samples.iter().any(|s| s.file.is_some());
    let new_io_params = auto_stream_io_params_with_budget(
        num_new.max(1),
        wants_new_stream,
        new_has_cached_fds,
        config.memory_budget_bytes,
        config.io_config.read_buffer_kb,
        config.io_config.read_ahead_blocks,
    );
    let new_ring = if wants_new_stream && new_io_params.read_ahead_blocks > 0 {
        let readers = num_threads.min(num_new).max(1);
        Some(spawn_sample_ring(
            &mut new_samples,
            &macro_regions,
            config.target_regions.is_some(),
            new_io_params.buf_cap,
            new_io_params.read_ahead_blocks,
            readers,
            readers,
            false,
        )?)
    } else {
        None
    };
    let new_streams: Option<Vec<SampleStreamState<'_>>> = new_ring.as_ref().map(|ring| {
        (0..num_new)
            .map(|i| SampleStreamState::new(i, ring).with_allow_vcf(config.allow_vcf))
            .collect()
    });
    let new_sample_names: Vec<String> = new_samples.iter().map(|s| s.sample_name.clone()).collect();
    let new_sample_coverage = SampleCoverageTracker::new(num_new);
    let contig_ranks = build_stream_contig_ranks(&contigs, config.target_regions.as_ref());

    if config.verbose {
        eprintln!(
            "[globster] Merging from .glst store {} ({} store + {} new samples, {} active contigs, {} batches) in {:.2}s",
            store_dir.display(),
            num_store,
            num_new,
            active_contigs.len(),
            total_batches,
            metadata_load_secs
        );
    }

    let mut total_variant_sites = 0usize;
    let mut completed_windows = 0usize;
    let mut next_seq_id = 1u64;
    let mut ingest_parse_secs = 0.0f64;
    let mut genotype_encode_secs = 0.0f64;
    let mut write_index_secs = 0.0f64;
    let mut total_store_read_bytes = 0u64;
    let mut total_store_read_calls = 0usize;
    let mut total_store_pread_ns = 0u64;

    struct PrefetchedStoreBatch<'a> {
        batch_idx: usize,
        batch_desc: String,
        slots: Vec<WindowSlot>,
        ploidy_contexts: Vec<ContigPloidyContext>,
        region_plans: Vec<BatchRegionPlan<'a>>,
        prefetched_regions: Vec<(usize, usize, PrefetchedRegionTiles)>,
        read_bytes: u64,
        read_calls: usize,
        pread_ns: u64,
        io_secs: f64,
    }

    struct StoreIngestedBatch {
        batch_idx: usize,
        batch_desc: String,
        slots: Vec<WindowSlot>,
        ploidy_contexts: Vec<ContigPloidyContext>,
        slot_has_variants: Vec<bool>,
        table: Vec<Vec<PackedWindowBuffer>>,
        read_bytes: u64,
        read_calls: usize,
        pread_ns: u64,
        io_secs: f64,
        io_wait_secs: f64,
        ingest_secs: f64,
    }

    let last_writer_timing = WriterTimingAtomics::default();
    let last_writer_timing_ref = &last_writer_timing;
    let boundary_warnings = BoundaryWarningTracker::default();
    let boundary_warnings_ref = &boundary_warnings;

    let (loop_writer_secs, store_aborted, fasta_clamped_records) =
        std::thread::scope(|scope| -> Result<(f64, bool, usize)> {
            let mut batch_writer = {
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
                        last_writer_timing_ref.store(timing);
                        total_secs += t_write.elapsed().as_secs_f64();
                    }
                    Ok(total_secs)
                })
                .context("failed spawning background writer thread")?;
            BatchWriter {
                tx,
                handle,
                last_timing: last_writer_timing_ref,
            }
        };

        let (tx_prefetch, rx_prefetch) =
            std::sync::mpsc::sync_channel::<PrefetchedStoreBatch<'_>>(store_prefetch_depth);
        let (tx_ingest, rx_ingest) = std::sync::mpsc::sync_channel::<StoreIngestedBatch>(1);
        let batches_ref = &batches;
        let emit_targets_ref = config.target_regions.as_ref();
        let store_reader_ref = &store_reader;
        let store_smap_ref = &store_smap;
        let new_samples_ref = &new_samples;
        let new_sample_coverage_ref = &new_sample_coverage;
        let all_sample_names_ref = &all_sample_names;
        let ploidy_ref = &config.ploidy_config;
        let contig_ranks_ref = &contig_ranks;
        let new_ring_ref = new_ring.as_ref();
        let store_io_pool_ref = store_io_pool.as_ref();
        let ingest_pool_ref = ingest_pool.as_ref();
        let window_size = config.window_size;
        let new_buf_cap = new_io_params.buf_cap;

        let prefetch_handle = std::thread::Builder::new()
            .name(String::from("globster-st-pf"))
            .spawn_scoped(scope, move || -> Result<()> {
                for (batch_idx, batch_regions) in batches_ref.iter().enumerate() {
                    let t_pf = Instant::now();
                    let (slots, ploidy_contexts, region_plans) = build_batch_slots_and_region_plans(
                        batch_regions,
                        emit_targets_ref,
                        all_sample_names_ref,
                        ploidy_ref,
                    );
                    if slots.is_empty() {
                        continue;
                    }
                    let batch_desc = describe_batch_regions(batch_regions);
                    let mut prefetched_regions = Vec::with_capacity(batch_regions.len());
                    let mut read_bytes = 0u64;
                    let mut read_calls = 0usize;
                    let mut pread_ns = 0u64;
                    let mut cur_slot_base = 0usize;
                    for region in batch_regions.iter() {
                        let slot_base = cur_slot_base;
                        let (sw, ew) = region.window_id_range();
                        let n_win = (ew - sw + 1) as usize;
                        cur_slot_base += n_win;
                        let plan = store_reader_ref.plan_region_tiles(
                            region,
                            window_size,
                            store_smap_ref,
                        );
                        let pf = store_reader_ref.read_planned_region_tiles(plan, store_io_pool_ref)?;
                        read_bytes = read_bytes.saturating_add(pf.read_bytes);
                        read_calls += pf.read_calls;
                        pread_ns = pread_ns.saturating_add(pf.pread_ns);
                        prefetched_regions.push((slot_base, n_win, pf));
                    }
                    let io_secs = t_pf.elapsed().as_secs_f64();
                    if tx_prefetch
                        .send(PrefetchedStoreBatch {
                            batch_idx,
                            batch_desc,
                            slots,
                            ploidy_contexts,
                            region_plans,
                            prefetched_regions,
                            read_bytes,
                            read_calls,
                            pread_ns,
                            io_secs,
                        })
                        .is_err()
                    {
                        break;
                    }
                }
                Ok(())
            })
            .context("failed spawning background store prefetcher thread")?;

        let ingest_handle = std::thread::Builder::new()
            .name(String::from("globster-store-ing"))
            .spawn_scoped(scope, move || -> Result<()> {
                let mut local_streams = new_streams;

                loop {
                    let t_io_wait = Instant::now();
                    let Ok(pf_batch) = rx_prefetch.recv() else {
                        break;
                    };
                    let io_wait_secs = t_io_wait.elapsed().as_secs_f64();
                    let t_ing = Instant::now();
                    let PrefetchedStoreBatch {
                        batch_idx,
                        batch_desc,
                        slots,
                        ploidy_contexts,
                        region_plans,
                        prefetched_regions,
                        read_bytes,
                        read_calls,
                        pread_ns,
                        io_secs,
                    } = pf_batch;
                    let batch_regions = &batches_ref[batch_idx];

                    let mut table: Vec<Vec<PackedWindowBuffer>> = (0..slots.len())
                        .map(|_| vec![PackedWindowBuffer::new(); total_samples])
                        .collect();

                    let run_decode_and_new = || -> Result<Vec<Vec<(usize, u32, Vec<(u32, PackedWindowBuffer)>)>>> {
                        let mut reg_slices: Vec<(PrefetchedRegionTiles, &mut [Vec<PackedWindowBuffer>])> =
                            Vec::with_capacity(prefetched_regions.len());
                        let mut rest = table.as_mut_slice();
                        for (slot_base, n_win, pf) in prefetched_regions {
                            debug_assert_eq!(
                                slots.len() - rest.len(),
                                slot_base,
                                "region_slot_base must match cumulative window counts"
                            );
                            let (head, tail) = rest.split_at_mut(n_win);
                            rest = tail;
                            reg_slices.push((pf, head));
                        }

                        let (decode_res, new_res) = rayon::join(
                            || -> Result<()> {
                                reg_slices
                                    .into_par_iter()
                                    .with_max_len(1)
                                    .try_for_each(|(pf, slice)| {
                                        store_reader_ref.decode_prefetched_into_table(
                                            pf,
                                            store_smap_ref,
                                            slice,
                                        )
                                    })
                            },
                            || -> Result<Vec<Vec<(usize, u32, Vec<(u32, PackedWindowBuffer)>)>>> {
                                if let Some(streams) = local_streams.as_mut() {
                                    if let Some(ring) = new_ring_ref {
                                        let all_new_idx: Vec<usize> = (0..num_new).collect();
                                        ring.mark_urgent(&all_new_idx);
                                    }
                                    streams
                                        .par_iter_mut()
                                        .enumerate()
                                        .map(|(m_idx, stream)| {
                                            let mut out_regions =
                                                Vec::with_capacity(region_plans.len());
                                            for rp in &region_plans {
                                                let (sparse, _) = stream
                                                    .read_region(
                                                        rp.contig_name,
                                                        rp.target_rank,
                                                        contig_ranks_ref,
                                                        rp.start,
                                                        rp.end,
                                                        rp.window_size,
                                                    )
                                                    .with_context(|| {
                                                        format!(
                                                            "in sample '{}' ({})",
                                                            new_samples_ref[m_idx].sample_name,
                                                            new_samples_ref[m_idx]
                                                                .vcf_path
                                                                .display()
                                                        )
                                                    })?;
                                                for (_, buf) in &sparse {
                                                    ploidy_ref.validate_sample_window(
                                                        rp.contig_name,
                                                        &new_samples_ref[m_idx].sample_name,
                                                        buf,
                                                    )?;
                                                }
                                                if !sparse.is_empty() {
                                                    out_regions.push((
                                                        rp.region_slot_base,
                                                        rp.region_start_win,
                                                        sparse,
                                                    ));
                                                }
                                            }
                                            Ok(out_regions)
                                        })
                                        .collect()
                                } else if !new_samples_ref.is_empty() {
                                    new_samples_ref
                                        .par_iter()
                                        .map(|sample| {
                                            let mut out_regions =
                                                Vec::with_capacity(batch_regions.len());
                                            let mut cur_slot_base = 0usize;
                                            for reg in batch_regions.iter() {
                                                let (sw, ew) = reg.window_id_range();
                                                let n_win = (ew - sw + 1) as usize;
                                                let (sparse, _) =
                                                    read_sample_sub_region_with_options(
                                                        sample,
                                                        &reg.contig_name,
                                                        reg.start,
                                                        reg.end,
                                                        reg.window_size,
                                                        reg.target_intervals.as_deref(),
                                                        new_buf_cap,
                                                    )?;
                                                for (_, buf) in &sparse {
                                                    ploidy_ref.validate_sample_window(
                                                        &reg.contig_name,
                                                        &sample.sample_name,
                                                        buf,
                                                    )?;
                                                }
                                                if !sparse.is_empty() {
                                                    out_regions.push((cur_slot_base, sw, sparse));
                                                }
                                                cur_slot_base += n_win;
                                            }
                                            Ok(out_regions)
                                        })
                                        .collect()
                                } else {
                                    Ok(Vec::new())
                                }
                            },
                        );
                        decode_res?;
                        new_res
                    };

                    let new_chunks = match ingest_pool_ref {
                        Some(pool) => pool.install(run_decode_and_new)?,
                        None => run_decode_and_new()?,
                    };

                    for (m_idx, reg_chunks) in new_chunks.into_iter().enumerate() {
                        let mut cov_bits = 0u8;
                        for (slot_base, start_win, sparse) in reg_chunks {
                            for (win_id, buf) in sparse {
                                if !buf.ref_blocks.is_empty() {
                                    cov_bits |= SAMPLE_SAW_REF_BLOCK;
                                }
                                if !buf.variants.is_empty() {
                                    cov_bits |= SAMPLE_SAW_VARIANT;
                                }
                                let slot_idx = slot_base + (win_id - start_win) as usize;
                                if slot_idx < table.len() {
                                    table[slot_idx][num_store + m_idx] = buf;
                                }
                            }
                        }
                        new_sample_coverage_ref.observe(m_idx, cov_bits);
                    }

                    let slot_has_variants: Vec<bool> = table
                        .iter()
                        .map(|row| row.iter().any(|b| !b.variants.is_empty()))
                        .collect();
                    let ingest_secs = t_ing.elapsed().as_secs_f64();
                    if tx_ingest
                        .send(StoreIngestedBatch {
                            batch_idx,
                            batch_desc,
                            slots,
                            ploidy_contexts,
                            slot_has_variants,
                            table,
                            read_bytes,
                            read_calls,
                            pread_ns,
                            io_secs,
                            io_wait_secs,
                            ingest_secs,
                        })
                        .is_err()
                    {
                        break;
                    }
                }
                Ok(())
            })
            .context("failed spawning background store ingest thread")?;

        let async_store_ref = async_store_writer.as_ref();
        let store_plan_ref = active_store_plan.as_ref();
        let fasta_ref = fasta.as_ref();
        let mut carry_slot: Option<HeldWindowSlot> = None;
        let mut last_emitted_on_contig: Option<(u16, u32)> = None;
        let mut mem_log = MemLogCache::new();
        let mut verbose_gate = VerboseLogGate::new();
        let mut loop_res: Result<()> = Ok(());
        let mut fasta_clamped_records = 0usize;
        let mut store_aborted = false;
        loop {
            let t_wait = Instant::now();
            let Ok(ingested) = rx_ingest.recv() else {
                break;
            };
            let ingest_wait_secs = t_wait.elapsed().as_secs_f64();
            let StoreIngestedBatch {
                batch_idx,
                batch_desc,
                mut slots,
                mut ploidy_contexts,
                mut slot_has_variants,
                mut table,
                read_bytes,
                read_calls,
                pread_ns,
                io_secs,
                io_wait_secs,
                ingest_secs,
            } = ingested;
            ingest_parse_secs += ingest_secs;
            total_store_read_bytes = total_store_read_bytes.saturating_add(read_bytes);
            total_store_read_calls += read_calls;
            total_store_pread_ns = total_store_pread_ns.saturating_add(pread_ns);

            let batch_res = (|| -> Result<bool> {
                let (store_log_info, per_slot_res, new_seq_id, geno_secs, unify_max_ms) =
                    if let Some(fa) = fasta_ref {
                        // Keep .glst pure: encode raw store tiles BEFORE in-memory normalization.
                        let store_log_info = if let Some((st, sample_start)) = async_store_ref {
                            let store_plan = store_plan_ref.expect(
                                "active_store_plan populated when async_store_writer is Some",
                            );
                            let (enc_res, store_enc_secs) = encode_store_window_tiles(
                                st,
                                store_plan,
                                &slots,
                                window_size,
                                &table,
                                *sample_start,
                            );
                            let (st_ok, st_wait_secs, st_q, st_timing) = st.send(enc_res?)?;
                            if !st_ok {
                                store_aborted = true;
                                return Ok(false);
                            }
                            Some((store_enc_secs, st_wait_secs, st_q, st_timing))
                        } else {
                            None
                        };

                        let mut first_is_cont = false;
                        let mut has_prepended_held = false;
                        let mut inbound_right = Vec::new();
                        if let Some(held) = carry_slot.take() {
                            let contiguous = slots.first().is_some_and(|first| {
                                first.overlaps_fetch
                                    && held.slot.contig_id == first.contig_id
                                    && u64::from(held.slot.win_end) + 1
                                        == u64::from(first.win_start)
                            });
                            if contiguous {
                                (first_is_cont, inbound_right) = prepend_held_window_slot(
                                    held,
                                    &mut slots,
                                    &mut ploidy_contexts,
                                    &mut slot_has_variants,
                                    &mut table,
                                );
                                has_prepended_held = true;
                            } else {
                                let flushed_contig_end = (held.slot.contig_id, held.slot.win_end);
                                if !flush_held_window_slot(
                                    held,
                                    &mut batch_writer,
                                    window_size,
                                    config.target_regions.as_ref(),
                                    &config.filter_config,
                                    &aggregator,
                                    output_format,
                                    config.io_config.compression_level,
                                    boundary_warnings_ref,
                                    &mut next_seq_id,
                                    &mut total_variant_sites,
                                    &mut completed_windows,
                                    &mut genotype_encode_secs,
                                )? {
                                    return Ok(false);
                                }
                                last_emitted_on_contig = Some(flushed_contig_end);
                            }
                        }

                        let (clamped, outbound_right) = normalize_batch_table(
                            &slots,
                            &ploidy_contexts,
                            &mut slot_has_variants,
                            &mut table,
                            fa,
                            first_is_cont,
                            has_prepended_held,
                            last_emitted_on_contig,
                            inbound_right,
                        )?;
                        fasta_clamped_records += clamped;
                        carry_slot = pop_held_window_slot(
                            &mut slots,
                            &ploidy_contexts,
                            &mut slot_has_variants,
                            &mut table,
                            first_is_cont,
                            outbound_right,
                        );
                        if slots.is_empty() {
                            return Ok(true);
                        }
                        update_last_emitted_fetched_contig(&mut last_emitted_on_contig, &slots);

                        let (per_slot_res, new_seq_id, geno_secs, unify_max_ms) =
                            genotype_and_encode_batch_slots(
                                &slots,
                                &ploidy_contexts,
                                &slot_has_variants,
                                &table,
                                window_size,
                                config.target_regions.as_ref(),
                                &config.filter_config,
                                &aggregator,
                                output_format,
                                config.io_config.compression_level,
                                next_seq_id,
                                boundary_warnings_ref,
                            );
                        (store_log_info, per_slot_res, new_seq_id, geno_secs, unify_max_ms)
                    } else {
                        let (store_out, (per_slot_res, new_seq_id, geno_secs, unify_max_ms)) =
                            rayon::join(
                                || {
                                    async_store_ref.map(|(st, sample_start)| {
                                        let store_plan = store_plan_ref.expect(
                                            "active_store_plan populated when async_store_writer is Some",
                                        );
                                        encode_store_window_tiles(
                                            st,
                                            store_plan,
                                            &slots,
                                            window_size,
                                            &table,
                                            *sample_start,
                                        )
                                    })
                                },
                                || {
                                    genotype_and_encode_batch_slots(
                                        &slots,
                                        &ploidy_contexts,
                                        &slot_has_variants,
                                        &table,
                                        window_size,
                                        config.target_regions.as_ref(),
                                        &config.filter_config,
                                        &aggregator,
                                        output_format,
                                        config.io_config.compression_level,
                                        next_seq_id,
                                        boundary_warnings_ref,
                                    )
                                },
                            );
                        let store_log_info = if let (Some((st, _)), Some((enc_res, store_enc_secs))) =
                            (async_store_ref, store_out)
                        {
                            let (st_ok, st_wait_secs, st_q, st_timing) = st.send(enc_res?)?;
                            if !st_ok {
                                store_aborted = true;
                                return Ok(false);
                            }
                            Some((store_enc_secs, st_wait_secs, st_q, st_timing))
                        } else {
                            None
                        };
                        (store_log_info, per_slot_res, new_seq_id, geno_secs, unify_max_ms)
                    };

                let emit_slots = slots.len();
                drop(table);
                next_seq_id = new_seq_id;
                genotype_encode_secs += geno_secs;
                let (per_slot, total_slices) = per_slot_res?;
                let (batch_sites, chunks) = flatten_encoded_slots(per_slot, total_slices);
                total_variant_sites += batch_sites;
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
                completed_windows += emit_slots;

                if config.verbose {
                    let pct_after = if total_planned_windows > 0 {
                        (completed_windows as f64) * 100.0 / (total_planned_windows as f64)
                    } else {
                        100.0
                    };
                    if verbose_gate.should_log(batch_idx, total_batches, pct_after) {
                        let store_note = format_store_log_note(store_log_info, store_writer_q_cap);
                        eprintln!(
                            "[globster] [batch {}/{} | {:.1}% | +{:.1}s] Completed {}: ingest={:.2}s (wait={:.2}s, glst_io={:.1} MiB ({} reads, io={:.2}s, wait={:.2}s)), geno={:.2}s (unify_max={:.0}ms, slices={}), write_wait={:.2}s (q={}/{}, prev_writer={:.1}ms (idx={:.1} write={:.1} reclaim={:.1})){} | +{} sites (total: {} sites){}",
                            batch_idx + 1,
                            total_batches,
                            pct_after,
                            pipeline_start.elapsed().as_secs_f64(),
                            batch_desc,
                            ingest_secs,
                            ingest_wait_secs,
                            read_bytes as f64 / (1024.0 * 1024.0),
                            read_calls,
                            io_secs,
                            io_wait_secs,
                            geno_secs,
                            unify_max_ms,
                            total_slices,
                            write_wait_secs,
                            writer_q,
                            ASYNC_WRITER_QUEUE_DEPTH,
                            last_writer_timing.total_us() as f64 / 1000.0,
                            last_writer_timing.idx_us as f64 / 1000.0,
                            last_writer_timing.write_us as f64 / 1000.0,
                            last_writer_timing.reclaim_us as f64 / 1000.0,
                            store_note,
                            batch_sites,
                            total_variant_sites,
                            mem_log.get(batch_idx + 1 == total_batches),
                        );
                    }
                }
                Ok(true)
            })();
            match batch_res {
                Ok(true) => {}
                Ok(false) => break,
                Err(e) => {
                    loop_res = Err(e);
                    break;
                }
            }
        }
        if loop_res.is_ok()
            && !store_aborted
            && let Some(held) = carry_slot.take()
            && let Err(e) = flush_held_window_slot(
                held,
                &mut batch_writer,
                window_size,
                config.target_regions.as_ref(),
                &config.filter_config,
                &aggregator,
                output_format,
                config.io_config.compression_level,
                boundary_warnings_ref,
                &mut next_seq_id,
                &mut total_variant_sites,
                &mut completed_windows,
                &mut genotype_encode_secs,
            )
        {
            loop_res = Err(e);
        }
        drop(rx_ingest);
        let writer_res = batch_writer.finish();
        let ingest_res = ingest_handle
            .join()
            .expect("background store ingest thread panicked");
        let prefetch_res = prefetch_handle
            .join()
            .expect("background store prefetcher thread panicked");
        let writer_secs = writer_res?;
        loop_res?;
        ingest_res?;
        prefetch_res?;
        Ok((writer_secs, store_aborted, fasta_clamped_records))
    })?;
    write_index_secs += loop_writer_secs;

    let (output_index_path, finalize_secs) = finalize_cohort_and_store(
        vcf_writer,
        async_store_writer.map(|(st, _)| st),
        store_aborted,
        config.verbose,
    )?;
    write_index_secs += finalize_secs;
    let boundary_warnings = boundary_warnings.into_summary();
    boundary_warnings.emit_stderr(
        config.target_regions.is_some() || config.verbose,
        config.filter_config.spanning_deletions,
    );
    let input_warnings = new_sample_coverage.into_summary(&new_sample_names);
    input_warnings.emit_stderr(config.allow_vcf);
    emit_fasta_seam_clamp_warning(fasta_clamped_records, config.window_size);

    Ok(MergeStats {
        num_samples: total_samples,
        num_contigs: contigs.len(),
        num_macro_regions: macro_regions.len(),
        total_variant_sites,
        output_index_path,
        metadata_load_secs,
        ingest_parse_secs,
        genotype_encode_secs,
        write_index_secs,
        total_pread_calls: total_store_read_calls as u64,
        total_pread_bytes: total_store_read_bytes,
        total_seeks: 0,
        total_pread_secs: total_store_pread_ns as f64 / 1e9,
        boundary_warnings,
        input_warnings,
    })
}

/// Executes an incremental `N+M` cohort merge against an existing indexed population VCF/BCF
/// (`pvcf_path`). Auto-detects Strategy 1 (sparse gVCF lookup on dirty intervals when existing
/// sample gVCFs are provided) vs. Strategy 3 (fast pVCF-only update when omitted).
fn run_pvcf_update_pipeline(
    config: &MergeConfig,
    pvcf_path: &std::path::Path,
) -> Result<MergeStats> {
    if config.fasta_path.is_some() {
        bail!(
            "--pvcf / --pVCF cannot be combined with --fasta: incremental pVCF updates cannot reliably left-align raw right-anchored indels across macro-region boundaries or arbitrary repeat tracts; use --store <FILE> --fasta <FILE> (with --write-store <FILE> to append new gVCFs) instead"
        );
    }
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
    if pvcf.has_fasta_norm_header {
        bail!(
            "--pvcf {} was created with --fasta normalization (##GLobster_fasta_norm=true) and cannot be updated via --pVCF without splitting left-aligned indel/tandem-repeat sites; re-merge from raw .glst tiles using --store <FILE> --fasta <FILE> (and --write-store <FILE> to append new gVCFs) instead",
            pvcf_path.display()
        );
    }
    let store_reader: Option<StoreReader> = match &config.input_store {
        Some(dir) => Some(StoreReader::open(dir)?),
        None => None,
    };
    let capture_raw_headers =
        config.write_store.is_some() && config.store_options.include_raw_headers;
    let (cohort_samples, cohort_contigs) = if config.input_gvcfs.is_empty() {
        if store_reader.is_none() {
            bail!("no input gVCFs or --store provided for --pvcf update");
        }
        (Vec::new(), Vec::new())
    } else {
        let c = load_cohort_metadata_full(&config.input_gvcfs, true, capture_raw_headers)?;
        (c.samples, c.contigs)
    };

    let existing_idx_by_name: HashMap<&str, usize> = pvcf
        .sample_names
        .iter()
        .enumerate()
        .map(|(idx, name)| (name.as_str(), idx))
        .collect();

    let num_existing = pvcf.sample_names.len();
    let mut existing_gvcfs: Vec<Option<SampleDataset>> = vec![None; num_existing];
    let mut new_samples: Vec<SampleDataset> = Vec::new();

    for mut sample in cohort_samples {
        sample.allow_vcf = config.allow_vcf;
        if let Some(&pvcf_idx) = existing_idx_by_name.get(sample.sample_name.as_str()) {
            sample.sample_id = pvcf_idx as u32;
            existing_gvcfs[pvcf_idx] = Some(sample);
        } else {
            sample.sample_id = (num_existing + new_samples.len()) as u32;
            new_samples.push(sample);
        }
    }

    let mut store_existing_map: Vec<(usize, usize)> = Vec::new();
    let existing_has_gvcf: Vec<bool> = existing_gvcfs.iter().map(|g| g.is_some()).collect();
    let mut existing_in_store: Vec<bool> = vec![false; num_existing];
    let mut store_prov_by_pvcf_idx: Vec<Option<&crate::index::SampleCallerProvenance>> =
        vec![None; num_existing];
    if let Some(ref sr) = store_reader {
        for (pvcf_idx, name) in pvcf.sample_names.iter().enumerate() {
            if !existing_has_gvcf[pvcf_idx]
                && let Some(store_idx) = sr.sample_index(name)
            {
                store_existing_map.push((store_idx, pvcf_idx));
                existing_in_store[pvcf_idx] = true;
                store_prov_by_pvcf_idx[pvcf_idx] = Some(&sr.sample_provenance()[store_idx]);
            }
        }
    }

    let mut contigs = unify_contigs_for_update(&pvcf.contigs, &cohort_contigs);
    if let Some(ref sr) = store_reader {
        contigs = unify_contigs_for_update(&contigs, sr.contigs());
    }
    let active_contigs: Vec<ContigInfo> = contigs
        .iter()
        .filter(|c| {
            pvcf.index.has_contig_data(&c.name)
                || store_reader
                    .as_ref()
                    .is_some_and(|sr| sr.has_contig_data(&c.name))
                || existing_gvcfs
                    .iter()
                    .flatten()
                    .any(|s| s.index.has_contig_data(&c.name))
                || new_samples.iter().any(|s| s.index.has_contig_data(&c.name))
        })
        .cloned()
        .collect();
    let raw_macro_regions = plan_macro_regions_with_targets(
        &active_contigs,
        config.macro_region_size,
        config.window_size,
        config.target_regions.as_ref(),
    );
    let num_threads = rayon::current_num_threads().max(1);
    let total_samples = num_existing + new_samples.len();
    let max_batch_windows = compute_pvcf_max_batch_windows(
        total_samples,
        config.window_size,
        config.macro_region_size,
        num_threads,
        config.memory_budget_bytes,
    );
    let macro_regions = split_regions_for_batch_budget(&raw_macro_regions, max_batch_windows);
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

    let supplied_existing: Vec<Option<&crate::index::SampleCallerProvenance>> = existing_gvcfs
        .iter()
        .enumerate()
        .map(|(i, g)| {
            g.as_ref()
                .map(|s| &s.provenance)
                .or(store_prov_by_pvcf_idx[i])
        })
        .collect();
    let new_provenance: Vec<&crate::index::SampleCallerProvenance> =
        new_samples.iter().map(|s| &s.provenance).collect();
    let provenance_inputs = reconcile_pvcf_provenance(
        &pvcf.sample_provenance,
        &supplied_existing,
        &new_provenance,
    );
    let extra_header_lines =
        crate::writer::build_cohort_provenance_lines(&provenance_inputs, &config.filter_config);
    let header_metadata = crate::writer::HeaderMetadata {
        extra_header_lines,
        extra_info: config.filter_config.extra_info,
        emit_rnc: config.filter_config.emit_rnc,
        local_alleles: config.filter_config.local_alleles,
    };
    // Validate store write/append contig compatibility before creating the output VCF/BCF.
    enum PvcfStoreWriteMode {
        InPlaceAppend(StoreContigPlan),
        CloneAppend(StoreContigPlan),
        AppendStandalone(StoreContigPlan),
        CreateNew(StoreContigPlan),
    }
    let pvcf_store_write_mode: Option<PvcfStoreWriteMode> =
        if let Some(ref write_path) = config.write_store {
            config.store_options.validate()?;
            let req_plan = plan_write_store_contigs(
                write_path,
                &contigs,
                config.target_regions.as_ref(),
            )?;
            if !new_samples.is_empty()
                && let Some(ref tr) = config.target_regions
            {
                tr.validate_whole_contigs(&cohort_contigs)
                    .with_context(|| {
                        format!(
                            "cannot append incoming gVCFs to --write-store ({}) with --regions/-r/-R",
                            write_path.display()
                        )
                    })?;
            }
            if let Some(ref store_path) = config.input_store
                && let Some(ref sr) = store_reader
            {
                if same_file_path(store_path, write_path) {
                    let append_plan = resolve_append_store_plan(
                        store_path,
                        sr.contigs(),
                        &contigs,
                        &req_plan,
                        config.target_regions.as_ref(),
                        &new_samples,
                    )?;
                    validate_append_target_preconditions(
                        sr,
                        &new_samples,
                        config.window_size,
                        config.store_options,
                    )?;
                    Some(PvcfStoreWriteMode::InPlaceAppend(append_plan))
                } else {
                    let contigs_match = if config.target_regions.is_some() {
                        store_contig_sets_match(sr.contigs(), &req_plan.contigs)
                    } else {
                        true
                    };
                    if contigs_match
                        && config.window_size == sr.tile_size()
                        && config.store_options.external_index == sr.external_index()
                    {
                        let append_plan = resolve_append_store_plan(
                            store_path,
                            sr.contigs(),
                            &contigs,
                            &req_plan,
                            config.target_regions.as_ref(),
                            &new_samples,
                        )?;
                        validate_append_target_preconditions(
                            sr,
                            &new_samples,
                            config.window_size,
                            config.store_options,
                        )?;
                        Some(PvcfStoreWriteMode::CloneAppend(append_plan))
                    } else {
                        bail!(
                            "cannot write a new combined .glst store in --pvcf mode when --regions, --window-size, or --store-external-index differs from {}; use --store without --pvcf to rebuild or match existing store settings",
                            store_path.display()
                        );
                    }
                }
            } else if write_path.is_file() {
                let existing = StoreReader::open(write_path)?;
                let append_plan = resolve_append_store_plan(
                    write_path,
                    existing.contigs(),
                    &contigs,
                    &req_plan,
                    config.target_regions.as_ref(),
                    &new_samples,
                )?;
                validate_append_target_preconditions(
                    &existing,
                    &new_samples,
                    config.window_size,
                    config.store_options,
                )?;
                Some(PvcfStoreWriteMode::AppendStandalone(append_plan))
            } else {
                Some(PvcfStoreWriteMode::CreateNew(req_plan))
            }
        } else {
            None
        };

    let mut vcf_writer = CohortVcfWriter::create_with_metadata(
        &config.output_vcf,
        &contigs,
        &all_sample_names,
        effective_index_format,
        config.io_config.compression_level,
        &header_metadata,
    )?;
    let output_format = vcf_writer.output_format();
    let aggregator = DefaultDeepVariantAggregator;

    let mut active_store_plan: Option<StoreContigPlan> = None;
    let store_writer: Option<StoreWriter> = if let (Some(write_path), Some(mode)) =
        (config.write_store.as_ref(), pvcf_store_write_mode)
    {
        let new_inputs = take_store_sample_inputs(&mut new_samples);
        match mode {
            PvcfStoreWriteMode::InPlaceAppend(plan)
            | PvcfStoreWriteMode::AppendStandalone(plan) => {
                if new_inputs.is_empty() {
                    None
                } else {
                    let sw = StoreWriter::open_for_append(
                        write_path,
                        &plan.contigs,
                        &new_inputs,
                        config.window_size,
                        config.store_options,
                    )?;
                    active_store_plan = Some(plan);
                    Some(sw)
                }
            }
            PvcfStoreWriteMode::CloneAppend(plan) => {
                let store_path = config
                    .input_store
                    .as_ref()
                    .expect("input_store populated for CloneAppend");
                if new_inputs.is_empty() {
                    StoreWriter::copy_store(store_path, write_path)?;
                    None
                } else {
                    let sw = StoreWriter::clone_and_open_for_append(
                        store_path,
                        write_path,
                        &plan.contigs,
                        &new_inputs,
                        config.window_size,
                        config.store_options,
                    )?;
                    active_store_plan = Some(plan);
                    Some(sw)
                }
            }
            PvcfStoreWriteMode::CreateNew(plan) => {
                if new_inputs.is_empty() {
                    None
                } else {
                    let sw = StoreWriter::create(
                        write_path,
                        &plan.contigs,
                        &new_inputs,
                        config.window_size,
                        config.store_options,
                    )?;
                    active_store_plan = Some(plan);
                    Some(sw)
                }
            }
        }
    } else {
        None
    };
    let store_writer_q_cap = recommended_store_writer_queue_depth(config.memory_budget_bytes);
    let async_store_writer: Option<AsyncStoreWriter> = store_writer
        .map(|sw| AsyncStoreWriter::spawn(sw, store_writer_q_cap))
        .transpose()?;

    let wants_new_stream = if !new_samples.is_empty()
        && config.io_config.mode != IoMode::Indexed
        && config.io_config.read_ahead_blocks != Some(0)
    {
        if samples_are_monotonically_ordered(&new_samples, &contigs, config.target_regions.as_ref())
        {
            true
        } else {
            warn_non_monotonic_gvcfs(config.target_regions.is_some());
            false
        }
    } else {
        false
    };
    let new_has_cached_fds = new_samples.iter().any(|s| s.file.is_some());
    let new_io_params = auto_stream_io_params_with_budget(
        new_samples.len().max(1),
        wants_new_stream,
        new_has_cached_fds,
        config.memory_budget_bytes,
        config.io_config.read_buffer_kb,
        config.io_config.read_ahead_blocks,
    );
    let new_ring = if wants_new_stream && new_io_params.read_ahead_blocks > 0 {
        let readers = num_threads.min(new_samples.len()).max(1);
        Some(spawn_sample_ring(
            &mut new_samples,
            &macro_regions,
            config.target_regions.is_some(),
            new_io_params.buf_cap,
            new_io_params.read_ahead_blocks,
            readers,
            readers,
            false,
        )?)
    } else {
        None
    };
    let mut new_streams: Option<Vec<SampleStreamState<'_>>> = new_ring.as_ref().map(|ring| {
        (0..new_samples.len())
            .map(|i| SampleStreamState::new(i, ring).with_allow_vcf(config.allow_vcf))
            .collect()
    });
    let new_sample_coverage = SampleCoverageTracker::new(new_samples.len());
    let new_contig_ranks = build_stream_contig_ranks(&contigs, config.target_regions.as_ref());
    let new_all_indices: Vec<usize> = (0..new_samples.len()).collect();

    let mut total_variant_sites = 0usize;
    let mut next_seq_id = 1u64;
    let mut ingest_parse_secs = 0.0f64;
    let mut genotype_encode_secs = 0.0f64;
    let mut write_index_secs = 0.0f64;
    let has_any_existing_gvcf = existing_gvcfs.iter().any(|g| g.is_some());
    let has_any_existing_source = has_any_existing_gvcf || !store_existing_map.is_empty();
    let mut cached_contig_ploidy: Option<(u16, ContigPloidyContext, ContigPloidyContext)> = None;
    let total_regions = macro_regions.len();
    let total_bp: u64 = macro_regions
        .iter()
        .map(|r| u64::from(r.end.saturating_sub(r.start) + 1))
        .sum();
    let mut done_bp = 0u64;
    let mut verbose_gate = VerboseLogGate::new();

    if config.verbose {
        let store_note = if !store_existing_map.is_empty() {
            format!(", {} via .glst store", store_existing_map.len())
        } else {
            String::new()
        };
        let stream_note = if new_streams.is_some() {
            "stream"
        } else {
            "indexed"
        };
        eprintln!(
            "[globster] Loaded {} existing{} + {} new ({}) samples and {} active contigs across {} macro-region(s) in {:.2}s",
            num_existing,
            store_note,
            new_samples.len(),
            stream_note,
            active_contigs.len(),
            total_regions,
            metadata_load_secs
        );
    }

    let mut store_aborted = false;
    let boundary_warnings = BoundaryWarningTracker::default();
    for (reg_idx, region) in macro_regions.iter().enumerate() {
        let pct_before = if total_bp > 0 {
            (done_bp as f64) * 100.0 / (total_bp as f64)
        } else {
            0.0
        };
        if config.verbose && (reg_idx == 0 || total_regions <= 20) {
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
            || -> Result<Vec<Vec<(u32, PackedWindowBuffer)>>> {
                if let (Some(ring), Some(streams)) = (new_ring.as_ref(), new_streams.as_mut()) {
                    let sub_ranges = region.active_window_sub_ranges();
                    if sub_ranges.is_empty() {
                        return Ok(vec![Vec::new(); new_samples.len()]);
                    }
                    let target_rank = *new_contig_ranks
                        .get(region.contig_name.as_bytes())
                        .ok_or_else(|| {
                            anyhow::anyhow!("missing contig rank for {}", region.contig_name)
                        })?;
                    ring.mark_urgent(&new_all_indices);
                    streams
                        .par_iter_mut()
                        .enumerate()
                        .map(|(m_idx, stream)| -> Result<Vec<(u32, PackedWindowBuffer)>> {
                            let mut sparse_wins = Vec::new();
                            for &(_, sub_start, sub_end) in &sub_ranges {
                                let (sub_sparse, _) = stream
                                    .read_region(
                                        &region.contig_name,
                                        target_rank,
                                        &new_contig_ranks,
                                        sub_start,
                                        sub_end,
                                        region.window_size,
                                    )
                                    .with_context(|| {
                                        format!(
                                            "in sample '{}' ({})",
                                            new_samples[m_idx].sample_name,
                                            new_samples[m_idx].vcf_path.display()
                                        )
                                    })?;
                                sparse_wins.extend(sub_sparse);
                            }
                            for (_, buf) in &sparse_wins {
                                config.ploidy_config.validate_sample_window(
                                    &region.contig_name,
                                    &new_samples[m_idx].sample_name,
                                    buf,
                                )?;
                            }
                            Ok(sparse_wins)
                        })
                        .collect()
                } else {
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
                        .collect()
                }
            },
        );
        let pvcf_data = pvcf_res?;
        let new_samples_sparse = new_samples_res?;

        let num_new = new_samples.len();
        let mut new_window_buffers: Vec<Vec<PackedWindowBuffer>> = (0..num_windows)
            .map(|_| vec![PackedWindowBuffer::new(); num_new])
            .collect();
        for (m_idx, sparse_wins) in new_samples_sparse.into_iter().enumerate() {
            let mut cov_bits = 0u8;
            for (win_id, buf) in sparse_wins {
                if !buf.ref_blocks.is_empty() {
                    cov_bits |= SAMPLE_SAW_REF_BLOCK;
                }
                if !buf.variants.is_empty() {
                    cov_bits |= SAMPLE_SAW_VARIANT;
                }
                if win_id >= start_win && win_id <= end_win {
                    new_window_buffers[(win_id - start_win) as usize][m_idx] = buf;
                }
            }
            new_sample_coverage.observe(m_idx, cov_bits);
        }
        if let Some(ref st) = async_store_writer {
            let store_plan = active_store_plan
                .as_ref()
                .expect("active_store_plan populated when async_store_writer is Some");
            if let Some(store_cid) = store_plan.lookup_contig_id(region.contig_id) {
                let slot_meta: Vec<(u16, u32, u32)> = (0..num_windows)
                    .map(|w_idx| {
                        let win_id = start_win + (w_idx as u32);
                        let (ws, _) = region.window_bounds(win_id);
                        (store_cid, win_id, ws)
                    })
                    .collect();
                let batch_blob = st
                    .encoder()
                    .encode_window_tiles(&slot_meta, &new_window_buffers)?;
                let (ok, _, _, _) = st.send(batch_blob)?;
                if !ok {
                    store_aborted = true;
                    break;
                }
            } else if new_window_buffers
                .iter()
                .any(|row| row.iter().any(|buf| !buf.is_empty()))
            {
                bail!(
                    "internal error: new samples produced non-empty buffers on contig '{}' absent from .glst store contig plan",
                    region.contig_name
                );
            }
        }
        ingest_parse_secs += t_ingest.elapsed().as_secs_f64();

        // Phase 2: Classify Clean vs. Dirty intervals per Micro-Window in parallel
        let t_classify = Instant::now();
        let dirty_by_window: Vec<(Vec<TargetInterval>, Vec<TargetInterval>)> = (0..num_windows)
            .into_par_iter()
            .map(|w_idx| {
                let win_id = start_win + (w_idx as u32);
                let (win_start, win_end) = region.window_bounds(win_id);
                let (overlaps_targets, win_targets) = resolve_window_emit_targets(
                    config.target_regions.as_ref(),
                    &region.contig_name,
                    win_start,
                    win_end,
                );
                if !overlaps_targets {
                    return (Vec::new(), Vec::new());
                }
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

        // Phase 3: Sparse on-demand lookup on existing store / gVCFs (only if dirty intervals exist).
        // Only treat the store as backing `region.contig_name` when it actually has data on that
        // contig; otherwise fall back to pVCF-synthesized buffers so per-chromosome stores do not
        // overwrite existing genotypes on other chromosomes with `./.`.
        let store_backs_contig = store_reader
            .as_ref()
            .is_some_and(|sr| sr.has_contig_data(&region.contig_name));
        let t_sparse = Instant::now();
        let mut dirty_existing: Vec<Vec<PackedWindowBuffer>> = if !macro_dirty_intervals.is_empty()
            && has_any_existing_source
            && store_backs_contig
            && let Some(ref sr) = store_reader
            && !store_existing_map.is_empty()
        {
            sr.read_dirty_intervals(
                region,
                config.window_size,
                &per_window_dirty,
                &store_existing_map,
                num_existing,
            )?
        } else {
            (0..num_windows)
                .map(|w_idx| {
                    if per_window_dirty[w_idx].is_empty() {
                        Vec::new()
                    } else {
                        vec![PackedWindowBuffer::new(); num_existing]
                    }
                })
                .collect()
        };
        if !macro_dirty_intervals.is_empty() && has_any_existing_gvcf {
            let loaded: Vec<(usize, Vec<(u32, PackedWindowBuffer)>)> = existing_gvcfs
                .par_iter()
                .enumerate()
                .filter_map(|(s_idx, gvcf_opt)| gvcf_opt.as_ref().map(|sample| (s_idx, sample)))
                .map(|(s_idx, sample)| -> Result<(usize, Vec<(u32, PackedWindowBuffer)>)> {
                    let sparse_wins =
                        read_sample_intervals(sample, region, &macro_dirty_intervals)?;
                    for (_, buf) in &sparse_wins {
                        config.ploidy_config.validate_sample_window(
                            &region.contig_name,
                            &sample.sample_name,
                            buf,
                        )?;
                    }
                    Ok((s_idx, sparse_wins))
                })
                .collect::<Result<Vec<_>>>()?;
            for (s_idx, sparse_wins) in loaded {
                for (win_id, buf) in sparse_wins {
                    if win_id >= start_win && win_id <= end_win {
                        let w_idx = (win_id - start_win) as usize;
                        if !dirty_existing[w_idx].is_empty() {
                            dirty_existing[w_idx][s_idx] = buf;
                        }
                    }
                }
            }
        }
        ingest_parse_secs += t_sparse.elapsed().as_secs_f64();

        if config.verbose && (reg_idx == 0 || total_regions <= 20) {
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
        let dict = crate::writer::BcfStringMap::new_with_local_alleles(
            config.filter_config.extra_info,
            config.filter_config.emit_rnc,
            config.filter_config.local_alleles,
        );
        let contig_targets = config
            .target_regions
            .as_ref()
            .and_then(|tr| tr.contig_intervals(&region.contig_name));
        let build_window_records =
            |w_idx: usize, mut sample_buffers: Vec<PackedWindowBuffer>| -> Result<Vec<MergedSiteRecord>> {
                let win_id = start_win + (w_idx as u32);
                let (win_start, win_end) = region.window_bounds(win_id);
                let (overlaps_targets, win_targets) = resolve_window_emit_targets(
                    config.target_regions.as_ref(),
                    &region.contig_name,
                    win_start,
                    win_end,
                );
                if !overlaps_targets {
                    return Ok(Vec::new());
                }
            if let (Some(targets), Some(contig_targets)) =
                (win_targets.as_deref(), contig_targets)
            {
                boundary_warnings.observe_left_omitted_pvcf_spanning(
                    region.contig_id,
                    &region.contig_name,
                    win_start,
                    region.window_size,
                    &pvcf_data.spanning_records[w_idx],
                    targets,
                    contig_targets,
                );
                boundary_warnings.observe_left_omitted_buffers(
                    region.contig_id,
                    &region.contig_name,
                    win_start,
                    region.window_size,
                    &new_window_buffers[w_idx],
                    targets,
                    contig_targets,
                    Some(new_contig_ploidy),
                );
            }
            let win_dirty = &per_window_dirty[w_idx];
            if pvcf_data.window_records[w_idx].is_empty() && win_dirty.is_empty() {
                return Ok(Vec::new());
            }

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
                let mut any_synthesized_existing = false;
                for s_idx in 0..num_existing {
                    let has_backing = existing_has_gvcf[s_idx]
                        || (store_backs_contig && existing_in_store[s_idx]);
                    if !has_backing {
                        any_synthesized_existing = true;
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
                if any_synthesized_existing {
                    preserve_base_pvcf_uncalled_alts(&mut recs, &pvcf_data.window_records[w_idx]);
                }
                if let Some(targets) = win_targets.as_deref() {
                    recs.retain(|r| {
                        overlaps_sorted_intervals(targets, r.site.pos, r.site.end_pos())
                    });
                }
                recs
            };

            let merged = merge_sorted_site_records(clean_records, dirty_records);
            boundary_warnings.observe_right_clamped_records(
                region.contig_id,
                &region.contig_name,
                win_end,
                &merged,
            );
            Ok(merged)
        };

        let encoded_windows: Vec<(usize, EncodedWindowChunk)> =
            if config.filter_config.id_mode == VariantIdMode::Sequential {
                let window_records = dirty_existing
                    .into_par_iter()
                    .enumerate()
                    .map(|(w_idx, existing_win)| build_window_records(w_idx, existing_win))
                    .collect::<Result<Vec<_>>>()?;
                let mut win_base_ids = Vec::with_capacity(num_windows);
                for recs in &window_records {
                    win_base_ids.push(next_seq_id);
                    next_seq_id = next_seq_id.saturating_add(recs.len() as u64);
                }
                window_records
                    .into_par_iter()
                    .enumerate()
                    .map(|(w_idx, merged_records)| -> Result<(usize, EncodedWindowChunk)> {
                        if merged_records.is_empty() {
                            return Ok((0, EncodedWindowChunk::default()));
                        }
                        let site_count = merged_records.len();
                        let encoded = encode_indexed_window_records_for_format_with_options(
                            region.contig_id,
                            &region.contig_name,
                            &merged_records,
                            output_format,
                            config.io_config.compression_level,
                            dict,
                            VariantIdMode::Sequential,
                            win_base_ids[w_idx],
                        )?;
                        Ok((site_count, encoded))
                    })
                    .collect::<Result<Vec<_>>>()?
            } else {
                dirty_existing
                    .into_par_iter()
                    .enumerate()
                    .map(|(w_idx, existing_win)| -> Result<(usize, EncodedWindowChunk)> {
                        let merged_records = build_window_records(w_idx, existing_win)?;
                        if merged_records.is_empty() {
                            return Ok((0, EncodedWindowChunk::default()));
                        }
                        let site_count = merged_records.len();
                        let encoded = encode_indexed_window_records_for_format_with_options(
                            region.contig_id,
                            &region.contig_name,
                            &merged_records,
                            output_format,
                            config.io_config.compression_level,
                            dict,
                            config.filter_config.id_mode,
                            0,
                        )?;
                        Ok((site_count, encoded))
                    })
                    .collect::<Result<Vec<_>>>()?
            };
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
        done_bp = done_bp.saturating_add(u64::from(region.end.saturating_sub(region.start) + 1));
        if config.verbose {
            let pct_after = if total_bp > 0 {
                (done_bp as f64) * 100.0 / (total_bp as f64)
            } else {
                100.0
            };
            if verbose_gate.should_log(reg_idx, total_regions, pct_after) {
                eprintln!(
                    "[globster] [region {}/{} | {:.1}% | +{:.1}s] Completed {}:{}..{} (dirty={}) | +{} sites (total: {} sites)",
                    reg_idx + 1,
                    total_regions,
                    pct_after,
                    pvcf_start.elapsed().as_secs_f64(),
                    region.contig_name,
                    region.start,
                    region.end,
                    macro_dirty_intervals.len(),
                    region_sites,
                    total_variant_sites
                );
            }
        }
    }

    let (output_index_path, finalize_secs) = finalize_cohort_and_store(
        vcf_writer,
        async_store_writer,
        store_aborted,
        config.verbose,
    )?;
    write_index_secs += finalize_secs;
    let boundary_warnings = boundary_warnings.into_summary();
    boundary_warnings.emit_stderr(
        config.target_regions.is_some() || config.verbose,
        config.filter_config.spanning_deletions,
    );
    let input_warnings = new_sample_coverage.into_summary(&new_sample_names);
    input_warnings.emit_stderr(config.allow_vcf);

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
        boundary_warnings,
        input_warnings,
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
                "chr1\t1000\tchr1_1000_A_G;chr1_1000_AC_A\tAC\tGC,A\t72.0\tPASS\tDP=96;NS=3;AN=6;AC=1,1;AF=0.1667,0.1667;AQ=550,720\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t"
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
            "chr1\t120000\tchr1_120000_G_T\tG\tT\t90.0\tPASS\tDP=102;NS=3;AN=6;AC=2;AF=0.3333;AQ=900\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/0:45:28:24:.:.:0,45,450:PASS\t1/1:60:40:.:0,40:1:900,120,0:PASS\t0/0:50:34:30:.:.:0,65,650:PASS"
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
            bcf_as_vcf_lines[0].starts_with("chr1\t1000\tchr1_1000_A_G;chr1_1000_AC_A\tAC\tGC,A\t72\tPASS\tDP=96;NS=3;AN=6;AC=1,1;AF=0.1667,0.1667;AQ=550,720\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t")
        );
        assert!(
            bcf_as_vcf_lines[1].starts_with("chr1\t120000\tchr1_120000_G_T\tG\tT\t90\tPASS\tDP=102;NS=3;AN=6;AC=2;AF=0.3333;AQ=900\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t")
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
            "chrX\t500000\tchrX_500000_A_G\tA\tG\t50.0\tPASS\tDP=58;NS=2;AN=4;AC=1;AF=0.25;AQ=500\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:45:28:.:14,14:0.5:500,0,480:PASS\t0/0:50:30:30:.:.:0,60,600:PASS"
        );
        // 2. chrX:5000000 (non-PAR -> Male coerced to haploid `1`, Female diploid `0/1`, NS=2, AN=3, AC=2, AF=0.6667)
        assert_eq!(
            lines[1],
            "chrX\t5000000\tchrX_5000000_G_A\tG\tA\t80.0\tPASS\tDP=55;NS=2;AN=3;AC=2;AF=0.6667;AQ=800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1:60:25:.:0,25:1:800,0:PASS\t0/1:42:30:.:15,15:0.5:450,0,420:PASS"
        );
        // 3. chrX:6000000 (non-PAR -> Male native haploid RefBlock `0`, Female diploid `1/1`, NS=2, AN=3, AC=2, AF=0.6667)
        assert_eq!(
            lines[2],
            "chrX\t6000000\tchrX_6000000_C_T\tC\tT\t70.0\tPASS\tDP=52;NS=2;AN=3;AC=2;AF=0.6667;AQ=700\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0:55:22:22:.:.:0,55:PASS\t1/1:60:30:.:0,30:1:700,90,0:PASS"
        );
        // 4. chrY:5000000 (non-PAR -> Male haploid `1`, Female ploidy=0 missing `.`, NS=1, AN=1, AC=1, AF=1, DP=20)
        assert_eq!(
            lines[3],
            "chrY\t5000000\tchrY_5000000_A_G\tA\tG\t60.0\tPASS\tDP=20;NS=1;AN=1;AC=1;AF=1;AQ=600\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1:50:20:.:0,20:1:600,0:PASS\t.:.:.:.:.:.:.:."
        );
        // 5. chrM:1000 (mitochondrial -> both haploid, NS=2, AN=2, AC=1, AF=0.5)
        assert_eq!(
            lines[4],
            "chrM\t1000\tchrM_1000_T_C\tT\tC\t50.0\tPASS\tDP=140;NS=2;AN=2;AC=1;AF=0.5;AQ=500\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1:45:80:.:0,80:1:500,0:PASS\t0:40:60:60:.:.:0,400:PASS"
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
                "chrY\t5000000\tchrY_5000000_A_G\tA\tG\t60\tPASS\tDP=20;NS=1;AN=1;AC=1;AF=1;AQ=600\t"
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
        // - pos=3400: PacBio homopolymer stutter indel (REF=C, ALT=CA,CAA,<*> with GT=1/2 in S1) -> FILTER=Homopolymer, ALT=CA,CAA
        // - pos=4000: PASS variant in S1 (QUAL=50, DP=30), S2 missing (NS=1/2 = 0.5 < 0.8) -> FILTER=LowCallRate
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1000\t.\tA\tG,T,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t0|1:50:30:15,15,0,0:0.5,0,0:600,0,580,610,605,900,650,620,910,990:950
chr1\t2000\t.\tC\tT,<*>\t12.0\tLowQual\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:12:5:3,2,0:0.4,0:120,0,100,140,130,300
chr1\t3000\t.\tG\tA,<*>\t25.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/0:25:20:20,0,0:0,0:0,25,250,30,260,300
chr1\t3400\t.\tC\tCA,CAA,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/2:40:24:4,10,10,0:0.4167,0.4167,0:380,350,360,370,0,340,420,400,410,990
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
            ..FilterConfig::default()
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
                    memory_budget_bytes: None,
                verbose: false,
                io_config: IoConfig::default(),
                ..MergeConfig::default()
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
            "chr1\t1000\tchr1_1000_A_G\tA\tG\t60.0\tPASS\tDP=59;NS=2;AN=4;AC=1;AF=0.25;AQ=600;UNCALLED=T\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|1:50:30:.:15,15:0.5:600,0,580:PASS:950\t0/0:45:29:25:.:.:0,45,450:PASS:."
        );
        assert_eq!(
            lines[1],
            "chr1\t2000\tchr1_2000_C_T\tC\tT\t12.0\tLowQual;LowDP\tDP=10;NS=2;AN=4;AC=1;AF=0.25;AQ=120\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:12:5:.:3,2:0.4:120,0,100:LowQual\t0/0:15:5:5:.:.:0,15,150:PASS"
        );
        assert_eq!(
            lines[2],
            "chr1\t3000\tchr1_3000_G_A\tG\tA\t25.0\tRefCall\tDP=42;NS=2;AN=4;AC=0;AF=0;AQ=0\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/0:25:20:.:20,0:0:0,25,250:PASS\t0/0:40:22:22:.:.:0,40,400:PASS"
        );
        assert_eq!(
            lines[3],
            "chr1\t3400\tchr1_3400_C_CA;chr1_3400_C_CAA\tC\tCA,CAA\t45.0\tHomopolymer\tDP=46;NS=2;AN=4;AC=1,1;AF=0.25,0.25;AQ=340,350\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1/2:40:24:.:4,10,10:0.4167,0.4167:380,350,360,370,0,340:PASS\t0/0:40:22:22:.:.:0,40,400,40,400,400:PASS"
        );
        assert_eq!(
            lines[4],
            "chr1\t4000\tchr1_4000_T_C\tT\tC\t50.0\tLowCallRate\tDP=30;NS=1;AN=2;AC=1;AF=0.5;AQ=500\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:45:30:.:15,15:0.5:500,0,480:PASS\t./.:.:.:.:.:.:0,0,0:."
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
                "chr1\t3400\tchr1_3400_C_CA;chr1_3400_C_CAA\tC\tCA,CAA\t45\tHomopolymer\tDP=46;NS=2;AN=4;AC=1,1;AF=0.25,0.25;AQ=340,350\t"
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
                    memory_budget_bytes: None,
                verbose: false,
                io_config: IoConfig::default(),
                ..MergeConfig::default()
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
            "chr1\t500\tchr1_500_ACGT_A\tACGT\tA\t60.0\tPASS\tDP=56;NS=2;AN=4;AC=1;AF=0.25;AQ=400\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|1:48:30:.:15,15:0.5:400,0,380:PASS:500\t0/0:45:26:26:.:.:0,48,480:PASS:."
        );
        // 2. chr1:502 (ALT=T,*, S1=0|2 spanning deletion with PS=500, S2=0/1 T)
        assert_eq!(
            lines[1],
            "chr1\t502\tchr1_502_G_T;chr1_502_G_*\tG\tT,*\t50.0\tPASS\tDP=56;NS=2;AN=4;AC=1,1;AF=0.25,0.25;AQ=350,400\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t0|2:48:30:.:15,0,15:0,0.5:400,420,900,0,430,380:PASS:500\t0/1:45:26:.:13,13,0:0.5,0:350,0,320,400,380,900:PASS:."
        );
        // 3. chr1:999 (crosses boundary 1000->1001: S1=1/1 deletion ACGTA->A, S2=0/0)
        assert_eq!(
            lines[2],
            "chr1\t999\tchr1_999_ACGTA_A\tACGTA\tA\t80.0\tPASS\tDP=60;NS=2;AN=4;AC=2;AF=0.5;AQ=800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t1/1:60:28:.:0,28:1:800,80,0:PASS\t0/0:48:32:29:.:.:0,48,480:PASS"
        );
        // 4. chr1:1002 in Window 1 (ALT=C,*, S1=2/2 spanning deletion from Window 0, S2=0/1 C)
        assert_eq!(
            lines[3],
            "chr1\t1002\tchr1_1002_T_C;chr1_1002_T_*\tT\tC,*\t55.0\tPASS\tDP=52;NS=2;AN=4;AC=1,2;AF=0.25,0.5;AQ=360,800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t2/2:60:28:.:0,0,28:0,1:800,820,990,80,90,0:PASS\t0/1:46:24:.:12,12,0:0.5,0:360,0,340,410,390,900:PASS"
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
            "chr1\t502\tchr1_502_G_T;chr1_502_G_*\tG\tT,*\t50\tPASS\tDP=56;NS=2;AN=4;AC=1,1;AF=0.25,0.25;AQ=350,400\t"
        ));
        assert!(bcf_lines[3].starts_with(
            "chr1\t1002\tchr1_1002_T_C;chr1_1002_T_*\tT\tC,*\t55\tPASS\tDP=52;NS=2;AN=4;AC=1,2;AF=0.25,0.5;AQ=360,800\t"
        ));

        // Now verify `spanning_deletions: false` (`--no-spanning-deletions`) omits `*`
        let no_span_vcf = dir.path().join("no_spanning_cohort.vcf.gz");
        let no_span_cfg = MergeConfig {
            input_gvcfs: vec![s1_path.clone(), s2_path.clone()],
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
        };
        let no_span_stats = run_merge_pipeline(&no_span_cfg)?;
        assert_eq!(no_span_stats.total_variant_sites, 4);

        let mut ns_reader = bgzf::io::Reader::new(File::open(&no_span_vcf)?);
        let mut ns_text = String::new();
        ns_reader.read_to_string(&mut ns_text)?;
        let ns_lines: Vec<&str> = ns_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(ns_lines.len(), 4);
        // With `--no-spanning-deletions`, deletion-overlapped S1 is masked to `./.` instead of
        // emitting `*` or a false `0/0`, leaving only S2 called (`NS=1;AN=2;AC=1;AF=0.5`).
        assert!(ns_lines[1].starts_with("chr1\t502\tchr1_502_G_T\tG\tT\t50.0\tPASS\tDP=56;NS=1;AN=2;AC=1;AF=0.5;AQ=350\t"));
        assert!(ns_lines[3].starts_with("chr1\t1002\tchr1_1002_T_C\tT\tC\t55.0\tPASS\tDP=52;NS=1;AN=2;AC=1;AF=0.5;AQ=360\t"));
        assert_eq!(ns_lines[1].split('\t').nth(9).unwrap().split(':').next().unwrap(), "./.");
        assert_eq!(ns_lines[3].split('\t').nth(9).unwrap().split(':').next().unwrap(), "./.");
        assert!(!ns_lines[1].contains('*'));
        assert!(!ns_lines[3].contains('*'));

        // Also verify `--pvcf` Strategy 3 incremental update with `--no-spanning-deletions`:
        // base pVCF has S2 SNPs (502, 1002); adding S1 (with in-window 500..=503 and cross-window
        // 999..=1003 deletions) must mask S1 to `./.` with `RNC=--` at both sites.
        let base_s2_vcf = dir.path().join("base_s2_nospan.vcf.gz");
        let pvcf_nospan_vcf = dir.path().join("pvcf_s2_plus_s1_nospan.vcf.gz");
        let base_s2_cfg = MergeConfig {
            input_gvcfs: vec![s2_path.clone()],
            output_vcf: base_s2_vcf.clone(),
            index_format: OutputIndexFormat::Tbi,
            filter_config: FilterConfig {
                spanning_deletions: false,
                emit_rnc: true,
                ..FilterConfig::default()
            },
            ..no_span_cfg.clone()
        };
        run_merge_pipeline(&base_s2_cfg)?;
        let pvcf_nospan_cfg = MergeConfig {
            input_gvcfs: vec![s1_path.clone()],
            base_pvcf: Some(base_s2_vcf),
            output_vcf: pvcf_nospan_vcf.clone(),
            filter_config: FilterConfig {
                spanning_deletions: false,
                emit_rnc: true,
                ..FilterConfig::default()
            },
            ..no_span_cfg
        };
        run_merge_pipeline(&pvcf_nospan_cfg)?;
        let mut pv_text = String::new();
        bgzf::io::Reader::new(File::open(&pvcf_nospan_vcf)?).read_to_string(&mut pv_text)?;
        let pv_lines: Vec<&str> = pv_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(pv_lines.len(), 4);
        for &idx in &[1usize, 3usize] {
            let cols: Vec<&str> = pv_lines[idx].split('\t').collect();
            assert!(cols[7].contains("NS=1;AN=2;AC=1;AF=0.5"), "{}", pv_lines[idx]);
            assert!(cols[10].starts_with("./.:") && cols[10].ends_with(":--"), "{}", pv_lines[idx]);
        }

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
                    memory_budget_bytes: None,
                verbose: false,
                io_config: IoConfig::default(),
                ..MergeConfig::default()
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
                    memory_budget_bytes: None,
                verbose: false,
                io_config: IoConfig::default(),
                ..MergeConfig::default()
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
                    memory_budget_bytes: None,
                verbose: false,
                io_config: IoConfig::default(),
                ..MergeConfig::default()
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
            memory_budget_bytes: None,
            verbose: false,
            io_config: IoConfig::default(),
            ..MergeConfig::default()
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
        assert!(fast_lines[3].starts_with("chr1\t1500\tchr1_1500_G_A;chr1_1500_G_C\tG\tA,C\t72.0\tPASS\tDP=92;NS=3;AN=6;AC=1,1;AF=0.1667,0.1667;AQ=550,720\t"));
        assert!(fast_lines[3].contains("\t0/0:46:28:24:.:.:0,46,460,46,460,460:PASS\t"));
        assert!(fast_lines[3].ends_with("\t0/2:54:36:.:18,0,18:0,0.5:720,760,990,0,740,690:PASS"));
        // Brand-new site (pos 2500): S1 and S2 are missing (./.), S3 is 1/1 -> NS=1, AN=2, AC=2
        assert_eq!(
            fast_lines[4],
            "chr1\t2500\tchr1_2500_T_G\tT\tG\t80.0\tPASS\tDP=40;NS=1;AN=2;AC=2;AF=1;AQ=800\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t./.:.:.:.:.:.:0,0,0:.\t./.:.:.:.:.:.:0,0,0:.\t1/1:60:40:.:0,40:1:800,120,0:PASS"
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
            adaptive_io: false,
            read_ahead_blocks: Some(0),
            compression_level: DEFAULT_BGZF_COMPRESSION_LEVEL,
        };
        let stream_ring_cfg = IoConfig {
            mode: IoMode::Stream,
            read_buffer_kb: Some(4),
            adaptive_io: false,
            read_ahead_blocks: Some(3),
            compression_level: DEFAULT_BGZF_COMPRESSION_LEVEL,
        };
        let stream_sync_cfg = IoConfig {
            mode: IoMode::Stream,
            read_buffer_kb: Some(4),
            adaptive_io: false,
            read_ahead_blocks: Some(0),
            compression_level: DEFAULT_BGZF_COMPRESSION_LEVEL,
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
                    memory_budget_bytes: None,
                verbose: false,
                io_config,
                ..MergeConfig::default()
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

        for (name, stream_cfg, expect_zero_seeks) in [
            ("stream_ring.vcf.gz", stream_ring_cfg, true),
            ("stream_sync.vcf.gz", stream_sync_cfg, false),
        ] {
            let (stream_vcf_path, stream_vcf_stats) = run_with_io(name, stream_cfg)?;
            let stream_vcf = String::from_utf8(read_bgzf_bytes(&stream_vcf_path)?)?;
            assert_eq!(stream_vcf, indexed_vcf);
            assert_eq!(indexed_vcf_stats.total_variant_sites, 5);
            assert_eq!(stream_vcf_stats.total_variant_sites, 5);
            if expect_zero_seeks {
                assert_eq!(stream_vcf_stats.total_seeks, 0);
            }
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
                    memory_budget_bytes: None,
                verbose: false,
                io_config: IoConfig {
                    mode,
                    ..IoConfig::default()
                },
                ..MergeConfig::default()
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
    fn test_split_regions_for_batch_budget_coalesces_30mb_stubs() {
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr4".to_string(),
            length: Some(134_217_728),
        }];
        let macro_regions = plan_macro_regions_with_targets(&contigs, 33_554_432, 131_072, None);
        assert_eq!(macro_regions.len(), 4);

        // 1,024 total windows / 11 windows/batch = 93 x 11-window regions + 1 x 1-window tail
        // (zero mid-contig 256 % 11 = 3-window stubs!)
        let split = split_regions_for_batch_budget(&macro_regions, 11);
        let batches = build_macro_batches(&split, 11);
        assert_eq!(batches.len(), 94);
        for b in &batches[..93] {
            let wins: usize = b
                .iter()
                .map(|r| {
                    let (sw, ew) = r.window_id_range();
                    (ew - sw + 1) as usize
                })
                .sum();
            assert_eq!(wins, 11);
        }
        let (sw, ew) = batches[93][0].window_id_range();
        assert_eq!(ew - sw + 1, 1);
    }

    #[test]
    fn test_auto_sizing_1000_plus_samples_and_cgroup_cap() {
        assert_eq!(est_bytes_per_sample_window(131_072), 256 * 1024);
        assert_eq!(est_bytes_per_sample_window(65_536), 128 * 1024);
        assert_eq!(est_bytes_per_sample_window(32_768), 64 * 1024);
        assert_eq!(est_bytes_per_sample_window(16_384), 32 * 1024);
        assert_eq!(est_bytes_per_sample_window(8_192), 16 * 1024);
        assert_eq!(est_bytes_per_sample_window(1), 16 * 1024);

        const GIB: u64 = 1024 * 1024 * 1024;

        // Throughput-first defaults never silently shrink window size with cohort size
        assert_eq!(auto_window_size_with_budget(10, None), 131_072);
        assert_eq!(auto_window_size_with_budget(365, None), 131_072);
        assert_eq!(auto_window_size_with_budget(1087, None), 131_072);
        assert_eq!(auto_window_size_with_budget(4000, None), 131_072);
        assert_eq!(auto_window_size_with_budget(10_000, None), 131_072);

        // Opt-in --memory-budget steps down windows cleanly to fit 4 windows in budget/20
        assert_eq!(auto_window_size_with_budget(365, Some(64 * GIB)), 131_072);
        assert_eq!(auto_window_size_with_budget(1200, Some(64 * GIB)), 131_072);
        assert_eq!(auto_window_size_with_budget(4000, Some(64 * GIB)), 65_536);
        assert_eq!(auto_window_size_with_budget(4000, Some(16 * GIB)), 16_384);
        assert_eq!(auto_window_size_with_budget(10_000, Some(16 * GIB)), 8_192);
        assert_eq!(auto_window_size_with_budget(4000, Some(2 * GIB)), 8_192);

        // Without --memory-budget, memtable scales by thread count (12..32 windows) without silent caps
        assert_eq!(auto_memtable_mb_with_budget(10, 131_072, 32, None), 256);
        assert_eq!(auto_memtable_mb_with_budget(365, 131_072, 32, None), 1472);
        assert_eq!(auto_memtable_mb_with_budget(1087, 131_072, 32, None), 4352);
        assert_eq!(auto_memtable_mb_with_budget(1087, 131_072, 64, None), 8704);

        // With --memory-budget, memtable caps near budget/20 while preserving >=2 windows within budget/8
        assert_eq!(
            auto_memtable_mb_with_budget(365, 131_072, 32, Some(16 * GIB)),
            768
        );
        assert_eq!(
            auto_memtable_mb_with_budget(365, 131_072, 32, Some(32 * GIB)),
            1472
        );
        assert_eq!(
            auto_memtable_mb_with_budget(365, 131_072, 32, Some(64 * GIB)),
            1472
        );
        assert_eq!(
            auto_memtable_mb_with_budget(4000, 32_768, 32, Some(64 * GIB)),
            3264
        );
        assert_eq!(
            auto_memtable_mb_with_budget(4000, 32_768, 32, Some(128 * GIB)),
            4032
        );
        assert_eq!(
            auto_memtable_mb_with_budget(4000, 32_768, 32, Some(2 * GIB)),
            256
        );

        // Shared batch-window budgeting caps large cohorts without changing small-cohort
        // behavior or overriding smaller --macro-region-size.
        assert_eq!(
            compute_max_batch_windows(2_507, 131_072, 33_554_432, 96, None),
            32
        );
        assert_eq!(
            compute_max_batch_windows(2_005, 131_072, 33_554_432, 96, Some(64 * GIB)),
            6
        );
        assert_eq!(
            compute_max_batch_windows(2_005, 131_072, 1_048_576, 96, None),
            8
        );
        assert_eq!(
            compute_max_batch_windows(3, 131_072, 33_554_432, 8, None),
            256
        );

        // --pvcf sub-region sizing uses a deterministic 32 GiB ceiling when --memory-budget is
        // unset (zero extra seeks for small/medium cohorts across Linux and macOS, while capping
        // large cohorts without OOMing) and honors explicit --memory-budget identically.
        assert_eq!(
            compute_pvcf_max_batch_windows(10, 131_072, 33_554_432, 8, None),
            256
        );
        assert_eq!(
            compute_pvcf_max_batch_windows(400, 131_072, 33_554_432, 96, None),
            256
        );
        assert_eq!(
            compute_pvcf_max_batch_windows(512, 131_072, 33_554_432, 96, None),
            256
        );
        assert_eq!(
            compute_pvcf_max_batch_windows(513, 131_072, 33_554_432, 96, None),
            255
        );
        assert_eq!(
            compute_pvcf_max_batch_windows(1_005, 131_072, 33_554_432, 96, None),
            130
        );
        assert_eq!(
            compute_pvcf_max_batch_windows(2_507, 131_072, 33_554_432, 96, None),
            52
        );
        assert_eq!(
            compute_pvcf_max_batch_windows(2_005, 131_072, 33_554_432, 96, Some(64 * GIB)),
            6
        );
        assert_eq!(
            compute_pvcf_max_batch_windows(2_005, 131_072, 1_048_576, 96, None),
            8
        );
    }

    #[test]
    fn test_auto_stream_io_params_matrix_and_invariants() {
        const MIB: usize = 1024 * 1024;
        const GIB: u64 = 1024 * 1024 * 1024;

        let cohorts = [
            1, 10, 100, 365, 500, 750, 1087, 1500, 2048, 4000, 5000, 8000, 10_000,
        ];
        let mem_budgets = [
            Some(2 * GIB),
            Some(8 * GIB),
            Some(16 * GIB),
            Some(32 * GIB),
            Some(64 * GIB),
            Some(128 * GIB),
            Some(256 * GIB),
        ];

        // Unthrottled default (budget = None) always picks stripe-aligned 4 MiB x ra=1 across cohorts
        for &n in &cohorts {
            assert_eq!(
                auto_stream_io_params_with_budget(n, true, true, None, None, None),
                AutoStreamIoParams {
                    buf_cap: 4 * MIB,
                    read_ahead_blocks: 1,
                }
            );
        }

        // Budgeted mode obeys ring <= clamp(budget / 4, 64 MiB, 16 GiB) and pow2 buf_cap
        for &n in &cohorts {
            for &budget in &mem_budgets {
                let params = auto_stream_io_params_with_budget(n, true, true, budget, None, None);
                assert!(
                    params.buf_cap.is_power_of_two(),
                    "N={n}, budget={budget:?}: buf_cap {} not pow2",
                    params.buf_cap
                );
                assert!(
                    (64 * 1024..=4 * MIB).contains(&params.buf_cap),
                    "N={n}, budget={budget:?}: buf_cap {} out of bounds",
                    params.buf_cap
                );
                let ring_budget_bytes =
                    (budget.unwrap() / 4).clamp(64 * 1024 * 1024, 16 * GIB) as usize;
                if params.read_ahead_blocks > 0 {
                    let total_ring_bytes = n
                        .saturating_mul(params.read_ahead_blocks + 1)
                        .saturating_mul(params.buf_cap);
                    assert!(
                        total_ring_bytes <= ring_budget_bytes,
                        "N={n}, budget={budget:?}: total_ring_bytes={total_ring_bytes} > budget={ring_budget_bytes} (buf_cap={}, ra={})",
                        params.buf_cap,
                        params.read_ahead_blocks
                    );
                }
            }
        }

        assert_eq!(
            auto_stream_io_params_with_budget(1087, true, true, Some(64 * GIB), None, None),
            AutoStreamIoParams {
                buf_cap: 4 * MIB,
                read_ahead_blocks: 1,
            }
        );
        assert_eq!(
            auto_stream_io_params_with_budget(1087, true, true, Some(16 * GIB), None, None),
            AutoStreamIoParams {
                buf_cap: MIB,
                read_ahead_blocks: 2,
            }
        );
        assert_eq!(
            auto_stream_io_params_with_budget(4000, true, true, Some(16 * GIB), None, None),
            AutoStreamIoParams {
                buf_cap: 512 * 1024,
                read_ahead_blocks: 1,
            }
        );
        assert_eq!(
            auto_stream_io_params_with_budget(4000, true, true, Some(2 * GIB), None, None),
            AutoStreamIoParams {
                buf_cap: 64 * 1024,
                read_ahead_blocks: 1,
            }
        );
        assert_eq!(
            auto_stream_io_params_with_budget(8000, true, true, Some(2 * GIB), None, None),
            AutoStreamIoParams {
                buf_cap: 64 * 1024,
                read_ahead_blocks: 0,
            }
        );

        // Overrides and non-stream / uncached modes
        assert_eq!(
            auto_stream_io_params_with_budget(1087, false, true, None, None, Some(4)),
            AutoStreamIoParams {
                buf_cap: 64 * 1024,
                read_ahead_blocks: 0,
            }
        );
        assert_eq!(
            auto_stream_io_params_with_budget(1087, true, false, Some(64 * GIB), Some(512), Some(3)),
            AutoStreamIoParams {
                buf_cap: 512 * 1024,
                read_ahead_blocks: 0,
            }
        );
        assert_eq!(
            auto_stream_io_params_with_budget(1087, true, true, Some(64 * GIB), Some(1536), Some(0)),
            AutoStreamIoParams {
                buf_cap: 1536 * 1024,
                read_ahead_blocks: 0,
            }
        );
        assert_eq!(
            auto_stream_io_params_with_budget(1087, true, true, None, Some(4096), Some(1)),
            AutoStreamIoParams {
                buf_cap: 4 * MIB,
                read_ahead_blocks: 1,
            }
        );
    }

    #[test]
    fn test_adaptive_io_controller_step_up_keep_and_revert_cooldown() {
        let mk_obs = |pread_bytes: u64, pread_ms: u64, wait_ms: u64, task_sum_ms: u64| {
            (
                BatchIngestStats {
                    ingest_wall_secs: 0.2,
                    counters: IoCounters {
                        pread_calls: 100,
                        pread_bytes,
                        pread_ns: pread_ms * 1_000_000,
                        wait_ns: wait_ms * 1_000_000,
                        io_stall_ns: wait_ms * 1_000_000,
                        seeks: 0,
                    },
                    task_total_ns_sum: task_sum_ms * 1_000_000,
                    task_p50_ms: 2.0,
                    task_p95_ms: 5.0,
                    task_max_ms: 50.0,
                    slowest_sample_name: String::from("S0"),
                    slowest_sample_stall_ms: wait_ms as f64,
                    slowest_sample_pread_ms: pread_ms as f64,
                    transpose_ms: 0.5,
                },
                RingReaderStats {
                    pread_calls: 100,
                    pread_bytes,
                    pread_ns: pread_ms * 1_000_000,
                },
            )
        };

        let mut ctrl = AdaptiveIoController::new(true, 32, 64);

        // 1. Healthy batches (io_wait < 5%) never trigger StepUp
        let (healthy_stats, healthy_reader) = mk_obs(300 * 1024 * 1024, 6_000, 10, 4_000);
        for _ in 0..5 {
            assert_eq!(
                ctrl.observe_batch(&healthy_stats, healthy_reader),
                AdaptiveIoAction::None
            );
        }

        // 2. Non-consecutive stalls reset when interrupted by a healthy batch
        let (stall_stats, stall_reader) = mk_obs(300 * 1024 * 1024, 16_000, 400, 4_000);
        assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        assert_eq!(
            ctrl.observe_batch(&healthy_stats, healthy_reader),
            AdaptiveIoAction::None
        );

        // 3 consecutive stalling trigger batches enter Baseline; 4 baseline batches emit StepUp (32 -> 40)
        // Baseline effective_bps at limit=32: 32 * 300 MiB / 16s = 600 MiB/s
        for _ in 0..6 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        match ctrl.observe_batch(&stall_stats, stall_reader) {
            AdaptiveIoAction::StepUp { from, to, .. } => {
                assert_eq!((from, to), (32, 40));
            }
            other => panic!("expected StepUp, got {other:?}"),
        }

        // First batch after StepUp is discarded as a settle batch, even with wildly skewed reader_stats
        let (_, skewed_settle_reader) = mk_obs(300 * 1024 * 1024, 1_000_000, 400, 4_000);
        assert_eq!(
            ctrl.observe_batch(&stall_stats, skewed_settle_reader),
            AdaptiveIoAction::None
        );

        // 3. Probe over 4 valid batches with >= 8% gain keeps 40 (and ignores skewed settle batch above)
        // Probe effective_bps at limit=40: 40 * 300 MiB / 16s = 750 MiB/s (+25% > +8%)
        for _ in 0..3 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        match ctrl.observe_batch(&stall_stats, stall_reader) {
            AdaptiveIoAction::Keep {
                limit, probe_bps, ..
            } => {
                assert_eq!(limit, 40);
                let probe_mib_s = probe_bps / (1024.0 * 1024.0);
                assert!(
                    (probe_mib_s - 750.0).abs() < 1.0,
                    "settle batch polluted probe_bps: {probe_mib_s:.2} MiB/s"
                );
            }
            other => panic!("expected Keep, got {other:?}"),
        }

        // 2 cooldown batches after Keep do not monitor
        for _ in 0..2 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }

        // 3 trigger + 4 baseline batches step up 40 -> 48 (baseline 750 MiB/s)
        for _ in 0..6 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        match ctrl.observe_batch(&stall_stats, stall_reader) {
            AdaptiveIoAction::StepUp { from, to, .. } => assert_eq!((from, to), (40, 48)),
            other => panic!("expected StepUp 40->48, got {other:?}"),
        }

        // 4. Saturated OSTs: pread time scales linearly with limit=48 => same 750 MiB/s (< 1.08 * 750)
        // Probe effective_bps at limit=48: 48 * 300 MiB / 19.2s = 750 MiB/s
        // First batch is discarded as the settle batch (feed fast phantom numbers to verify it's ignored).
        let (sat_stats, sat_reader) = mk_obs(300 * 1024 * 1024, 19_200, 400, 4_000);
        let (_, fast_phantom_reader) = mk_obs(300 * 1024 * 1024, 1_000, 400, 4_000);
        assert_eq!(
            ctrl.observe_batch(&sat_stats, fast_phantom_reader),
            AdaptiveIoAction::None
        );
        for _ in 0..3 {
            assert_eq!(ctrl.observe_batch(&sat_stats, sat_reader), AdaptiveIoAction::None);
        }
        match ctrl.observe_batch(&sat_stats, sat_reader) {
            AdaptiveIoAction::Revert {
                from,
                to,
                cooldown,
                ..
            } => {
                assert_eq!((from, to), (48, 40));
                assert_eq!(cooldown, 32);
            }
            other => panic!("expected Revert 48->40, got {other:?}"),
        }

        // 32-batch cooldown prevents re-probing on saturated OSTs
        for _ in 0..32 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        // After 32-batch cooldown, 3 trigger + 4 baseline batches trigger another probe
        for _ in 0..6 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        match ctrl.observe_batch(&stall_stats, stall_reader) {
            AdaptiveIoAction::StepUp { from, to, .. } => assert_eq!((from, to), (40, 48)),
            other => panic!("expected StepUp after cooldown, got {other:?}"),
        }

        // 5. Second consecutive revert doubles cooldown backoff to 64 batches
        for _ in 0..4 {
            assert_eq!(ctrl.observe_batch(&sat_stats, sat_reader), AdaptiveIoAction::None);
        }
        match ctrl.observe_batch(&sat_stats, sat_reader) {
            AdaptiveIoAction::Revert {
                from,
                to,
                cooldown,
                ..
            } => {
                assert_eq!((from, to), (48, 40));
                assert_eq!(cooldown, 64);
            }
            other => panic!("expected 2nd Revert 48->40, got {other:?}"),
        }

        // 6. Keeping a step-up resets revert_streak back to 0 (next revert uses 32 again)
        for _ in 0..64 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        for _ in 0..6 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl.observe_batch(&stall_stats, stall_reader),
            AdaptiveIoAction::StepUp {
                from: 40,
                to: 48,
                ..
            }
        ));
        // Boost throughput at 48 by > 8% so Keep triggers (48 * 300 MiB / 16s = 900 MiB/s vs 750 MiB/s)
        for _ in 0..4 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl.observe_batch(&stall_stats, stall_reader),
            AdaptiveIoAction::Keep { limit: 48, .. }
        ));
        for _ in 0..2 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        for _ in 0..6 {
            assert_eq!(ctrl.observe_batch(&stall_stats, stall_reader), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl.observe_batch(&stall_stats, stall_reader),
            AdaptiveIoAction::StepUp {
                from: 48,
                to: 56,
                ..
            }
        ));
        // Saturated at 56 -> Revert should use initial 32-batch cooldown again
        let (sat56_stats, sat56_reader) = mk_obs(300 * 1024 * 1024, 22_400, 400, 4_000);
        for _ in 0..4 {
            assert_eq!(
                ctrl.observe_batch(&sat56_stats, sat56_reader),
                AdaptiveIoAction::None
            );
        }
        match ctrl.observe_batch(&sat56_stats, sat56_reader) {
            AdaptiveIoAction::Revert {
                from,
                to,
                cooldown,
                ..
            } => {
                assert_eq!((from, to), (56, 48));
                assert_eq!(cooldown, 32);
            }
            other => panic!("expected Revert 56->48 with reset cooldown, got {other:?}"),
        }
    }

    #[test]
    fn test_adaptive_io_controller_unbiased_baseline_and_transient_abort() {
        let mk_obs = |bps_mib_s: f64, limit: usize, wait_ms: u64, task_sum_ms: u64| {
            let pread_bytes = 300 * 1024 * 1024u64;
            let bps_bytes_s = bps_mib_s * 1024.0 * 1024.0;
            let pread_ns = (((limit as f64) * (pread_bytes as f64)) / bps_bytes_s * 1e9).round()
                as u64;
            (
                BatchIngestStats {
                    ingest_wall_secs: (pread_bytes as f64) / bps_bytes_s,
                    counters: IoCounters {
                        pread_calls: 100,
                        pread_bytes,
                        pread_ns,
                        wait_ns: wait_ms * 1_000_000,
                        io_stall_ns: wait_ms * 1_000_000,
                        seeks: 0,
                    },
                    task_total_ns_sum: task_sum_ms * 1_000_000,
                    task_p50_ms: 2.0,
                    task_p95_ms: 5.0,
                    task_max_ms: 50.0,
                    slowest_sample_name: String::from("S0"),
                    slowest_sample_stall_ms: wait_ms as f64,
                    slowest_sample_pread_ms: pread_ns as f64 / 1e6,
                    transpose_ms: 0.5,
                },
                RingReaderStats {
                    pread_calls: 100,
                    pread_bytes,
                    pread_ns,
                },
            )
        };

        // 1. Transient stall abort: 3 stalling trigger batches followed by 4 healthy batches abort without StepUp
        let mut ctrl = AdaptiveIoController::new(true, 40, 64);
        let (dip_stats, dip_reader) = mk_obs(1870.0, 40, 400, 4_000);
        let (healthy_stats, healthy_reader) = mk_obs(2200.0, 40, 10, 4_000);
        for _ in 0..3 {
            assert_eq!(ctrl.observe_batch(&dip_stats, dip_reader), AdaptiveIoAction::None);
        }
        for _ in 0..4 {
            assert_eq!(
                ctrl.observe_batch(&healthy_stats, healthy_reader),
                AdaptiveIoAction::None
            );
        }
        // Must require another full 3 trigger batches after abort (not immediate StepUp)
        assert_eq!(ctrl.observe_batch(&dip_stats, dip_reader), AdaptiveIoAction::None);
        assert_eq!(ctrl.observe_batch(&dip_stats, dip_reader), AdaptiveIoAction::None);
        assert_eq!(ctrl.observe_batch(&dip_stats, dip_reader), AdaptiveIoAction::None);

        // 2. Regression-to-the-mean resistance:
        //    3 depressed dip stalls at 1870 MiB/s triggered Baseline above.
        //    Now feed 4 unbiased baseline batches (2 stalling @ 1900 MiB/s, 2 healthy @ 2200 MiB/s => mean 2050 MiB/s).
        let (base_stall_s, base_stall_r) = mk_obs(1900.0, 40, 400, 4_000);
        let (base_ok_s, base_ok_r) = mk_obs(2200.0, 40, 10, 4_000);
        assert_eq!(ctrl.observe_batch(&base_stall_s, base_stall_r), AdaptiveIoAction::None);
        assert_eq!(ctrl.observe_batch(&base_ok_s, base_ok_r), AdaptiveIoAction::None);
        assert_eq!(ctrl.observe_batch(&base_stall_s, base_stall_r), AdaptiveIoAction::None);
        let baseline_mib_s = match ctrl.observe_batch(&base_ok_s, base_ok_r) {
            AdaptiveIoAction::StepUp {
                from,
                to,
                baseline_bps,
            } => {
                assert_eq!((from, to), (40, 48));
                let mib_s = baseline_bps / (1024.0 * 1024.0);
                assert!(
                    (mib_s - 2050.0).abs() < 2.0,
                    "expected unbiased baseline ~2050 MiB/s, got {mib_s:.2}"
                );
                mib_s
            }
            other => panic!("expected StepUp 40->48, got {other:?}"),
        };
        assert!(baseline_mib_s > 2000.0);

        // Settle batch + 4 probe batches at ~2120 MiB/s (same noise floor: beats biased 1870 by +13%,
        // but beats unbiased 2050 by only +3.4% < +8%), so saturated Lustre cleanly reverts!
        let (probe_s, probe_r) = mk_obs(2120.0, 48, 300, 4_000);
        for _ in 0..4 {
            assert_eq!(ctrl.observe_batch(&probe_s, probe_r), AdaptiveIoAction::None);
        }
        match ctrl.observe_batch(&probe_s, probe_r) {
            AdaptiveIoAction::Revert {
                from,
                to,
                cooldown,
                ..
            } => {
                assert_eq!((from, to), (48, 40));
                assert_eq!(cooldown, 32);
            }
            other => panic!("expected Revert 48->40 on saturated jitter, got {other:?}"),
        }

        // 3. Clamping spawn ceiling stops further StepUp attempts above the OS thread limit
        ctrl.clamp_spawn_ceiling(40, 40);
        for _ in 0..8 {
            assert_eq!(ctrl.observe_batch(&base_stall_s, base_stall_r), AdaptiveIoAction::None);
        }
    }

    #[test]
    fn test_adaptive_io_controller_no_dip_ratchet_no_limit_inflation_and_step_down() {
        let mk_obs = |wall_mib_s: f64, littles_mib_s: f64, limit: usize, wait_ms: u64| {
            let pread_bytes = 300 * 1024 * 1024u64;
            let pread_ns = (((limit as f64) * (pread_bytes as f64))
                / (littles_mib_s * 1024.0 * 1024.0)
                * 1e9)
                .round() as u64;
            (
                BatchIngestStats {
                    ingest_wall_secs: (pread_bytes as f64) / (wall_mib_s * 1024.0 * 1024.0),
                    counters: IoCounters {
                        pread_calls: 100,
                        pread_bytes,
                        pread_ns,
                        wait_ns: wait_ms * 1_000_000,
                        io_stall_ns: wait_ms * 1_000_000,
                        seeks: 0,
                    },
                    task_total_ns_sum: 4_000 * 1_000_000,
                    task_p50_ms: 2.0,
                    task_p95_ms: 5.0,
                    task_max_ms: 50.0,
                    slowest_sample_name: String::from("S0"),
                    slowest_sample_stall_ms: wait_ms as f64,
                    slowest_sample_pread_ms: pread_ns as f64 / 1e6,
                    transpose_ms: 0.5,
                },
                RingReaderStats {
                    pread_calls: 100,
                    pread_bytes,
                    pread_ns,
                },
            )
        };

        // 1. cur_limit multiplier inflation cannot fake throughput gain when wall-clock throughput is flat
        let mut ctrl_inflate = AdaptiveIoController::new(true, 32, 64);
        let (s32, r32) = mk_obs(1000.0, 1000.0, 32, 400);
        for _ in 0..6 {
            assert_eq!(ctrl_inflate.observe_batch(&s32, r32), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl_inflate.observe_batch(&s32, r32),
            AdaptiveIoAction::StepUp {
                from: 32,
                to: 40,
                ..
            }
        ));
        // Little's Law looks 25% higher due to cur_limit=40, but real wall_mib_s stays flat at 1000
        let (s40_flat, r40_flat) = mk_obs(1000.0, 1250.0, 40, 400);
        for _ in 0..4 {
            assert_eq!(
                ctrl_inflate.observe_batch(&s40_flat, r40_flat),
                AdaptiveIoAction::None
            );
        }
        assert!(matches!(
            ctrl_inflate.observe_batch(&s40_flat, r40_flat),
            AdaptiveIoAction::Revert {
                from: 40,
                to: 32,
                ..
            }
        ));

        // 2. Dip-recovery ratchet prevention (`best_bps` high-watermark) + congestion StepDown
        let mut ctrl = AdaptiveIoController::new(true, 32, 48);
        let (s32_base, r32_base) = mk_obs(1400.0, 1400.0, 32, 400);
        for _ in 0..6 {
            assert_eq!(ctrl.observe_batch(&s32_base, r32_base), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl.observe_batch(&s32_base, r32_base),
            AdaptiveIoAction::StepUp {
                from: 32,
                to: 40,
                ..
            }
        ));
        let (s40_good, r40_good) = mk_obs(1600.0, 1600.0, 40, 400);
        for _ in 0..4 {
            assert_eq!(ctrl.observe_batch(&s40_good, r40_good), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl.observe_batch(&s40_good, r40_good),
            AdaptiveIoAction::Keep { limit: 40, .. }
        ));
        for _ in 0..2 {
            assert_eq!(ctrl.observe_batch(&s40_good, r40_good), AdaptiveIoAction::None);
        }

        // Transient dip to 1200 MiB/s (still >= 0.70 * 1600 so no StepDown) triggers StepUp 40->48,
        // then "recovers" only to 1350 MiB/s (+12.5% above 1200, but below 1.08 * best_bps=1600) => Revert!
        let (s40_dip, r40_dip) = mk_obs(1200.0, 1200.0, 40, 400);
        for _ in 0..6 {
            assert_eq!(ctrl.observe_batch(&s40_dip, r40_dip), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl.observe_batch(&s40_dip, r40_dip),
            AdaptiveIoAction::StepUp {
                from: 40,
                to: 48,
                ..
            }
        ));
        let (s48_recov, r48_recov) = mk_obs(1350.0, 1350.0, 48, 400);
        for _ in 0..4 {
            assert_eq!(ctrl.observe_batch(&s48_recov, r48_recov), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl.observe_batch(&s48_recov, r48_recov),
            AdaptiveIoAction::Revert {
                from: 48,
                to: 40,
                ..
            }
        ));

        // 3. Genuine gain to 1800 MiB/s reaches max_limit=48, then severe congestion (1000 < 0.70*1800) steps down 48->40
        for _ in 0..32 {
            assert_eq!(ctrl.observe_batch(&s40_good, r40_good), AdaptiveIoAction::None);
        }
        for _ in 0..6 {
            assert_eq!(ctrl.observe_batch(&s40_good, r40_good), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl.observe_batch(&s40_good, r40_good),
            AdaptiveIoAction::StepUp {
                from: 40,
                to: 48,
                ..
            }
        ));
        let (s48_fast, r48_fast) = mk_obs(1800.0, 1800.0, 48, 400);
        for _ in 0..4 {
            assert_eq!(ctrl.observe_batch(&s48_fast, r48_fast), AdaptiveIoAction::None);
        }
        assert!(matches!(
            ctrl.observe_batch(&s48_fast, r48_fast),
            AdaptiveIoAction::Keep { limit: 48, .. }
        ));
        for _ in 0..2 {
            assert_eq!(ctrl.observe_batch(&s48_fast, r48_fast), AdaptiveIoAction::None);
        }

        // Now at max_limit=48; sustained congestion at 1000 MiB/s triggers StepDown 48 -> 40!
        let (s48_cong, r48_cong) = mk_obs(1000.0, 1000.0, 48, 400);
        for _ in 0..6 {
            assert_eq!(ctrl.observe_batch(&s48_cong, r48_cong), AdaptiveIoAction::None);
        }
        match ctrl.observe_batch(&s48_cong, r48_cong) {
            AdaptiveIoAction::StepDown {
                from,
                to,
                cooldown,
                ..
            } => {
                assert_eq!((from, to), (48, 40));
                assert_eq!(cooldown, 32);
            }
            other => panic!("expected StepDown 48->40, got {other:?}"),
        }
    }

    #[test]
    fn test_parse_meminfo_total_bytes() {
        let sample = "\
MemTotal:       65768420 kB
MemFree:        12345678 kB
MemAvailable:   45678900 kB
";
        assert_eq!(
            parse_meminfo_total_bytes(sample),
            Some(65_768_420u64 * 1024)
        );
        assert_eq!(parse_meminfo_total_bytes("MemFree: 1000 kB\n"), None);
    }

    #[test]
    fn test_prefetch_matches_sync_across_many_batches_and_windows() -> Result<()> {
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
                    memory_budget_bytes: None,
                verbose: false,
                io_config,
                ..MergeConfig::default()
            };
            let stats = run_merge_pipeline(&cfg)?;
            let mut reader = bgzf::io::Reader::new(File::open(&out_path)?);
            let mut bytes = Vec::new();
            reader.read_to_end(&mut bytes)?;
            Ok((bytes, stats))
        };

        let indexed_cfg = IoConfig {
            mode: IoMode::Indexed,
            ..IoConfig::default()
        };
        let stream_cfg = IoConfig {
            mode: IoMode::Stream,
            ..IoConfig::default()
        };

        let (idx_bytes, idx_stats) = run_bcf("indexed.bcf", indexed_cfg)?;
        let (stream_bytes, stream_stats) = run_bcf("stream.bcf", stream_cfg)?;
        assert_eq!(idx_bytes, stream_bytes);
        assert_eq!(
            idx_stats.total_variant_sites,
            stream_stats.total_variant_sites
        );
        assert!(idx_stats.total_variant_sites > 0);
        assert!(!IoConfig::default().adaptive_io);

        Ok(())
    }

    #[test]
    fn test_ring_wave_dispatch_matches_indexed_bit_for_bit() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1_dense.g.vcf.gz");
        let s2_path = dir.path().join("S2_shallow.g.vcf.gz");
        let s3_path = dir.path().join("S3_mixed.g.vcf.gz");

        let header = |name: &str| {
            format!(
                "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=500000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n"
            )
        };
        let mut s1 = header("S1");
        let mut s2 = header("S2");
        let mut s3 = header("S3");

        // Make S1 and S3 span multiple 4 KiB compressed blocks so wave dispatch + cur_buf
        // hints + asymmetric EWMA exercise multiple refill cycles across batches, while S2
        // stays shallow with long reference blocks.
        for k in 0..900u32 {
            let var_pos = k * 500 + 1;
            s1.push_str(&format!(
                "chr1\t{var_pos}\t.\tA\tG,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:600,0,580,650,620,990\n"
            ));
            let b_start = var_pos + 1;
            let b_end = var_pos + 499;
            s1.push_str(&format!(
                "chr1\t{b_start}\t.\tC\t<*>\t0\t.\tEND={b_end}\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:20:24:0,40,400\n"
            ));
        }
        s1.push_str(
            "chr1\t450001\t.\tC\t<*>\t0\t.\tEND=500000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:40:20:24:0,40,400\n",
        );
        s2.push_str(
            "chr1\t1\t.\tN\t<*>\t0\t.\tEND=500000\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:45:25:28:0,50,500\n",
        );
        for k in 0..250u32 {
            let var_pos = k * 2_000 + 1;
            s3.push_str(&format!(
                "chr1\t{var_pos}\t.\tG\tT,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:28:14,14,0:0.5,0:550,0,520,600,580,990\n"
            ));
            let b_start = var_pos + 1;
            let b_end = var_pos + 1_999;
            s3.push_str(&format!(
                "chr1\t{b_start}\t.\tA\t<*>\t0\t.\tEND={b_end}\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:42:22:25:0,45,450\n"
            ));
        }

        write_indexed_gvcf_from_str(&s1_path, &s1)?;
        write_indexed_gvcf_from_str(&s2_path, &s2)?;
        write_indexed_gvcf_from_str(&s3_path, &s3)?;

        let run_with = |name: &str, io_config: IoConfig| -> Result<(Vec<u8>, MergeStats)> {
            let out_path = dir.path().join(name);
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone(), s3_path.clone()],
                output_vcf: out_path.clone(),
                base_pvcf: None,
                index_format: OutputIndexFormat::Csi,
                target_regions: None,
                ploidy_config: PloidyConfig::new(),
                filter_config: FilterConfig::default(),
                macro_region_size: 50_000,
                window_size: 25_000,
                    memory_budget_bytes: None,
                verbose: false,
                io_config,
                ..MergeConfig::default()
            };
            let stats = run_merge_pipeline(&cfg)?;
            let mut reader = bgzf::io::Reader::new(File::open(&out_path)?);
            let mut bytes = Vec::new();
            reader.read_to_end(&mut bytes)?;
            Ok((bytes, stats))
        };

        let (idx_bytes, idx_stats) = run_with(
            "indexed.bcf",
            IoConfig {
                mode: IoMode::Indexed,
                ..IoConfig::default()
            },
        )?;
        let (ring_bytes, ring_stats) = run_with(
            "ring_wave.bcf",
            IoConfig {
                mode: IoMode::Stream,
                read_buffer_kb: Some(4),
                read_ahead_blocks: Some(1),
                adaptive_io: false,
                ..IoConfig::default()
            },
        )?;

        assert_eq!(ring_bytes, idx_bytes);
        assert_eq!(ring_stats.total_variant_sites, idx_stats.total_variant_sites);
        assert!(ring_stats.total_variant_sites > 100);
        assert_eq!(ring_stats.total_seeks, 0);

        Ok(())
    }

    #[test]
    fn test_cur_buffered_wave_avoids_false_deferral() {
        // Streams that already hold buffered bytes (`cur_rem_bytes > 0`) or have a ready/EOF
        // ring slot must dispatch immediately after Wave 1 rather than blocking in wait_for_any_ready.
        assert!(should_run_in_cur_buffered_wave(false, 1));
        assert!(should_run_in_cur_buffered_wave(false, 512 * 1024));
        assert!(should_run_in_cur_buffered_wave(true, 0));
        assert!(should_run_in_cur_buffered_wave(true, 4096));
        assert!(!should_run_in_cur_buffered_wave(false, 0));
    }

    #[test]
    fn test_end_to_end_heterogeneous_provenance_rnc_masking_info_and_pvcf() -> Result<()> {
        use noodles::bcf;
        use noodles::bgzf;
        use noodles::vcf;
        use noodles::vcf::variant::RecordBuf;
        use noodles::vcf::variant::record::Samples as _;
        use noodles::vcf::variant::record::samples::Sample as _;
        use noodles::vcf::variant::record::samples::series::Value as SampleVal;
        use noodles::vcf::variant::record_buf::info::field::{Value as InfoVal, value::Array as InfoArr};
        use std::io::Read;

        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");
        let s3_path = dir.path().join("S3.g.vcf.gz");

        let s1_vcf = "\
##fileformat=VCFv4.2
##DeepVariant_version=1.9.0
##reference=GRCh38.fa
##contig=<ID=chr1,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t1000\t.\tA\tG,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t0|1:50:32:16,16,0:0.5,0:500,0,480,550,520,990:1000
chr1\t1001\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
";
        let s2_vcf = "\
##fileformat=VCFv4.2
##DeepVariant_version=1.9.0
##reference=GRCh38.fa
##contig=<ID=chr1,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t1000\t.\tA\tG,<*>\t40.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:35:20:10,10,0:0.5,0:400,0,380,450,420,990
chr1\t1001\t.\tN\t<*>\t0\t.\tEND=1999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t2000\t.\tC\tT,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:500,0,480,550,520,990
chr1\t2001\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
";
        let s3_vcf = "\
##fileformat=VCFv4.2
##DeepVariant_version=1.10.0
##reference=GRCh38.fa
##contig=<ID=chr1,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr1\t1\t.\tN\t<*>\t0\t.\tEND=2999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,60,600
chr1\t3000\t.\tG\tA,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:32:16,16,0:0.5,0:700,0,680,750,720,990
chr1\t3001\t.\tN\t<*>\t0\t.\tEND=50000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:28:0,60,600
";
        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;
        write_indexed_gvcf_from_str(&s3_path, s3_vcf)?;

        // Phase 1: Base cohort (S1+S2 homogeneous DV 1.9.0) with min_sample_dp=25, emit_rnc=true, extra_info=ALL
        // At chr1:1000: S2 (DP=20) masked -> ./., RNC="DD".
        // At chr1:2000: S1 (DP=30), S2 (DP=30) both called -> RNC omitted from FORMAT!
        let filter_cfg = FilterConfig {
            min_sample_dp: 25,
            min_sample_gq: 40,
            emit_rnc: true,
            extra_info: crate::genotyper::ExtraInfoFlags::ALL,
            ..FilterConfig::default()
        };
        let base_vcf = dir.path().join("base.vcf.gz");
        let base_bcf = dir.path().join("base.bcf");
        for base_out in [&base_vcf, &base_bcf] {
            let cfg = MergeConfig {
                input_gvcfs: vec![s1_path.clone(), s2_path.clone()],
                output_vcf: base_out.clone(),
                filter_config: filter_cfg,
                ..MergeConfig::default()
            };
            run_merge_pipeline(&cfg)?;
        }

        // Check base VCF header & conditional RNC + rich INFO
        {
            let mut raw = String::new();
            bgzf::io::Reader::new(std::fs::File::open(&base_vcf)?).read_to_string(&mut raw)?;
            assert!(raw.contains("##DeepVariant_version=1.9.0\n"));
            assert!(raw.contains("##reference=GRCh38.fa\n"));
            assert!(!raw.contains("##GLobster_input_profile="));
            let lines: Vec<&str> = raw.lines().filter(|l| !l.starts_with('#')).collect();
            assert_eq!(lines.len(), 2);
            // Site 1000 has RNC (S2 masked -> DD)
            assert!(lines[0].split('\t').nth(8).unwrap().ends_with(":RNC"));
            assert!(lines[0].split('\t').nth(10).unwrap().ends_with(":DD"));
            assert!(lines[0].split('\t').nth(7).unwrap().contains("MAF="));
            assert!(lines[0].split('\t').nth(7).unwrap().contains("F_MISSING=0.5"));
            // Site 2000 has no no-calls -> RNC omitted
            assert!(!lines[1].split('\t').nth(8).unwrap().contains("RNC"));
        }

        // Phase 2: Incremental --pVCF update adding S3 (DV 1.10.0) in both VCF and BCF
        // Emits compact aggregate ##GLobster_input_profile counts without per-sample ##SAMPLE/##META.
        let upd_vcf = dir.path().join("upd.vcf.gz");
        let upd_bcf = dir.path().join("upd.bcf");
        for (base_in, upd_out) in [(&base_vcf, &upd_vcf), (&base_bcf, &upd_bcf)] {
            let cfg = MergeConfig {
                base_pvcf: Some(base_in.clone()),
                input_gvcfs: vec![s3_path.clone()], // Strategy 3 pVCF-only + new sample
                output_vcf: upd_out.clone(),
                filter_config: filter_cfg,
                ..MergeConfig::default()
            };
            run_merge_pipeline(&cfg)?;
        }

        // Inspect updated VCF header and records
        {
            let mut raw = String::new();
            bgzf::io::Reader::new(std::fs::File::open(&upd_vcf)?).read_to_string(&mut raw)?;
            assert!(!raw.contains("##DeepVariant_version="));
            assert!(raw.contains("##GLobster_input_profile=<ID=P1,Count=2,DeepVariant_version=\"1.9.0\",reference=\"GRCh38.fa\">"));
            assert!(raw.contains("##GLobster_input_profile=<ID=P2,Count=1,DeepVariant_version=\"1.10.0\",reference=\"GRCh38.fa\">"));
            assert!(!raw.contains("##META=<ID=InputProfile"));
            assert!(!raw.contains("##SAMPLE=<ID="));

            let mut reader = vcf::io::Reader::new(bgzf::io::Reader::new(std::fs::File::open(&upd_vcf)?));
            let header = reader.read_header()?;
            let recs: Vec<RecordBuf> = reader
                .record_bufs(&header)
                .collect::<std::result::Result<Vec<_>, _>>()?;
            assert_eq!(recs.len(), 3);
            assert!(matches!(recs[0].info().get("MAF"), Some(Some(InfoVal::Float(_)))));
        }

        // Inspect updated BCF round-trip (provenance headers + conditional RNC + rich INFO)
        {
            let mut reader = bcf::io::Reader::new(std::fs::File::open(&upd_bcf)?);
            let header = reader.read_header()?;
            let mut hdr_bytes = Vec::new();
            noodles::vcf::io::Writer::new(&mut hdr_bytes).write_header(&header)?;
            let hdr_str = String::from_utf8_lossy(&hdr_bytes);
            assert!(hdr_str.contains("GLobster_input_profile"));
            assert!(!hdr_str.contains("##META=<ID=InputProfile"));
            assert!(!hdr_str.contains("##SAMPLE=<ID="));

            for p in [&upd_vcf, &upd_bcf] {
                let pvcf_ds = crate::pvcf::BasePvcfDataset::load(p)?;
                assert_eq!(pvcf_ds.sample_provenance.len(), 3);
                assert_eq!(
                    pvcf_ds.sample_provenance[0].get("DeepVariant_version"),
                    Some("1.9.0")
                );
                assert_eq!(
                    pvcf_ds.sample_provenance[1].get("DeepVariant_version"),
                    Some("1.9.0")
                );
                assert_eq!(
                    pvcf_ds.sample_provenance[2].get("DeepVariant_version"),
                    Some("1.10.0")
                );
            }

            // Phase 3: Partial Strategy 1 update (re-supplying only S3=DV 1.10.0 against
            // heterogeneous upd_vcf [P1:2, P2:1]) preserves exact aggregate profile counts.
            let upd_partial = dir.path().join("upd_partial.vcf.gz");
            run_merge_pipeline(&MergeConfig {
                base_pvcf: Some(upd_vcf.clone()),
                input_gvcfs: vec![s3_path.clone()],
                output_vcf: upd_partial.clone(),
                filter_config: filter_cfg,
                ..MergeConfig::default()
            })?;
            let mut partial_raw = String::new();
            bgzf::io::Reader::new(std::fs::File::open(&upd_partial)?)
                .read_to_string(&mut partial_raw)?;
            assert!(partial_raw.contains("Count=2,DeepVariant_version=\"1.9.0\",reference=\"GRCh38.fa\">"));
            assert!(partial_raw.contains("Count=1,DeepVariant_version=\"1.10.0\",reference=\"GRCh38.fa\">"));

            let mut recs = Vec::new();
            for res in reader.records() {
                let r = res?;
                recs.push(RecordBuf::try_from_variant_record(&header, &r)?);
            }
            assert_eq!(recs.len(), 3);
            // Site 1000: S2 masked -> "DD"
            let s2_sample = recs[0].samples().iter().nth(1).unwrap();
            let s2_rnc = s2_sample.get(&header, "RNC").and_then(|r| r.ok()).flatten();
            assert!(matches!(s2_rnc, Some(SampleVal::String(ref st)) if st == "DD"));
            // Site 2000: all 3 called -> RNC omitted
            for s in recs[1].samples().iter() {
                assert!(s.get(&header, "RNC").is_none());
            }
            // Site 3000: S1 & S2 omitted from Strategy 3 -> M/M ("MM") or similar missingness, AC_Het=1
            match recs[2].info().get("AC_Het") {
                Some(Some(InfoVal::Array(InfoArr::Integer(vals)))) => {
                    assert_eq!(vals.as_slice(), &[Some(1)]);
                }
                other => panic!("unexpected AC_Het={other:?}"),
            }
        }

        Ok(())
    }

    #[test]
    fn test_verbose_log_gate_throttles_large_batches_and_keeps_small_runs_full() {
        let t0 = Instant::now();
        let mut small = VerboseLogGate::new();
        assert!((0..10).all(|i| small.should_log_at(i, 10, (i + 1) as f64 * 10.0, t0)));

        let mut large = VerboseLogGate::new();
        assert!(large.should_log_at(0, 1000, 0.1, t0));
        assert!(!large.should_log_at(1, 1000, 0.2, t0 + std::time::Duration::from_secs(1)));
        assert!(!large.should_log_at(48, 1000, 4.9, t0 + std::time::Duration::from_secs(9)));
        assert!(large.should_log_at(49, 1000, 5.0, t0 + std::time::Duration::from_secs(9)));
        assert!(!large.should_log_at(50, 1000, 5.1, t0 + std::time::Duration::from_secs(11)));
        assert!(large.should_log_at(51, 1000, 5.2, t0 + std::time::Duration::from_secs(19)));
        assert!(large.should_log_at(999, 1000, 100.0, t0 + std::time::Duration::from_secs(20)));
    }

    #[test]
    fn test_dedicated_ingest_pool_sizing_and_nonblocking_global_pool() {
        use std::sync::{Arc, Barrier};

        assert_eq!(ingest_pool_thread_count(40, 200, true), 40);
        assert_eq!(ingest_pool_thread_count(40, 12, true), 12);
        assert_eq!(ingest_pool_thread_count(40, 0, true), 1);
        assert_eq!(ingest_pool_thread_count(40, 12, false), 40);
        assert_eq!(ingest_pool_thread_count(0, 12, false), 1);

        let pool = build_ingest_thread_pool(2).expect("ingest test pool");
        let thread_names: Vec<Option<String>> = pool.install(|| {
            (0..2)
                .into_par_iter()
                .with_max_len(1)
                .map(|_| std::thread::current().name().map(str::to_owned))
                .collect()
        });
        assert!(
            thread_names
                .iter()
                .all(|n| n.as_deref().is_some_and(|s| s.starts_with("globster-ing-"))),
            "unexpected thread names: {thread_names:?}"
        );

        // Park every thread in `ingest_pool` while running parallel work on the global Rayon pool.
        let parked_ready = Arc::new(Barrier::new(3));
        let release_ingest = Arc::new(Barrier::new(3));
        std::thread::scope(|s| {
            let pr = Arc::clone(&parked_ready);
            let ri = Arc::clone(&release_ingest);
            s.spawn(move || {
                pool.install(|| {
                    (0..2)
                        .into_par_iter()
                        .with_max_len(1)
                        .for_each(|_| {
                            pr.wait();
                            ri.wait();
                        });
                });
            });

            parked_ready.wait();
            let sum: usize = (0..64).into_par_iter().map(|i| i + 1).sum();
            assert_eq!(sum, (64 * 65) / 2);
            release_ingest.wait();
        });
    }

    #[test]
    fn test_reconcile_pvcf_provenance_misaligned_partial_and_unmatched() {
        use crate::index::SampleCallerProvenance;

        let mk_prov = |ver: &str| SampleCallerProvenance {
            entries: vec![(String::from("DeepVariant_version"), String::from(ver))],
        };
        let p1 = mk_prov("1.8.0");
        let p2 = mk_prov("1.9.0");
        let p3 = mk_prov("1.10.0");
        let p4 = mk_prov("1.11.0");
        let p5 = mk_prov("1.12.0");

        let count_map = |provs: &[SampleCallerProvenance]| {
            let mut m: HashMap<SampleCallerProvenance, usize> = HashMap::new();
            for p in provs {
                *m.entry(p.clone()).or_insert(0) += 1;
            }
            m
        };

        // 1. Misaligned partial Strategy 1: pvcf has [P1, P1, P2], supplied S0 (index 0) is P2.
        // Non-positional reconciliation deducts P2 once and preserves aggregate counts [P1: 2, P2: 1, P3: 1].
        let base_misaligned = vec![p1.clone(), p1.clone(), p2.clone()];
        let out_misaligned =
            reconcile_pvcf_provenance(&base_misaligned, &[Some(&p2), None, None], &[&p3]);
        assert_eq!(out_misaligned.len(), 4);
        let counts_misaligned = count_map(&out_misaligned);
        assert_eq!(counts_misaligned.get(&p1).copied().unwrap_or(0), 2);
        assert_eq!(counts_misaligned.get(&p2).copied().unwrap_or(0), 1);
        assert_eq!(counts_misaligned.get(&p3).copied().unwrap_or(0), 1);

        // 2. Unmatched supplied provenance (P4 not in [P1, P2, P3]): keeps P4 & P5 and fills
        // remaining 2 slots best-effort from pvcf_provenance while preserving total count (4).
        let base_distinct = vec![p1.clone(), p2.clone(), p3.clone()];
        let out_unmatched =
            reconcile_pvcf_provenance(&base_distinct, &[Some(&p4), None, None], &[&p5]);
        assert_eq!(out_unmatched.len(), 4);
        let counts_unmatched = count_map(&out_unmatched);
        assert_eq!(counts_unmatched.get(&p4).copied().unwrap_or(0), 1);
        assert_eq!(counts_unmatched.get(&p5).copied().unwrap_or(0), 1);
        assert_eq!(out_unmatched[1..3], [p1.clone(), p2.clone()]);

        // 3. Strategy 3 (no existing gVCFs) preserves base counts and appends new samples.
        let out_s3 = reconcile_pvcf_provenance(&base_misaligned, &[None, None, None], &[&p3]);
        assert_eq!(out_s3, vec![p1.clone(), p1.clone(), p2.clone(), p3.clone()]);

        // 4. Full Strategy 1 replaces all existing profiles cleanly.
        let out_full = reconcile_pvcf_provenance(
            &base_misaligned,
            &[Some(&p1), Some(&p2), Some(&p2)],
            &[&p3],
        );
        assert_eq!(out_full, vec![p1, p2.clone(), p2, p3]);
    }

    #[test]
    fn test_pvcf_update_memory_budget_splitting_and_parallel_parse_parity() -> Result<()> {
        use std::fmt::Write as _;

        const GIB: u64 = 1024 * 1024 * 1024;
        let dir = tempdir()?;
        let num_base_samples = 260usize;

        // Build a 260-sample base pVCF with 520 sites across 4 windows (400 kb), including a
        // spanning deletion crossing the 100_000/100_001 sub-region boundary and >512 records
        // to exercise multi-batch parallel BCF decoding.
        let mut vcf_buf = String::with_capacity(2 * 1024 * 1024);
        vcf_buf.push_str("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=400000>\n");
        vcf_buf.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for i in 0..num_base_samples {
            let _ = write!(vcf_buf, "\tB{i}");
        }
        vcf_buf.push('\n');

        let mut hom_ref_tail = String::with_capacity(num_base_samples * 18);
        for _ in 1..num_base_samples {
            hom_ref_tail.push_str("\t0/0:40:25:20:0,40,400");
        }
        let mut star_ref_tail = String::with_capacity(num_base_samples * 24);
        for _ in 1..num_base_samples {
            star_ref_tail.push_str("\t0/0:40:25:20:0,40,400,40,400,400");
        }

        // 518 regular biallelic SNPs across 1..=350_000 plus a boundary-spanning deletion
        // at 99_996..=100_005 and overlapping site at 100_001.
        let mut positions: Vec<u32> = (0..518).map(|i| 1_000 + i * 650).collect();
        positions.retain(|&p| p != 99_996 && p != 100_001);
        positions.push(99_996);
        positions.push(100_001);
        positions.sort_unstable();

        for pos in positions {
            if pos == 99_996 {
                let _ = write!(
                    vcf_buf,
                    "chr1\t99996\t.\tACGTACGTAC\tA\t65.0\tPASS\tAC=1;AN=520;AF=0.001923;NS=260;DP=6505;AQ=650\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15:0.5:650,0,620"
                );
                vcf_buf.push_str(&hom_ref_tail);
                vcf_buf.push('\n');
            } else if pos == 100_001 {
                let _ = write!(
                    vcf_buf,
                    "chr1\t100001\t.\tC\tT,*\t60.0\tPASS\tAC=1,1;AN=520;AF=0.001923,0.001923;NS=260;DP=6505;AQ=600,650\tGT:GQ:DP:AD:VAF:PL\t0/2:50:30:15,0,15:0,0.5:650,620,990,0,620,620"
                );
                vcf_buf.push_str(&star_ref_tail);
                vcf_buf.push('\n');
            } else {
                let _ = write!(
                    vcf_buf,
                    "chr1\t{pos}\t.\tA\tG\t50.0\tPASS\tAC=1;AN=520;AF=0.001923;NS=260;DP=6505;AQ=500\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15:0.5:500,0,480"
                );
                vcf_buf.push_str(&hom_ref_tail);
                vcf_buf.push('\n');
            }
        }

        let base_vcf_path = dir.path().join("base_260.vcf.gz");
        write_indexed_gvcf_from_str(&base_vcf_path, &vcf_buf)?;

        let new1_path = dir.path().join("NEW1.g.vcf.gz");
        let new1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=400000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNEW1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=100000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,50,500
chr1\t100001\t.\tC\tT,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:600,0,580,640,620,990
chr1\t100002\t.\tN\t<*>\t0\t.\tEND=249999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,50,500
chr1\t250000\t.\tT\tG,<*>\t75.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:55:36:0,36,0:1,0:750,110,0,800,130,990
chr1\t250001\t.\tN\t<*>\t0\t.\tEND=400000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,50,500
";
        write_indexed_gvcf_from_str(&new1_path, new1_vcf)?;

        let new2_path = dir.path().join("NEW2.g.vcf.gz");
        let new2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=400000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNEW2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=400000\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:22:0,45,450
";
        write_indexed_gvcf_from_str(&new2_path, new2_vcf)?;

        let read_vcf_text = |path: &std::path::Path| -> Result<String> {
            let mut r = bgzf::io::Reader::new(File::open(path)?);
            let mut txt = String::new();
            r.read_to_string(&mut txt)?;
            Ok(txt)
        };

        // 1. BGZF base pVCF: unsplit (1 macro-region) vs --memory-budget 512M (4 split sub-regions).
        let bgzf_unsplit = dir.path().join("bgzf_unsplit.vcf.gz");
        let bgzf_budget = dir.path().join("bgzf_budget.vcf.gz");
        let stats_unsplit = run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![new1_path.clone()],
            output_vcf: bgzf_unsplit.clone(),
            base_pvcf: Some(base_vcf_path.clone()),
            index_format: OutputIndexFormat::Tbi,
            macro_region_size: 400_000,
            window_size: 100_000,
            memory_budget_bytes: None,
            ..MergeConfig::default()
        })?;
        let stats_budget = run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![new1_path.clone()],
            output_vcf: bgzf_budget.clone(),
            base_pvcf: Some(base_vcf_path.clone()),
            index_format: OutputIndexFormat::Tbi,
            macro_region_size: 400_000,
            window_size: 100_000,
            memory_budget_bytes: Some(GIB / 2),
            ..MergeConfig::default()
        })?;
        assert_eq!(stats_unsplit.num_macro_regions, 1);
        assert_eq!(stats_budget.num_macro_regions, 4);
        assert_eq!(
            read_vcf_text(&bgzf_budget)?,
            read_vcf_text(&bgzf_unsplit)?
        );

        // 2. BCF base pVCF (>512 records -> multi-batch parallel BCF decode) + budget splitting.
        let base_bcf_path = dir.path().join("base_261.bcf");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![new1_path],
            output_vcf: base_bcf_path.clone(),
            base_pvcf: Some(base_vcf_path),
            index_format: OutputIndexFormat::Csi,
            macro_region_size: 400_000,
            window_size: 100_000,
            memory_budget_bytes: None,
            ..MergeConfig::default()
        })?;

        let bcf_unsplit = dir.path().join("bcf_unsplit.vcf.gz");
        let bcf_budget = dir.path().join("bcf_budget.vcf.gz");
        let stats_bcf_unsplit = run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![new2_path.clone()],
            output_vcf: bcf_unsplit.clone(),
            base_pvcf: Some(base_bcf_path.clone()),
            index_format: OutputIndexFormat::Tbi,
            macro_region_size: 400_000,
            window_size: 100_000,
            memory_budget_bytes: None,
            ..MergeConfig::default()
        })?;
        let stats_bcf_budget = run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![new2_path],
            output_vcf: bcf_budget.clone(),
            base_pvcf: Some(base_bcf_path),
            index_format: OutputIndexFormat::Tbi,
            macro_region_size: 400_000,
            window_size: 100_000,
            memory_budget_bytes: Some(GIB / 2),
            ..MergeConfig::default()
        })?;
        assert_eq!(stats_bcf_unsplit.num_macro_regions, 1);
        assert_eq!(stats_bcf_budget.num_macro_regions, 4);
        assert_eq!(read_vcf_text(&bcf_budget)?, read_vcf_text(&bcf_unsplit)?);

        Ok(())
    }

    #[test]
    fn test_reject_regular_vcf_stream_and_indexed_with_context() -> Result<()> {
        let dir = tempdir()?;
        let gvcf_path = dir.path().join("GOOD.g.vcf.gz");
        let vcf_path = dir.path().join("BAD_VCF.vcf.gz");
        let out_path = dir.path().join("out.vcf.gz");

        write_indexed_gvcf_from_str(
            &gvcf_path,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tGOOD
chr1\t1\t.\tA\t<*>\t0\t.\tEND=10000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
",
        )?;
        write_indexed_gvcf_from_str(
            &vcf_path,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tBAD_VCF
chr1\t500\t.\tA\tG\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15:0.5:550,0,520
",
        )?;

        for mode in [IoMode::Stream, IoMode::Indexed] {
            let err = run_merge_pipeline(&MergeConfig {
                input_gvcfs: vec![gvcf_path.clone(), vcf_path.clone()],
                output_vcf: out_path.clone(),
                io_config: IoConfig {
                    mode,
                    ..IoConfig::default()
                },
                ..MergeConfig::default()
            })
            .unwrap_err();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("BAD_VCF")
                    && msg.contains(vcf_path.to_str().unwrap())
                    && msg.contains("--allow-vcf"),
                "mode={mode:?} unexpected error chain: {msg}"
            );
        }

        let base_out = dir.path().join("good_base.vcf.gz");
        let base_store = dir.path().join("good_base.glst");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![gvcf_path],
            output_vcf: base_out.clone(),
            write_store: Some(base_store.clone()),
            ..MergeConfig::default()
        })?;
        for (label, cfg) in [
            (
                "store",
                MergeConfig {
                    input_gvcfs: vec![vcf_path.clone()],
                    input_store: Some(base_store),
                    output_vcf: dir.path().join("out_store_reject.vcf.gz"),
                    ..MergeConfig::default()
                },
            ),
            (
                "pvcf",
                MergeConfig {
                    input_gvcfs: vec![vcf_path.clone()],
                    base_pvcf: Some(base_out),
                    output_vcf: dir.path().join("out_pvcf_reject.vcf.gz"),
                    ..MergeConfig::default()
                },
            ),
        ] {
            let err = run_merge_pipeline(&cfg).unwrap_err();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("BAD_VCF")
                    && msg.contains(vcf_path.to_str().unwrap())
                    && msg.contains("--allow-vcf"),
                "pipeline={label} unexpected error chain: {msg}"
            );
        }
        Ok(())
    }

    #[test]
    fn test_allow_vcf_merge_preserves_pl_and_warns() -> Result<()> {
        let dir = tempdir()?;
        let vcf1_path = dir.path().join("VCF1.vcf.gz");
        let vcf2_path = dir.path().join("VCF2.vcf.gz");
        let out_path = dir.path().join("merged_allow_vcf.vcf.gz");

        // VCF1 has only variant records (no RefBlocks / ALT=.)
        write_indexed_gvcf_from_str(
            &vcf1_path,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tVCF1
chr1\t500\t.\tA\tG\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15:0.5:550,0,520
",
        )?;
        // VCF2 has ALT=. monomorphic reference coverage at 500 and a variant at 600
        write_indexed_gvcf_from_str(
            &vcf2_path,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tVCF2
chr1\t500\t.\tA\t.\t0\tPASS\t.\tGT:GQ:DP\t0/0:40:25
chr1\t600\t.\tC\tT\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:55:28:0,28:1:800,80,0
",
        )?;

        let stats = run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![vcf1_path, vcf2_path],
            output_vcf: out_path.clone(),
            allow_vcf: true,
            macro_region_size: 10_000,
            window_size: 10_000,
            ..MergeConfig::default()
        })?;
        assert_eq!(stats.input_warnings.variant_only_samples, 1);
        assert_eq!(
            stats.input_warnings.variant_only_example.as_deref(),
            Some("VCF1")
        );

        let mut out_text = String::new();
        bgzf::io::Reader::new(File::open(&out_path)?).read_to_string(&mut out_text)?;
        let data_lines: Vec<&str> = out_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(data_lines.len(), 2);

        // Site 500: VCF1 retains diploid biallelic PL 550,0,520; VCF2 has 0/0 from ALT=.
        let f500: Vec<&str> = data_lines[0].split('\t').collect();
        assert!(f500[9].starts_with("0/1:48:30:.:15,15:0.5:550,0,520:"), "{}", f500[9]);
        assert!(f500[10].starts_with("0/0:40:25:25:.:.:0,40,400:"), "{}", f500[10]);

        // Site 600: VCF1 lacks reference block -> ./.; VCF2 is 1/1 with intact PL 800,80,0
        let f600: Vec<&str> = data_lines[1].split('\t').collect();
        assert!(f600[9].starts_with("./.:"), "{}", f600[9]);
        assert!(f600[10].starts_with("1/1:55:28:.:0,28:1:800,80,0:"), "{}", f600[10]);

        Ok(())
    }

    #[test]
    fn test_zero_ref_blocks_warns_without_failing() -> Result<()> {
        let dir = tempdir()?;
        let stripped_path = dir.path().join("STRIPPED.g.vcf.gz");
        let full_path = dir.path().join("FULL.g.vcf.gz");
        let out_path = dir.path().join("out_stripped.vcf.gz");

        write_indexed_gvcf_from_str(
            &stripped_path,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSTRIPPED
chr1\t500\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:550,0,520,600,580,990
",
        )?;
        write_indexed_gvcf_from_str(
            &full_path,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFULL
chr1\t1\t.\tA\t<*>\t0\t.\tEND=10000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
",
        )?;

        let stats = run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![stripped_path.clone(), full_path.clone()],
            output_vcf: out_path,
            ..MergeConfig::default()
        })?;
        assert_eq!(stats.input_warnings.variant_only_samples, 1);
        assert_eq!(
            stats.input_warnings.variant_only_example.as_deref(),
            Some("STRIPPED")
        );

        let full_base = dir.path().join("full_base.vcf.gz");
        let full_store = dir.path().join("full_base.glst");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![full_path],
            output_vcf: full_base.clone(),
            write_store: Some(full_store.clone()),
            ..MergeConfig::default()
        })?;
        for (label, cfg) in [
            (
                "store",
                MergeConfig {
                    input_gvcfs: vec![stripped_path.clone()],
                    input_store: Some(full_store),
                    output_vcf: dir.path().join("out_store_stripped.vcf.gz"),
                    ..MergeConfig::default()
                },
            ),
            (
                "pvcf",
                MergeConfig {
                    input_gvcfs: vec![stripped_path],
                    base_pvcf: Some(full_base),
                    output_vcf: dir.path().join("out_pvcf_stripped.vcf.gz"),
                    ..MergeConfig::default()
                },
            ),
        ] {
            let s = run_merge_pipeline(&cfg)?;
            assert_eq!(
                s.input_warnings.variant_only_samples, 1,
                "pipeline={label} expected variant_only_samples=1"
            );
            assert_eq!(
                s.input_warnings.variant_only_example.as_deref(),
                Some("STRIPPED"),
                "pipeline={label} expected example=STRIPPED"
            );
        }
        Ok(())
    }

    #[test]
    fn test_pvcf_strategy1_does_not_false_warn_on_sparse_existing_gvcf() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");
        let base_out = dir.path().join("base.vcf.gz");
        let upd_out = dir.path().join("updated.vcf.gz");

        write_indexed_gvcf_from_str(
            &s1_path,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tA\t<*>\t0\t.\tEND=499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t500\t.\tA\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:550,0,520,600,580,990
chr1\t501\t.\tA\t<*>\t0\t.\tEND=10000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
",
        )?;
        write_indexed_gvcf_from_str(
            &s2_path,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tA\t<*>\t0\t.\tEND=499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t500\t.\tA\tT,<*>\t52.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:32:16,16,0:0.5,0:560,0,530,610,590,990
chr1\t501\t.\tA\t<*>\t0\t.\tEND=10000\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
",
        )?;

        run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![s1_path.clone()],
            output_vcf: base_out.clone(),
            ..MergeConfig::default()
        })?;
        let stats = run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![s1_path, s2_path],
            base_pvcf: Some(base_out),
            output_vcf: upd_out,
            ..MergeConfig::default()
        })?;
        assert_eq!(stats.input_warnings.variant_only_samples, 0);
        assert_eq!(stats.input_warnings.variant_only_example, None);
        Ok(())
    }

    #[test]
    fn test_target_regions_sorted_and_streamed_via_ring_across_all_pipelines() -> Result<()> {
        let dir = tempdir()?;
        let (s1, s2, s3) = (
            dir.path().join("S1.g.vcf.gz"),
            dir.path().join("S2.g.vcf.gz"),
            dir.path().join("S3.g.vcf.gz"),
        );
        let pad_chr2 = |start: u32, end: u32, seed: u32| -> String {
            let mut buf = String::new();
            let bases = ['A', 'C', 'G', 'T'];
            for pos in start..=end {
                let h = pos.wrapping_mul(2_654_435_761).wrapping_add(seed);
                let b = bases[(h as usize) & 3];
                let dp = 15 + ((h >> 4) % 45);
                let gq = 20 + ((h >> 10) % 40);
                let mdp = 5 + ((h >> 16) % dp.max(1));
                let pl1 = (h >> 20) % 120;
                let pl2 = 200 + ((h >> 24) % 700);
                buf.push_str(&format!(
                    "chr2\t{pos}\t.\t{b}\t<*>\t0\t.\tEND={pos}\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:{gq}:{mdp}:0,{pl1},{pl2}\n"
                ));
            }
            buf
        };
        let s1_vcf = format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=65536>
##contig=<ID=chr2,length=32768>
##contig=<ID=chr3,length=32768>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=4999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t5000\t.\tG\tA,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:32:16,16,0:0.5,0:600,0,560,630,590,990
chr1\t5001\t.\tT\t<*>\t0\t.\tEND=20499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t20500\t.\tA\tG,<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:52:34:17,17,0:0.5,0:650,0,610,680,640,990
chr1\t20501\t.\tC\t<*>\t0\t.\tEND=32766\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t32767\t.\tACGTA\tA,<*>\t72.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:720,0,680,750,710,990
chr1\t32772\t.\tG\t<*>\t0\t.\tEND=65536\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
//BGZF_FLUSH
{}chr2\t10000\t.\tC\tT,<*>\t58.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:32:16,16,0:0.5,0:580,0,540,610,570,990
chr2\t10001\t.\tA\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
chr3\t1\t.\tN\t<*>\t0\t.\tEND=9999\tGT:DP:GQ:MIN_DP:PL\t0/0:32:50:28:0,60,600
chr3\t10000\t.\tG\tA,<*>\t62.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:620,0,580,650,610,990
chr3\t10001\t.\tT\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
",
            pad_chr2(1, 8000, 11)
        );
        let s3_vcf = format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=65536>
##contig=<ID=chr2,length=32768>
##contig=<ID=chr3,length=32768>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr1\t1\t.\tN\t<*>\t0\t.\tEND=65536\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:30:0,65,650
{}chr2\t8001\t.\tN\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:35:50:30:0,70,700
chr3\t1\t.\tN\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:35:50:30:0,70,700
",
            pad_chr2(1, 8000, 97)
        );
        write_indexed_gvcf_from_str(&s1, &s1_vcf)?;
        write_indexed_gvcf_from_str(
            &s2,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=65536>
##contig=<ID=chr2,length=32768>
##contig=<ID=chr3,length=32768>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1\t.\tN\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t32769\t.\tT\tC,<*>\t90.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:40:0,40,0:1,0:900,120,0,900,120,900
chr1\t32770\t.\tA\t<*>\t0\t.\tEND=65536\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:30:0,65,650
chr3\t1\t.\tN\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
",
        )?;
        write_indexed_gvcf_from_str(&s3, &s3_vcf)?;

        let all = vec![s1.clone(), s2.clone(), s3.clone()];
        let idx_io = IoConfig {
            mode: IoMode::Indexed,
            read_buffer_kb: Some(4),
            read_ahead_blocks: Some(0),
            ..IoConfig::default()
        };
        let st_io = IoConfig {
            mode: IoMode::Auto,
            read_buffer_kb: Some(4),
            read_ahead_blocks: Some(2),
            ..IoConfig::default()
        };
        let read_vcf = |p: &Path| -> Result<Vec<u8>> {
            let mut r = bgzf::io::Reader::new(File::open(p)?);
            let mut out = Vec::new();
            r.read_to_end(&mut out)?;
            Ok(out)
        };
        let parse_t = |spec: &str| -> Result<TargetRegions> {
            let mut t = TargetRegions::new();
            t.add_region_str(spec)?;
            Ok(t)
        };

        // Ensure chr2 padding is large enough to force >1 disjoint span on chr1+chr3 at 4 KiB buffer.
        let gap_targets = parse_t("chr3:1-30000,chr1:20000-40000")?;
        let meta = load_cohort_metadata_full(&all, true, false)?;
        let gap_regions = plan_macro_regions_with_targets(
            &meta.active_contigs(),
            32_768,
            16_384,
            Some(&gap_targets),
        );
        let planned_spans = plan_sample_stream_spans(&meta.samples, &gap_regions, 4096)?;
        assert!(
            planned_spans[0].len() >= 2,
            "expected multi-span jump across padded chr2, got {:?}",
            planned_spans[0]
        );

        let bb_targets = parse_t("chr1:1-10000,chr1:32769-40000,chr3:1-30000")?;
        let bb_regions = plan_macro_regions_with_targets(
            &meta.active_contigs(),
            65_536,
            16_384,
            Some(&bb_targets),
        );
        let bb_spans = plan_sample_stream_spans(&meta.samples, &bb_regions, 4096)?;
        assert!(
            bb_spans[0].len() >= 2,
            "expected multi-span jump for block_boundary_coalesce, got {:?}",
            bb_spans[0]
        );
        let (_, bb_first_end_upos): (u64, u16) = bb_spans[0][0].end_vpos.into();
        assert_eq!(
            bb_first_end_upos, 0,
            "expected flushed end_upos == 0 on first coalesced span, got {:?}",
            bb_spans[0][0]
        );

        for (label, spec) in [
            ("chr2", "chr2"),
            ("reordered_gap", "chr3:1-30000,chr1:20000-40000"),
            ("reordered_intra", "chr1:32769-40000,chr1:1-10000"),
            (
                "block_boundary_coalesce",
                "chr1:1-10000,chr1:32769-40000,chr3:1-30000",
            ),
        ] {
            let targets = parse_t(spec)?;
            let idx_out = dir.path().join(format!("{label}_idx.vcf.gz"));
            let st_out = dir.path().join(format!("{label}_st.vcf.gz"));
            run_merge_pipeline(&MergeConfig {
                input_gvcfs: all.clone(),
                output_vcf: idx_out.clone(),
                target_regions: Some(targets.clone()),
                macro_region_size: 65_536,
                window_size: 16_384,
                io_config: idx_io,
                ..MergeConfig::default()
            })?;
            let st_stats = run_merge_pipeline(&MergeConfig {
                input_gvcfs: all.clone(),
                output_vcf: st_out.clone(),
                target_regions: Some(targets),
                macro_region_size: 65_536,
                window_size: 16_384,
                io_config: st_io,
                ..MergeConfig::default()
            })?;
            let st_bytes = read_vcf(&st_out)?;
            assert_eq!(st_bytes, read_vcf(&idx_out)?, "case={label}");
            if label == "block_boundary_coalesce" {
                let st_text = std::str::from_utf8(&st_bytes)?;
                assert!(
                    st_text.contains("chr3\t10000\t"),
                    "expected chr3:10000 in block_boundary_coalesce output"
                );
            }
            assert!(st_stats.total_pread_calls > 0, "case={label}");
        }

        // Verify --store and --pvcf incoming gVCF streaming parity on reordered disjoint targets.
        let base_store = dir.path().join("base.glst");
        let base_pvcf = dir.path().join("base.vcf.gz");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![s1],
            output_vcf: base_pvcf.clone(),
            write_store: Some(base_store.clone()),
            macro_region_size: 32_768,
            window_size: 16_384,
            ..MergeConfig::default()
        })?;
        for (label, input_store, base_pvcf_opt) in [
            ("store", Some(base_store), None),
            ("pvcf", None, Some(base_pvcf)),
        ] {
            let idx_out = dir.path().join(format!("{label}_idx.vcf.gz"));
            let st_out = dir.path().join(format!("{label}_st.vcf.gz"));
            for (out, io_config) in [(&idx_out, idx_io), (&st_out, st_io)] {
                run_merge_pipeline(&MergeConfig {
                    input_gvcfs: vec![s2.clone(), s3.clone()],
                    input_store: input_store.clone(),
                    base_pvcf: base_pvcf_opt.clone(),
                    output_vcf: out.clone(),
                    target_regions: Some(gap_targets.clone()),
                    macro_region_size: 32_768,
                    window_size: 16_384,
                    io_config,
                    ..MergeConfig::default()
                })?;
            }
            assert_eq!(read_vcf(&st_out)?, read_vcf(&idx_out)?, "pipeline={label}");
        }
        Ok(())
    }

    #[test]
    fn test_target_scoped_monotonicity_streams_despite_shuffled_untargeted_decoys() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let (s1, s2) = (dir.path().join("S1.g.vcf.gz"), dir.path().join("S2.g.vcf.gz"));
        write_indexed_gvcf_from_str(
            &s1,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=32768>
##contig=<ID=chr2,length=32768>
##contig=<ID=chrDecoyA,length=16384>
##contig=<ID=chrDecoyB,length=16384>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1\t.\tN\t<*>\t0\t.\tEND=4999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t5000\t.\tG\tA,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:32:16,16,0:0.5,0:600,0,560,630,590,990
chr1\t5001\t.\tT\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr2\t1\t.\tN\t<*>\t0\t.\tEND=9999\tGT:DP:GQ:MIN_DP:PL\t0/0:32:50:28:0,60,600
chr2\t10000\t.\tC\tT,<*>\t62.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:620,0,580,650,610,990
chr2\t10001\t.\tA\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:28:45:24:0,45,450
chrDecoyA\t1\t.\tN\t<*>\t0\t.\tEND=16384\tGT:DP:GQ:MIN_DP:PL\t0/0:20:40:15:0,40,400
chrDecoyB\t1\t.\tN\t<*>\t0\t.\tEND=16384\tGT:DP:GQ:MIN_DP:PL\t0/0:20:40:15:0,40,400
",
        )?;
        write_indexed_gvcf_from_str(
            &s2,
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=32768>
##contig=<ID=chr2,length=32768>
##contig=<ID=chrDecoyA,length=16384>
##contig=<ID=chrDecoyB,length=16384>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chrDecoyB\t1\t.\tN\t<*>\t0\t.\tEND=16384\tGT:DP:GQ:MIN_DP:PL\t0/0:20:40:15:0,40,400
chr1\t1\t.\tN\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chrDecoyA\t1\t.\tN\t<*>\t0\t.\tEND=16384\tGT:DP:GQ:MIN_DP:PL\t0/0:20:40:15:0,40,400
chr2\t1\t.\tN\t<*>\t0\t.\tEND=9999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr2\t10000\t.\tC\tT,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:55:35:0,35,0:1,0:700,105,0,700,105,700
chr2\t10001\t.\tA\t<*>\t0\t.\tEND=32768\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
",
        )?;

        let all = vec![s1, s2];
        let meta = load_cohort_metadata_full(&all, true, false)?;
        let parse_t = |spec: &str| -> Result<TargetRegions> {
            let mut t = TargetRegions::new();
            t.add_region_str(spec)?;
            Ok(t)
        };
        let t_chr2 = parse_t("chr2")?;
        let t_chr12 = parse_t("chr1,chr2")?;

        assert!(!meta.is_monotonically_ordered());
        assert!(meta.is_monotonically_ordered_for_targets(Some(&t_chr2)));
        assert!(meta.is_monotonically_ordered_for_targets(Some(&t_chr12)));

        let mut reversed_contigs = meta.contigs.clone();
        reversed_contigs.swap(0, 1);
        assert!(!samples_are_monotonically_ordered(
            &meta.samples,
            &reversed_contigs,
            Some(&t_chr12)
        ));

        let idx_io = IoConfig {
            mode: IoMode::Indexed,
            read_buffer_kb: Some(4),
            read_ahead_blocks: Some(0),
            ..IoConfig::default()
        };
        let st_io = IoConfig {
            mode: IoMode::Stream,
            read_buffer_kb: Some(4),
            read_ahead_blocks: Some(2),
            ..IoConfig::default()
        };
        let read_vcf = |p: &Path| -> Result<Vec<u8>> {
            let mut r = bgzf::io::Reader::new(File::open(p)?);
            let mut out = Vec::new();
            r.read_to_end(&mut out)?;
            Ok(out)
        };

        for (label, targets) in [("chr2", &t_chr2), ("chr1_chr2", &t_chr12)] {
            let idx_out = dir.path().join(format!("{label}_idx.vcf.gz"));
            let st_out = dir.path().join(format!("{label}_st.vcf.gz"));
            run_merge_pipeline(&MergeConfig {
                input_gvcfs: all.clone(),
                output_vcf: idx_out.clone(),
                target_regions: Some(targets.clone()),
                macro_region_size: 32_768,
                window_size: 16_384,
                io_config: idx_io,
                ..MergeConfig::default()
            })?;
            let st_stats = run_merge_pipeline(&MergeConfig {
                input_gvcfs: all.clone(),
                output_vcf: st_out.clone(),
                target_regions: Some(targets.clone()),
                macro_region_size: 32_768,
                window_size: 16_384,
                io_config: st_io,
                ..MergeConfig::default()
            })?;
            let st_bytes = read_vcf(&st_out)?;
            assert_eq!(st_bytes, read_vcf(&idx_out)?, "case={label}");
            let st_text = std::str::from_utf8(&st_bytes)?;
            assert!(
                st_text.contains("chr2\t10000\t"),
                "expected chr2:10000 in case={label} output"
            );
            assert!(st_stats.total_pread_calls > 0, "case={label}");
        }
        Ok(())
    }

    #[test]
    fn test_query_chunks_prunes_post_target_parent_bin_chunks_and_caps_coalesce_gap() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let (s1, s2) = (dir.path().join("S1.g.vcf.gz"), dir.path().join("S2.g.vcf.gz"));
        let make_gvcf = |sample_name: &str, seed: u32, variant_64m: bool| -> String {
            let mut buf = String::with_capacity(2_200_000);
            buf.push_str(&format!(
                "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=70000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}
chr1\t1\t.\tN\t<*>\t0\t.\tEND=4999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t5000\t.\tG\tA,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:32:16,16,0:0.5,0:600,0,560,630,590,990
chr1\t5001\t.\tT\t<*>\t0\t.\tEND=16384\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
//BGZF_FLUSH
"
            ));
            let bases = ['A', 'C', 'G', 'T'];
            // 28,000 padded single-bp ref blocks (> 300 KiB compressed > 256 KiB cap, < 4 MiB buf_cap)
            // spanning two 16 KiB leaf bins (16385..=32768 and 32769..=44384) > 64 KiB each so they
            // are not folded into parent bins starting at <= 16384.
            for pos in 16_385u32..=44_384u32 {
                let h = pos.wrapping_mul(2_654_435_761).wrapping_add(seed);
                let b = bases[(h as usize) & 3];
                let dp = 15 + ((h >> 4) % 45);
                let gq = 20 + ((h >> 10) % 40);
                let mdp = 5 + ((h >> 16) % dp.max(1));
                let pl1 = (h >> 20) % 120;
                let pl2 = 200 + ((h >> 24) % 700);
                buf.push_str(&format!(
                    "chr1\t{pos}\t.\t{b}\t<*>\t0\t.\tEND={pos}\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:{gq}:{mdp}:0,{pl1},{pl2}\n"
                ));
            }
            // Boundary-straddling ref blocks crossing 1 MiB, 8 MiB, and 64 MiB (root bin 0) boundaries.
            buf.push_str(
                "\
chr1\t1048570\t.\tA\t<*>\t0\t.\tEND=1048580\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t8388600\t.\tC\t<*>\t0\t.\tEND=8388620\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
",
            );
            if variant_64m {
                buf.push_str(
                    "\
chr1\t67108860\t.\tACGTACGTAA\tA,<*>\t72.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:30:15,15,0:0.5,0:720,0,680,750,710,990
chr1\t67108870\t.\tG\t<*>\t0\t.\tEND=67108880\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
",
                );
            } else {
                buf.push_str(
                    "chr1\t67108860\t.\tA\t<*>\t0\t.\tEND=67108870\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600\n",
                );
            }
            buf
        };
        write_indexed_gvcf_from_str(&s1, &make_gvcf("S1", 11, true))?;
        write_indexed_gvcf_from_str(&s2, &make_gvcf("S2", 97, false))?;

        let all = vec![s1, s2];
        let meta = load_cohort_metadata_full(&all, true, false)?;
        let chunks = meta.samples[0].index.query_chunks("chr1", 1, 16_384)?;
        assert_eq!(
            chunks.len(),
            1,
            "expected post-target parent-bin chunks pruned to 1 chunk, got {:?}",
            chunks
        );
        let (end_cpos, _): (u64, u16) = chunks[0].end().into();
        assert!(
            end_cpos < 32 * 1024,
            "expected pruned chunk end < 32 KiB, got {end_cpos}"
        );

        let idx_io = IoConfig {
            mode: IoMode::Indexed,
            read_buffer_kb: Some(4096),
            read_ahead_blocks: Some(0),
            ..IoConfig::default()
        };
        let st_io = IoConfig {
            mode: IoMode::Auto,
            read_buffer_kb: Some(4096),
            read_ahead_blocks: Some(1),
            ..IoConfig::default()
        };
        let read_vcf = |p: &Path| -> Result<Vec<u8>> {
            let mut r = bgzf::io::Reader::new(File::open(p)?);
            let mut out = Vec::new();
            r.read_to_end(&mut out)?;
            Ok(out)
        };
        let parse_t = |spec: &str| -> Result<TargetRegions> {
            let mut t = TargetRegions::new();
            t.add_region_str(spec)?;
            Ok(t)
        };

        // 1. Single-slice query: 1 seek per sample and < 64 KiB read across both samples.
        let t_single = parse_t("chr1:1-10000")?;
        let s_idx_out = dir.path().join("single_idx.vcf.gz");
        let s_st_out = dir.path().join("single_st.vcf.gz");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: all.clone(),
            output_vcf: s_idx_out.clone(),
            target_regions: Some(t_single.clone()),
            macro_region_size: 131_072,
            window_size: 16_384,
            io_config: idx_io,
            ..MergeConfig::default()
        })?;
        let s_st_stats = run_merge_pipeline(&MergeConfig {
            input_gvcfs: all.clone(),
            output_vcf: s_st_out.clone(),
            target_regions: Some(t_single),
            macro_region_size: 131_072,
            window_size: 16_384,
            io_config: st_io,
            ..MergeConfig::default()
        })?;
        assert_eq!(read_vcf(&s_st_out)?, read_vcf(&s_idx_out)?);
        assert_eq!(
            s_st_stats.total_seeks, 0,
            "expected 0 seeks (single span starting at byte 0 per sample, no phantom post-target seeks), got {}",
            s_st_stats.total_seeks
        );
        assert!(
            s_st_stats.total_pread_bytes < 64 * 1024,
            "expected < 64 KiB total pread_bytes, got {}",
            s_st_stats.total_pread_bytes
        );

        // 2. Two-slice query under 4 MiB read buffer: > 256 KiB compressed gap stays disjoint.
        let t_two = parse_t("chr1:1-10000,chr1:67108860-67108870")?;
        let m_regions = plan_macro_regions_with_targets(
            &meta.active_contigs(),
            131_072,
            16_384,
            Some(&t_two),
        );
        let m_spans = plan_sample_stream_spans(&meta.samples, &m_regions, 256 * 1024)?;
        assert_eq!(
            m_spans[0].len(),
            2,
            "expected 2 disjoint spans under 256 KiB coalesce cap, got {:?}",
            m_spans[0]
        );
        let m_idx_out = dir.path().join("two_idx.vcf.gz");
        let m_st_out = dir.path().join("two_st.vcf.gz");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: all.clone(),
            output_vcf: m_idx_out.clone(),
            target_regions: Some(t_two.clone()),
            macro_region_size: 131_072,
            window_size: 16_384,
            io_config: idx_io,
            ..MergeConfig::default()
        })?;
        let m_st_stats = run_merge_pipeline(&MergeConfig {
            input_gvcfs: all,
            output_vcf: m_st_out.clone(),
            target_regions: Some(t_two),
            macro_region_size: 131_072,
            window_size: 16_384,
            io_config: st_io,
            ..MergeConfig::default()
        })?;
        let m_st_bytes = read_vcf(&m_st_out)?;
        assert_eq!(m_st_bytes, read_vcf(&m_idx_out)?);
        let m_st_text = std::str::from_utf8(&m_st_bytes)?;
        assert!(m_st_text.contains("chr1\t5000\t"));
        assert!(m_st_text.contains("chr1\t67108860\t"));
        assert_eq!(
            m_st_stats.total_seeks, 2,
            "expected 2 seeks (1 inter-span jump per sample starting at byte 0 under 256 KiB coalesce cap), got {}",
            m_st_stats.total_seeks
        );
        Ok(())
    }
}
