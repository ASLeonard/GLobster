use std::cell::RefCell;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, VecDeque};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::marker::PhantomData;
#[cfg(unix)]
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::JoinHandle;
use std::time::Instant;

use anyhow::{Context, Result, anyhow, bail};
use noodles::bgzf::VirtualPosition;
use noodles::core::Position;
use noodles::core::region::Interval;
use noodles::csi::{self, BinningIndex, binning_index::index::reference_sequence::bin::Chunk};
use noodles::tabix;
use rayon::prelude::*;

use crate::parser::{
    FastStreamParse, ParsedGvcfRecord, RefFormatSchema, RegionWindowPacker, SampleParserState,
    StreamRecord, find_byte, parse_fast_after_chrom_eol, parse_gvcf_line_after_chrom_with_options,
    parse_record_after_chrom_eol, parse_slow_after_pos_eol,
};
use crate::schema::{PackedWindowBuffer, RefBlock, VariantRecord};

/// Per-task / per-batch I/O telemetry counters for `pread` and `seek` diagnostics.
#[derive(Debug, Default, Clone, Copy)]
pub struct IoCounters {
    pub pread_calls: u64,
    pub pread_bytes: u64,
    pub pread_ns: u64,
    pub wait_ns: u64,
    pub io_stall_ns: u64,
    pub seeks: u64,
}

impl IoCounters {
    #[inline]
    pub fn add_assign(&mut self, other: IoCounters) {
        self.pread_calls += other.pread_calls;
        self.pread_bytes += other.pread_bytes;
        self.pread_ns += other.pread_ns;
        self.wait_ns += other.wait_ns;
        self.io_stall_ns += other.io_stall_ns;
        self.seeks += other.seeks;
    }
}

/// In-memory representation of a sample's `.tbi` or `.csi` index.
/// Keeping the index in memory (~50-100 KB per sample) avoids opening index file descriptors
/// during parallel macro-region sweeps, while `MetadataOnly` discards the bins after startup
/// when running in sequential streaming mode.
#[derive(Debug, Clone)]
pub enum LoadedIndex {
    Tabix(tabix::Index),
    Csi(csi::Index),
    MetadataOnly {
        all_contigs: Vec<String>,
        active_contigs: Vec<String>,
    },
}

#[inline]
fn drop_entire_file_page_cache(path: &Path) {
    #[cfg(target_os = "linux")]
    if let Ok(f) = File::open(path) {
        fadvise_dontneed_to_eof(&f, 0);
    }
    #[cfg(not(target_os = "linux"))]
    {
        let _ = path;
    }
}

impl LoadedIndex {
    /// Automatically detects and loads `<vcf_path>.tbi` or `<vcf_path>.csi`.
    pub fn load_for_vcf(vcf_path: &Path) -> Result<Self> {
        let mut tbi_os = vcf_path.as_os_str().to_os_string();
        tbi_os.push(".tbi");
        let tbi_path = PathBuf::from(tbi_os);
        if tbi_path.exists() {
            let idx = tabix::fs::read(&tbi_path)
                .with_context(|| format!("failed to open/read tabix index {}", tbi_path.display()))?;
            drop_entire_file_page_cache(&tbi_path);
            return Ok(LoadedIndex::Tabix(idx));
        }

        let mut csi_os = vcf_path.as_os_str().to_os_string();
        csi_os.push(".csi");
        let csi_path = PathBuf::from(csi_os);
        if csi_path.exists() {
            let idx = csi::fs::read(&csi_path)
                .with_context(|| format!("failed to open/read CSI index {}", csi_path.display()))?;
            drop_entire_file_page_cache(&csi_path);
            return Ok(LoadedIndex::Csi(idx));
        }

        bail!(
            "missing required .tbi or .csi index for input gVCF: {} (looked for {} and {})",
            vcf_path.display(),
            tbi_path.display(),
            csi_path.display()
        )
    }

    /// Reads `<vcf_path>.tbi`/`.csi` via noodles to inspect contig names and non-empty bins,
    /// then drops the heavy bin/chunk tables immediately for low-memory sequential streaming.
    pub fn load_metadata_only(vcf_path: &Path) -> Result<Self> {
        let idx = Self::load_for_vcf(vcf_path)?;
        let all_contigs = idx.reference_sequence_names();
        let active_contigs = idx.active_contig_names();
        Ok(LoadedIndex::MetadataOnly {
            all_contigs,
            active_contigs,
        })
    }

    /// Drops in-memory Tabix/CSI bin tables after startup stream-bound planning while
    /// retaining reference sequence names and active contig names.
    pub fn strip_to_metadata_only(&mut self) {
        if matches!(self, LoadedIndex::MetadataOnly { .. }) {
            return;
        }
        *self = LoadedIndex::MetadataOnly {
            all_contigs: self.reference_sequence_names(),
            active_contigs: self.active_contig_names(),
        };
    }

    /// Returns the ordered list of reference sequence names stored in this index header, if present.
    pub fn reference_sequence_names(&self) -> Vec<String> {
        let header = match self {
            LoadedIndex::Tabix(idx) => idx.header(),
            LoadedIndex::Csi(idx) => idx.header(),
            LoadedIndex::MetadataOnly { all_contigs, .. } => return all_contigs.clone(),
        };
        match header {
            Some(h) => h
                .reference_sequence_names()
                .iter()
                .map(|b| String::from_utf8_lossy(b.as_ref()).into_owned())
                .collect(),
            None => Vec::new(),
        }
    }

    /// Returns contig names in index order that have at least one non-empty bin.
    pub fn active_contig_names(&self) -> Vec<String> {
        match self {
            LoadedIndex::MetadataOnly { active_contigs, .. } => active_contigs.clone(),
            LoadedIndex::Tabix(idx) => idx
                .header()
                .map(|h| {
                    h.reference_sequence_names()
                        .iter()
                        .enumerate()
                        .filter(|&(ref_seq_id, _)| {
                            idx.reference_sequences()
                                .get(ref_seq_id)
                                .is_some_and(|rs| !rs.bins().is_empty())
                        })
                        .map(|(_, b)| String::from_utf8_lossy(b.as_ref()).into_owned())
                        .collect()
                })
                .unwrap_or_default(),
            LoadedIndex::Csi(idx) => idx
                .header()
                .map(|h| {
                    h.reference_sequence_names()
                        .iter()
                        .enumerate()
                        .filter(|&(ref_seq_id, _)| {
                            idx.reference_sequences()
                                .get(ref_seq_id)
                                .is_some_and(|rs| !rs.bins().is_empty())
                        })
                        .map(|(_, b)| String::from_utf8_lossy(b.as_ref()).into_owned())
                        .collect()
                })
                .unwrap_or_default(),
        }
    }

    /// Returns true if this index contains at least one non-empty bin for `contig_name`.
    pub fn has_contig_data(&self, contig_name: &str) -> bool {
        if let LoadedIndex::MetadataOnly { active_contigs, .. } = self {
            return active_contigs.iter().any(|c| c == contig_name);
        }
        let header = match self {
            LoadedIndex::Tabix(idx) => idx.header(),
            LoadedIndex::Csi(idx) => idx.header(),
            LoadedIndex::MetadataOnly { .. } => unreachable!(),
        };
        let Some(header) = header else {
            return false;
        };
        let Some(ref_seq_id) = header
            .reference_sequence_names()
            .get_index_of(contig_name.as_bytes())
        else {
            return false;
        };
        match self {
            LoadedIndex::Tabix(idx) => idx
                .reference_sequences()
                .get(ref_seq_id)
                .is_some_and(|rs| !rs.bins().is_empty()),
            LoadedIndex::Csi(idx) => idx
                .reference_sequences()
                .get(ref_seq_id)
                .is_some_and(|rs| !rs.bins().is_empty()),
            LoadedIndex::MetadataOnly { .. } => unreachable!(),
        }
    }

    /// Queries the index for coalesced BGZF virtual-offset chunks overlapping `[start_1based, end_1based]`.
    /// Returns an empty `Vec` if `contig_name` is not present in this sample's index.
    pub fn query_chunks(
        &self,
        contig_name: &str,
        start_1based: u32,
        end_1based: u32,
    ) -> Result<Vec<Chunk>> {
        if matches!(self, LoadedIndex::MetadataOnly { .. }) {
            bail!("query_chunks called on MetadataOnly index");
        }
        let header = match self {
            LoadedIndex::Tabix(idx) => idx.header(),
            LoadedIndex::Csi(idx) => idx.header(),
            LoadedIndex::MetadataOnly { .. } => unreachable!(),
        };
        let Some(header) = header else {
            return Ok(Vec::new());
        };
        let Some(ref_seq_id) = header
            .reference_sequence_names()
            .get_index_of(contig_name.as_bytes())
        else {
            return Ok(Vec::new());
        };

        let eff_start = start_1based.max(1);
        let eff_end = end_1based.max(eff_start);
        let start_pos = Position::try_from(eff_start as usize)
            .map_err(|e| anyhow!("invalid start position {}: {}", start_1based, e))?;
        let end_pos = Position::try_from(eff_end as usize)
            .map_err(|e| anyhow!("invalid end position {}: {}", end_1based, e))?;
        let interval = Interval::from(start_pos..=end_pos);

        let (mut chunks, upper_vpos) = match self {
            LoadedIndex::Tabix(idx) => (
                idx.query(ref_seq_id, interval)?,
                upper_bound_vpos_after(idx, ref_seq_id, eff_end),
            ),
            LoadedIndex::Csi(idx) => (
                idx.query(ref_seq_id, interval)?,
                upper_bound_vpos_after(idx, ref_seq_id, eff_end),
            ),
            LoadedIndex::MetadataOnly { .. } => unreachable!(),
        };

        let mut coalesced = coalesce_chunks(&mut chunks);
        if let Some(upper) = upper_vpos {
            coalesced.retain_mut(|c| {
                if c.start() >= upper {
                    return false;
                }
                if c.end() > upper {
                    *c = Chunk::new(c.start(), upper);
                }
                true
            });
        }
        Ok(coalesced)
    }
}

#[inline]
fn bin_start_1based(bin_id: usize, min_shift: u8, depth: u8) -> Option<u64> {
    let mut offset = 0usize;
    for level in 0..=u32::from(depth) {
        let count = 1usize.checked_shl(3 * level)?;
        let next_offset = offset.checked_add(count)?;
        if bin_id < next_offset {
            let k = (bin_id - offset) as u64;
            let shift = u32::from(min_shift) + 3 * (u32::from(depth) - level);
            if shift >= 64 {
                return if k == 0 { Some(1) } else { None };
            }
            return k.checked_shl(shift)?.checked_add(1);
        }
        offset = next_offset;
    }
    None
}

/// Finds the earliest BGZF virtual position of any record placed in a bin whose 1-based
/// genomic start coordinate is strictly greater than `effective_end_1based`. Because VCF/BCF
/// records within a contig are coordinate-sorted by `POS` and child-bin folding in `.tbi`/`.csi`
/// preserves each ancestor bin's genomic interval, no record overlapping `[.., effective_end_1based]`
/// on `ref_seq_id` can start at or after this virtual position.
fn upper_bound_vpos_after<I: csi::binning_index::index::reference_sequence::Index>(
    idx: &csi::binning_index::Index<I>,
    ref_seq_id: usize,
    effective_end_1based: u32,
) -> Option<VirtualPosition> {
    let rs = idx.reference_sequences().get(ref_seq_id)?;
    let min_shift = idx.min_shift();
    let depth = idx.depth();
    let end_1b = u64::from(effective_end_1based);
    let mut min_after: Option<VirtualPosition> = None;
    for (&bin_id, bin) in rs.bins() {
        let Some(bin_start) = bin_start_1based(bin_id, min_shift, depth) else {
            continue;
        };
        if bin_start <= end_1b {
            continue;
        }
        for chunk in bin.chunks() {
            let s = chunk.start();
            min_after = Some(match min_after {
                Some(cur) if cur <= s => cur,
                _ => s,
            });
        }
    }
    min_after
}

/// Coalesces overlapping or contiguous BGZF virtual-offset chunks so we seek minimally
/// and never re-read overlapping byte ranges.
pub(crate) fn coalesce_chunks(chunks: &mut [Chunk]) -> Vec<Chunk> {
    if chunks.is_empty() {
        return Vec::new();
    }
    chunks.sort_unstable_by_key(|c| (c.start(), c.end()));
    let mut merged = Vec::with_capacity(chunks.len());
    let mut cur_start = chunks[0].start();
    let mut cur_end = chunks[0].end();

    for chunk in &chunks[1..] {
        if chunk.start() <= cur_end {
            if chunk.end() > cur_end {
                cur_end = chunk.end();
            }
        } else {
            merged.push(Chunk::new(cur_start, cur_end));
            cur_start = chunk.start();
            cur_end = chunk.end();
        }
    }
    merged.push(Chunk::new(cur_start, cur_end));
    merged
}

/// Reference contig metadata discovered from input gVCF headers and indexes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigInfo {
    pub id: u16,
    pub name: String,
    pub length: Option<u32>,
}

/// Default sample FD cache cap when `RLIMIT_NOFILE` cannot be queried or on non-Unix platforms.
const DEFAULT_MAX_CACHED_SAMPLE_FDS: usize = 512;
const HARD_MAX_CACHED_SAMPLE_FDS: usize = 65_536;

/// Determines how many sample file descriptors may safely remain cached in memory based on
/// the process `RLIMIT_NOFILE` limit, raising the soft limit up to the hard limit when needed.
fn max_cached_sample_fds(needed_samples: usize) -> usize {
    #[cfg(unix)]
    {
        let mut rlim = libc::rlimit {
            rlim_cur: 0,
            rlim_max: 0,
        };
        if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut rlim) } == 0 {
            let needed_with_headroom = needed_samples.saturating_add(256) as libc::rlim_t;
            if needed_with_headroom > rlim.rlim_cur && rlim.rlim_cur < rlim.rlim_max {
                let target = rlim.rlim_max.min(HARD_MAX_CACHED_SAMPLE_FDS as libc::rlim_t);
                let raised = libc::rlimit {
                    rlim_cur: target,
                    rlim_max: rlim.rlim_max,
                };
                if unsafe { libc::setrlimit(libc::RLIMIT_NOFILE, &raised) } == 0 {
                    let _ = unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut rlim) };
                }
            }
            let soft = rlim
                .rlim_cur
                .min(HARD_MAX_CACHED_SAMPLE_FDS as libc::rlim_t) as usize;
            return (soft * 3 / 4)
                .min(soft.saturating_sub(128))
                .clamp(DEFAULT_MAX_CACHED_SAMPLE_FDS, HARD_MAX_CACHED_SAMPLE_FDS);
        }
    }
    let _ = needed_samples;
    DEFAULT_MAX_CACHED_SAMPLE_FDS
}

/// Caller provenance metadata extracted from a sample's input gVCF header
/// (e.g., `##DeepVariant_version=...`, `##DeepVariant_*`, `##reference=...`).
#[derive(Debug, Clone, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SampleCallerProvenance {
    pub entries: Vec<(String, String)>,
}

impl SampleCallerProvenance {
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn insert(&mut self, key: String, val: String) {
        if let Some((_, existing)) = self.entries.iter_mut().find(|(k, _)| *k == key) {
            *existing = val;
        } else {
            self.entries.push((key, val));
            self.entries.sort_by(|a, b| a.0.cmp(&b.0));
        }
    }

    #[inline]
    pub fn get(&self, key: &str) -> Option<&str> {
        self.entries
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }
}

/// Metadata and in-memory index for a single input sample gVCF.
#[derive(Debug, Clone)]
pub struct SampleDataset {
    pub sample_id: u32,
    pub sample_name: String,
    pub vcf_path: PathBuf,
    pub index: LoadedIndex,
    /// Cached open file handle for stateless concurrent `pread` (`read_at`) across worker threads.
    pub file: Option<Arc<File>>,
    /// Caller provenance key-value pairs extracted from the sample's input gVCF header.
    pub provenance: SampleCallerProvenance,
    /// Optional verbatim VCF header lines (when captured for lossless `.glst` store export).
    pub raw_header_lines: Option<Vec<String>>,
    /// Allow non-gVCF single-sample VCF records missing symbolic `<*>` / `<NON_REF>` alleles.
    pub allow_vcf: bool,
}

/// Unified metadata across the entire cohort of input gVCFs.
#[derive(Debug, Clone)]
pub struct CohortMetadata {
    pub samples: Vec<SampleDataset>,
    pub contigs: Vec<ContigInfo>,
}

impl CohortMetadata {
    /// Returns the subset of [`Self::contigs`] that contain at least one indexed record
    /// in at least one sample's `.tbi`/`.csi` index, preserving original [`ContigInfo::id`]s.
    pub fn active_contigs(&self) -> Vec<ContigInfo> {
        self.contigs
            .iter()
            .filter(|c| {
                self.samples
                    .iter()
                    .any(|s| s.index.has_contig_data(&c.name))
            })
            .cloned()
            .collect()
    }

    /// Returns true if every sample's active contigs appear in strictly increasing
    /// cohort contig order (`self.contigs`), enabling single-pass sequential streaming.
    pub fn is_monotonically_ordered(&self) -> bool {
        self.is_monotonically_ordered_for_targets(None)
    }

    /// Returns true if every sample's active contigs (scoped to `targets` when provided) appear
    /// in strictly increasing cohort contig order (`self.contigs`), enabling single-pass
    /// sequential streaming.
    pub fn is_monotonically_ordered_for_targets(&self, targets: Option<&TargetRegions>) -> bool {
        samples_are_monotonically_ordered(&self.samples, &self.contigs, targets)
    }
}

/// Returns true if every sample's active contigs (scoped to `targets` when provided) appear in
/// strictly increasing cohort contig order (`contigs`), enabling single-pass sequential streaming.
pub fn samples_are_monotonically_ordered(
    samples: &[SampleDataset],
    contigs: &[ContigInfo],
    targets: Option<&TargetRegions>,
) -> bool {
    let rank: HashMap<&str, usize> = contigs
        .iter()
        .enumerate()
        .filter(|(_, c)| targets.is_none_or(|t| t.contains_contig(&c.name)))
        .map(|(i, c)| (c.name.as_str(), i))
        .collect();
    for sample in samples {
        let mut prev: Option<usize> = None;
        for name in sample.index.active_contig_names() {
            if targets.is_some_and(|t| !t.contains_contig(&name)) {
                continue;
            }
            let Some(&r) = rank.get(name.as_str()) else {
                return false;
            };
            if let Some(p) = prev
                && r <= p
            {
                return false;
            }
            prev = Some(r);
        }
    }
    true
}

/// A 1-based closed genomic interval `[start, end]` on a single contig.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct TargetInterval {
    pub start: u32,
    pub end: u32,
}

impl TargetInterval {
    #[inline]
    pub const fn new(start: u32, end: u32) -> Self {
        Self { start, end }
    }

    #[inline]
    pub fn overlaps(&self, start: u32, end: u32) -> bool {
        self.start <= end && self.end >= start
    }
}

/// Target genomic regions grouped by contig name, with intervals sorted and coalesced
/// (non-overlapping and non-adjacent) per contig.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TargetRegions {
    by_contig: HashMap<String, Vec<TargetInterval>>,
}

impl TargetRegions {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn is_empty(&self) -> bool {
        self.by_contig.is_empty()
    }

    pub fn contains_contig(&self, contig_name: &str) -> bool {
        self.by_contig
            .get(contig_name)
            .is_some_and(|ivs| !ivs.is_empty())
    }

    pub fn contig_intervals(&self, contig_name: &str) -> Option<&[TargetInterval]> {
        self.by_contig.get(contig_name).map(|v| v.as_slice())
    }

    /// Iterates over `(contig_name, coalesced_intervals)` entries in this target set.
    pub fn iter(&self) -> impl Iterator<Item = (&str, &[TargetInterval])> {
        self.by_contig
            .iter()
            .map(|(name, ivs)| (name.as_str(), ivs.as_slice()))
    }

    /// Fast pre-flight check before loading input headers: rejects an empty target set or any
    /// contig entry that cannot possibly cover a full contig (multiple disjoint intervals or
    /// `start > 1`).
    pub fn preflight_whole_contigs(&self) -> Result<()> {
        let _ = self.sorted_whole_contig_candidates()?;
        Ok(())
    }

    fn sorted_whole_contig_candidates(&self) -> Result<Vec<(&str, TargetInterval)>> {
        if self.by_contig.is_empty() {
            bail!("--regions/-r/-R cannot be empty when writing a .glst store");
        }
        let mut entries: Vec<(&str, &[TargetInterval])> = self.iter().collect();
        entries.sort_unstable_by_key(|(name, _)| *name);
        let mut out = Vec::with_capacity(entries.len());
        for (name, ivs) in entries {
            match ivs {
                [iv] if iv.start == 1 => out.push((name, *iv)),
                [iv] => bail!(
                    "partial-contig --regions/-r/-R '{}:{}-{}' is not supported; only whole-contig regions (e.g. -r {}) are allowed when writing a .glst store",
                    name,
                    iv.start,
                    iv.end,
                    name
                ),
                _ => bail!(
                    "partial-contig --regions/-r/-R on '{}' ({} intervals) is not supported; only whole-contig regions (e.g. -r {}) are allowed when writing a .glst store",
                    name,
                    ivs.len(),
                    name
                ),
            }
        }
        Ok(out)
    }

    /// Validates that every entry in `self` covers an entire contig present in `contigs` with a
    /// positive declared length. Accepts unbounded whole-contig specs (`1..=u32::MAX`, e.g.
    /// `-r chr20` or `-r chr20:1-`) as well as explicit full-length intervals (`1..=len`).
    pub fn validate_whole_contigs(&self, contigs: &[ContigInfo]) -> Result<()> {
        let candidates = self.sorted_whole_contig_candidates()?;
        let contig_lengths: HashMap<&str, Option<u32>> = contigs
            .iter()
            .map(|c| (c.name.as_str(), c.length))
            .collect();
        for (name, iv) in candidates {
            let Some(&len_opt) = contig_lengths.get(name) else {
                bail!(
                    "--regions/-r/-R contig '{}' was not found in input contig headers",
                    name
                );
            };
            let Some(len) = len_opt.filter(|&l| l > 0) else {
                bail!(
                    "--regions/-r/-R contig '{}' lacks a positive length in input contig headers and cannot be safely written as a whole-contig .glst store",
                    name
                );
            };
            if iv.end != u32::MAX && iv.end < len {
                bail!(
                    "partial-contig --regions/-r/-R '{}:{}-{}' is not supported; only whole-contig regions (e.g. -r {}) are allowed when writing a .glst store",
                    name,
                    iv.start,
                    iv.end,
                    name
                );
            }
        }
        Ok(())
    }

    /// Inserts a 1-based closed interval `[start, end]` on `contig` and coalesces overlapping
    /// or adjacent intervals on that contig.
    pub fn add_interval(&mut self, contig: impl Into<String>, start: u32, end: u32) -> Result<()> {
        let contig = contig.into();
        if contig.is_empty() {
            bail!("target region contig name cannot be empty");
        }
        if start == 0 {
            bail!(
                "target region start coordinate must be >= 1 (1-based closed) on contig '{}'",
                contig
            );
        }
        if end < start {
            bail!(
                "target region end ({}) is less than start ({}) on contig '{}'",
                end,
                start,
                contig
            );
        }

        let list = self.by_contig.entry(contig).or_default();
        list.push(TargetInterval { start, end });
        Self::coalesce_in_place(list);
        Ok(())
    }

    /// Parses one or more comma-separated 1-based region specifications:
    /// - `chr1` (entire contig `1..=u32::MAX`)
    /// - `chr1:1000-2000` (1-based closed interval `1000..=2000`)
    /// - `chr1:1000` (single 1-based locus `1000..=1000`)
    /// - `chr1:1000-` (open-ended interval `1000..=u32::MAX`)
    pub fn add_region_str(&mut self, specs: &str) -> Result<()> {
        for raw_token in specs.split(',') {
            let token = raw_token.trim();
            if token.is_empty() {
                continue;
            }
            if let Some((contig_part, coord_part)) = token.rsplit_once(':') {
                let clean_coord = coord_part.replace('_', "");
                if let Some((start_s, end_s)) = clean_coord.split_once('-') {
                    if let Ok(start) = start_s.parse::<u32>() {
                        let end = if end_s.is_empty() {
                            u32::MAX
                        } else {
                            end_s.parse::<u32>().with_context(|| {
                                format!("invalid end coordinate in region '{}'", token)
                            })?
                        };
                        self.add_interval(contig_part, start, end)?;
                        continue;
                    }
                } else if let Ok(pos) = clean_coord.parse::<u32>() {
                    self.add_interval(contig_part, pos, pos)?;
                    continue;
                }
                bail!("invalid genomic region specification '{}'", token);
            } else {
                self.add_interval(token, 1, u32::MAX)?;
            }
        }
        Ok(())
    }

    /// Reads target intervals from a BED file (0-based half-open `chrom\tstart\tend`) or
    /// line-based region file (`chr1:1000-2000`).
    pub fn add_bed_file(&mut self, path: &Path) -> Result<()> {
        let file = File::open(path)
            .with_context(|| format!("failed to open regions file {}", path.display()))?;
        self.add_bed_reader(BufReader::new(file))
            .with_context(|| format!("failed parsing regions file {}", path.display()))
    }

    /// Reads target intervals from a buffered reader in BED format (0-based half-open
    /// `chrom\tstart\tend`) or 1-column region strings (`chr1:1000-2000`).
    pub fn add_bed_reader<R: BufRead>(&mut self, reader: R) -> Result<()> {
        for (line_idx, line_res) in reader.lines().enumerate() {
            let line = line_res?;
            let trimmed = line.trim();
            if trimmed.is_empty()
                || trimmed.starts_with('#')
                || trimmed.starts_with("track ")
                || trimmed.starts_with("track\t")
                || trimmed.starts_with("browser ")
                || trimmed.starts_with("browser\t")
            {
                continue;
            }
            let fields: Vec<&str> = trimmed.split_whitespace().collect();
            if fields.len() == 1 {
                self.add_region_str(fields[0])
                    .with_context(|| format!("line {}", line_idx + 1))?;
            } else if fields.len() >= 3 {
                let chrom = fields[0];
                let start_0: u32 = fields[1].parse().with_context(|| {
                    format!(
                        "invalid 0-based BED start '{}' at line {}",
                        fields[1],
                        line_idx + 1
                    )
                })?;
                let end_0: u32 = fields[2].parse().with_context(|| {
                    format!(
                        "invalid 0-based BED end '{}' at line {}",
                        fields[2],
                        line_idx + 1
                    )
                })?;
                if end_0 <= start_0 {
                    bail!(
                        "invalid BED interval {}:{}-{} at line {} (end must be > start)",
                        chrom,
                        start_0,
                        end_0,
                        line_idx + 1
                    );
                }
                let start_1 = start_0.saturating_add(1);
                let end_1 = end_0;
                self.add_interval(chrom, start_1, end_1)?;
            } else {
                bail!(
                    "expected BED line with >= 3 columns or region spec at line {}: '{}'",
                    line_idx + 1,
                    trimmed
                );
            }
        }
        Ok(())
    }

    /// Returns all target intervals on `contig_name` overlapping `[start, end]`, clamped to `[start, end]`.
    pub fn clipped_intervals(
        &self,
        contig_name: &str,
        start: u32,
        end: u32,
    ) -> Vec<TargetInterval> {
        let Some(intervals) = self.by_contig.get(contig_name) else {
            return Vec::new();
        };
        intervals
            .iter()
            .filter(|iv| iv.overlaps(start, end))
            .map(|iv| TargetInterval {
                start: iv.start.max(start),
                end: iv.end.min(end),
            })
            .collect()
    }

    /// Returns a copy of `self` with every interval's 3' `end` extended by `right_pad_bp`
    /// (clamped to the contig's length from `contig_lengths` when `iv.end < contig_len`)
    /// and re-coalesced per contig.
    pub fn padded_right(
        &self,
        right_pad_bp: u32,
        contig_lengths: &HashMap<&str, u32>,
    ) -> Self {
        if right_pad_bp == 0 || self.by_contig.is_empty() {
            return self.clone();
        }
        let mut by_contig = HashMap::with_capacity(self.by_contig.len());
        for (contig, ivs) in &self.by_contig {
            let contig_len = contig_lengths
                .get(contig.as_str())
                .copied()
                .unwrap_or(u32::MAX);
            let mut padded: Vec<TargetInterval> = ivs
                .iter()
                .map(|iv| {
                    let end = if iv.end >= contig_len {
                        iv.end
                    } else {
                        iv.end.saturating_add(right_pad_bp).min(contig_len)
                    };
                    TargetInterval::new(iv.start, end)
                })
                .collect();
            Self::coalesce_in_place(&mut padded);
            by_contig.insert(contig.clone(), padded);
        }
        Self { by_contig }
    }

    pub(crate) fn coalesce_in_place(intervals: &mut Vec<TargetInterval>) {
        if intervals.len() <= 1 {
            return;
        }
        intervals.sort_unstable();
        let mut write_idx = 0usize;
        for read_idx in 1..intervals.len() {
            let next = intervals[read_idx];
            if next.start <= intervals[write_idx].end.saturating_add(1) {
                if next.end > intervals[write_idx].end {
                    intervals[write_idx].end = next.end;
                }
            } else {
                write_idx += 1;
                intervals[write_idx] = next;
            }
        }
        intervals.truncate(write_idx + 1);
    }
}

/// Resolves the unpadded emission target intervals overlapping `[win_start, win_end]` on
/// `contig_name`. Returns `(true, None)` when no target filter is active, `(false, None)` when
/// a target filter is active and `[win_start, win_end]` overlaps no target interval, or
/// `(true, Some(clipped))` when one or more target intervals overlap `[win_start, win_end]`.
#[inline]
pub fn resolve_window_emit_targets(
    emit_targets: Option<&TargetRegions>,
    contig_name: &str,
    win_start: u32,
    win_end: u32,
) -> (bool, Option<Vec<TargetInterval>>) {
    match emit_targets {
        None => (true, None),
        Some(tr) => {
            let clipped = tr.clipped_intervals(contig_name, win_start, win_end);
            if clipped.is_empty() {
                (false, None)
            } else {
                (true, Some(clipped))
            }
        }
    }
}

/// Returns true if `[start, end]` overlaps any interval in a sorted, disjoint `intervals` slice.
#[inline]
pub(crate) fn overlaps_sorted_intervals(
    intervals: &[TargetInterval],
    start: u32,
    end: u32,
) -> bool {
    if intervals.is_empty() || end < start {
        return false;
    }
    let idx = intervals.partition_point(|iv| iv.end < start);
    idx < intervals.len() && intervals[idx].start <= end
}

/// Minimum Tabix Level-5 bin width in base pairs (`16,384 bp`).
pub(crate) const TABIX_MIN_BIN_WIDTH: u32 = 16_384;

/// Coalesces sorted target intervals separated by at most one Tabix Level-5 bin width
/// (`16,384 bp`) to avoid duplicate bin lookups, returning the coalesced intervals and max end.
pub(crate) fn coalesce_intervals_for_tabix(
    intervals: &[TargetInterval],
) -> (Vec<TargetInterval>, u32) {
    let mut query_intervals: Vec<TargetInterval> = Vec::with_capacity(intervals.len());
    let mut max_end = 0u32;
    for iv in intervals {
        max_end = max_end.max(iv.end);
        if let Some(last) = query_intervals.last_mut()
            && iv.start <= last.end.saturating_add(TABIX_MIN_BIN_WIDTH)
        {
            last.end = last.end.max(iv.end);
        } else {
            query_intervals.push(*iv);
        }
    }
    (query_intervals, max_end)
}

/// A scheduled genomic Macro-Region (e.g., 33.55 Mb on a single contig) processed as an independent batch.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MacroRegion {
    pub contig_id: u16,
    pub contig_name: String,
    pub start: u32,
    pub end: u32,
    pub window_size: u32,
    /// Optional sorted, coalesced 1-based closed **fetch** intervals clipped to `[self.start, self.end]`.
    /// Under `--fasta`, these include 3' lookahead padding for ingest/normalization; post-ingest
    /// site emission always resolves against unpadded target regions via [`resolve_window_emit_targets`].
    /// When `None`, the entire `[self.start, self.end]` macro-region is fetched.
    pub target_intervals: Option<Vec<TargetInterval>>,
}

impl MacroRegion {
    /// Returns the inclusive range of 0-based `window_id`s covered by this Macro-Region.
    #[inline]
    pub fn window_id_range(&self) -> (u32, u32) {
        let start_win = (self.start - 1) / self.window_size;
        let end_win = (self.end - 1) / self.window_size;
        (start_win, end_win)
    }

    /// Returns the 1-based inclusive `[win_start, win_end]` genomic coordinates for `window_id`,
    /// clamped to `[self.start, self.end]`.
    #[inline]
    pub fn window_bounds(&self, window_id: u32) -> (u32, u32) {
        let win_start = (window_id * self.window_size + 1).max(self.start);
        let win_end = ((window_id + 1) * self.window_size).min(self.end);
        (win_start, win_end)
    }

    /// Returns true if `window_id` overlaps at least one **fetch** interval in `self.target_intervals`
    /// (or if no target filter is active). For emission filtering, use [`resolve_window_emit_targets`].
    #[inline]
    pub fn window_overlaps_targets(&self, window_id: u32) -> bool {
        let Some(targets) = &self.target_intervals else {
            return true;
        };
        let (win_start, win_end) = self.window_bounds(window_id);
        overlaps_sorted_intervals(targets, win_start, win_end)
    }

    /// Returns `self.target_intervals` (**fetch** intervals) clipped to `window_id`'s bounds, or
    /// `None` if no target filter is active. For emission filtering, use [`resolve_window_emit_targets`].
    pub fn window_target_intervals(&self, window_id: u32) -> Option<Vec<TargetInterval>> {
        let targets = self.target_intervals.as_ref()?;
        let (win_start, win_end) = self.window_bounds(window_id);
        if targets.is_empty() || win_end < win_start {
            return Some(Vec::new());
        }
        let first = targets.partition_point(|iv| iv.end < win_start);
        let mut clipped = Vec::new();
        for iv in &targets[first..] {
            if iv.start > win_end {
                break;
            }
            clipped.push(TargetInterval {
                start: iv.start.max(win_start),
                end: iv.end.min(win_end),
            });
        }
        Some(clipped)
    }

    /// Returns contiguous window-aligned `(run_start_win, sub_start, sub_end)` sub-ranges within
    /// this macro-region whose micro-windows overlap `target_intervals` (or the single full
    /// `(start_win, self.start, self.end)` range when `target_intervals` is `None`).
    pub(crate) fn active_window_sub_ranges(&self) -> Vec<(u32, u32, u32)> {
        let (start_win, end_win) = self.window_id_range();
        let Some(ref targets) = self.target_intervals else {
            return vec![(start_win, self.start, self.end)];
        };
        let mut runs = Vec::new();
        let mut cur_run: Option<(u32, u32, u32)> = None;
        for win_id in start_win..=end_win {
            let (ws, we) = self.window_bounds(win_id);
            if overlaps_sorted_intervals(targets, ws, we) {
                match &mut cur_run {
                    Some((_, _, run_end)) => *run_end = we,
                    None => cur_run = Some((win_id, ws, we)),
                }
            } else if let Some(done) = cur_run.take() {
                runs.push(done);
            }
        }
        if let Some(done) = cur_run {
            runs.push(done);
        }
        runs
    }
}

/// Parses a `##contig=<...>` VCF header line for `ID` and optional `length`.
pub(crate) fn parse_contig_header_line(line: &str) -> Option<(String, Option<u32>)> {
    let inner = line.strip_prefix("##contig=<")?.strip_suffix('>')?;
    let mut id: Option<String> = None;
    let mut length: Option<u32> = None;

    for part in inner.split(',') {
        if let Some(val) = part.strip_prefix("ID=") {
            id = Some(val.to_string());
        } else if let Some(val) = part.strip_prefix("length=")
            && let Ok(len) = val.parse::<u32>()
        {
            length = Some(len);
        }
    }
    id.map(|name| (name, length))
}

/// Parses a caller-provenance `##key=value` VCF header line (`DeepVariant*` or `reference`).
#[inline]
pub(crate) fn parse_caller_provenance_line(line: &str) -> Option<(&str, &str)> {
    let body = line.strip_prefix("##")?;
    let (key, val) = body.split_once('=')?;
    if key.is_empty() {
        return None;
    }
    let is_dv = key.len() >= 11 && key[..11].eq_ignore_ascii_case("DeepVariant");
    let is_ref = key.eq_ignore_ascii_case("reference");
    if is_dv || is_ref {
        Some((key, val))
    } else {
        None
    }
}

/// Reads the header of an open BGZF-compressed `.g.vcf.gz` file to extract its sample name,
/// `##contig` lines, and caller provenance metadata.
#[allow(clippy::type_complexity)]
fn inspect_gvcf_header_from_file(
    file: &File,
    vcf_path: &Path,
    capture_raw_headers: bool,
) -> Result<(
    String,
    Vec<(String, Option<u32>)>,
    SampleCallerProvenance,
    Option<Vec<String>>,
)> {
    let mut reader = FastBgzfReader::new(PreadFileReader::from_borrowed_file(file, PREAD_BUF_CAP)?);
    let mut line_buf = String::new();
    let mut contigs = Vec::new();
    let mut sample_name = None;
    let mut provenance = SampleCallerProvenance::default();
    let mut raw_header_lines = if capture_raw_headers {
        Some(Vec::new())
    } else {
        None
    };

    loop {
        line_buf.clear();
        let bytes_read = reader
            .read_line(&mut line_buf)
            .with_context(|| format!("failed reading header from {}", vcf_path.display()))?;
        if bytes_read == 0 {
            break;
        }
        let line = line_buf.trim_end_matches(&['\r', '\n'][..]);
        if !line.starts_with('#') {
            break;
        }
        if let Some(ref mut raw) = raw_header_lines {
            raw.push(line.to_string());
        }
        if line.starts_with("##contig=<") {
            if let Some(c) = parse_contig_header_line(line) {
                contigs.push(c);
            }
        } else if let Some((key, val)) = parse_caller_provenance_line(line) {
            provenance.insert(key.to_string(), val.to_string());
        } else if line.starts_with("#CHROM\t") {
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 10 {
                bail!(
                    "gVCF {} #CHROM header has fewer than 10 columns (no sample column)",
                    vcf_path.display()
                );
            }
            if fields.len() > 10 {
                bail!(
                    "gVCF {} contains {} sample columns; expected single-sample DeepVariant gVCF",
                    vcf_path.display(),
                    fields.len() - 9
                );
            }
            sample_name = Some(fields[9].to_string());
            break;
        }
    }

    let sample_name = sample_name.ok_or_else(|| {
        anyhow!(
            "missing #CHROM header line in input gVCF: {}",
            vcf_path.display()
        )
    })?;
    Ok((sample_name, contigs, provenance, raw_header_lines))
}

/// Loads all sample `.tbi`/`.csi` indexes into memory and extracts sample names and contigs
/// in parallel across all input files while preserving deterministic sample and contig order.
pub fn load_cohort_metadata(vcf_paths: &[PathBuf]) -> Result<CohortMetadata> {
    load_cohort_metadata_full(vcf_paths, true, false)
}

/// Loads cohort metadata and optionally retains full `.tbi`/`.csi` bin tables (`keep_indexes = true`)
/// or drops them immediately after extracting contig order/presence (`keep_indexes = false`).
pub fn load_cohort_metadata_with_options(
    vcf_paths: &[PathBuf],
    keep_indexes: bool,
) -> Result<CohortMetadata> {
    load_cohort_metadata_full(vcf_paths, keep_indexes, false)
}

/// Loads cohort metadata with optional index retention and optional verbatim raw VCF header capture.
pub fn load_cohort_metadata_full(
    vcf_paths: &[PathBuf],
    keep_indexes: bool,
    capture_raw_headers: bool,
) -> Result<CohortMetadata> {
    if vcf_paths.is_empty() {
        bail!("no input gVCF files provided");
    }

    let cache_fds = vcf_paths.len() <= max_cached_sample_fds(vcf_paths.len());
    let loaded_per_sample: Vec<_> = vcf_paths
        .par_iter()
        .map(|path| -> Result<_> {
            let index = if keep_indexes {
                LoadedIndex::load_for_vcf(path)?
            } else {
                LoadedIndex::load_metadata_only(path)?
            };
            let file = File::open(path)
                .with_context(|| format!("failed to open gVCF {}", path.display()))?;
            let (sample_name, header_contigs, provenance, raw_header_lines) =
                inspect_gvcf_header_from_file(&file, path, capture_raw_headers)?;
            let cached_file = if cache_fds {
                Some(Arc::new(file))
            } else {
                None
            };
            Ok((
                sample_name,
                header_contigs,
                provenance,
                raw_header_lines,
                index,
                cached_file,
            ))
        })
        .collect::<Result<Vec<_>>>()?;

    let mut samples = Vec::with_capacity(vcf_paths.len());
    let mut contig_order: Vec<String> = Vec::new();
    let mut contig_lengths: HashMap<String, Option<u32>> = HashMap::new();
    let mut warned_contig_lens: std::collections::HashSet<String> =
        std::collections::HashSet::new();
    let mut seen_samples: HashMap<String, PathBuf> = HashMap::new();

    for (
        idx,
        (path, (sample_name, header_contigs, provenance, raw_header_lines, index, cached_file)),
    ) in vcf_paths.iter().zip(loaded_per_sample).enumerate()
    {
        if let Some(prev_path) = seen_samples.insert(sample_name.clone(), path.clone()) {
            bail!(
                "duplicate sample name '{}' found in both {} and {}",
                sample_name,
                prev_path.display(),
                path.display()
            );
        }

        for (c_name, c_len) in header_contigs {
            match contig_lengths.entry(c_name) {
                std::collections::hash_map::Entry::Vacant(e) => {
                    contig_order.push(e.key().clone());
                    e.insert(c_len);
                }
                std::collections::hash_map::Entry::Occupied(mut e) => {
                    if let Some(len) = c_len {
                        let prev_opt = *e.get();
                        if let Some(prev) = prev_opt
                            && prev != len
                            && warned_contig_lens.insert(e.key().clone())
                        {
                            eprintln!(
                                "[globster] Warning: conflicting header lengths for contig '{}' ({} vs {}; using max)",
                                e.key(),
                                prev,
                                len
                            );
                        }
                        *e.get_mut() = Some(prev_opt.map_or(len, |prev| prev.max(len)));
                    }
                }
            }
        }

        for idx_contig in index.reference_sequence_names() {
            if let std::collections::hash_map::Entry::Vacant(e) = contig_lengths.entry(idx_contig)
            {
                contig_order.push(e.key().clone());
                e.insert(None);
            }
        }

        samples.push(SampleDataset {
            sample_id: idx as u32,
            sample_name,
            vcf_path: path.clone(),
            index,
            file: cached_file,
            provenance,
            raw_header_lines,
            allow_vcf: false,
        });
    }

    let contigs = contig_order
        .into_iter()
        .enumerate()
        .map(|(i, name)| {
            let length = contig_lengths.get(&name).copied().flatten();
            ContigInfo {
                id: i as u16,
                name,
                length,
            }
        })
        .collect();

    Ok(CohortMetadata { samples, contigs })
}

/// Plans non-overlapping `MacroRegion`s across contigs, optionally restricting scheduled
/// macro-regions to those overlapping `targets`.
pub fn plan_macro_regions_with_targets(
    contigs: &[ContigInfo],
    macro_region_size: u32,
    window_size: u32,
    targets: Option<&TargetRegions>,
) -> Vec<MacroRegion> {
    assert!(window_size > 0, "window_size must be > 0");
    // Ensure macro_region_size is an exact multiple of window_size
    let aligned_macro_size =
        macro_region_size.max(window_size).div_ceil(window_size) * window_size;

    let mut regions = Vec::new();
    for contig in contigs {
        if let Some(target_regions) = targets
            && !target_regions.contains_contig(&contig.name)
        {
            continue;
        }

        // Default to 250 Mb if contig length was not declared in ##contig=<ID=...,length=...>
        let total_len = contig.length.unwrap_or(250_000_000).max(1);
        let mut start = 1u32;
        while start <= total_len {
            let end = start.saturating_add(aligned_macro_size - 1).min(total_len);
            let target_intervals = match targets {
                Some(target_regions) => {
                    let clipped = target_regions.clipped_intervals(&contig.name, start, end);
                    if clipped.is_empty() {
                        if end == total_len {
                            break;
                        }
                        start = end + 1;
                        continue;
                    }
                    Some(clipped)
                }
                None => None,
            };

            regions.push(MacroRegion {
                contig_id: contig.id,
                contig_name: contig.name.clone(),
                start,
                end,
                window_size,
                target_intervals,
            });
            if end == total_len {
                break;
            }
            start = end + 1;
        }
    }
    regions
}

const PREAD_BUF_CAP: usize = 64 * 1024;

enum PreadSource<'a> {
    #[cfg(unix)]
    Borrowed(&'a File),
    Owned(File, PhantomData<&'a File>),
}

impl PreadSource<'_> {
    #[inline]
    fn as_file(&self) -> &File {
        match self {
            #[cfg(unix)]
            Self::Borrowed(f) => f,
            Self::Owned(f, _) => f,
        }
    }
}

#[cfg(unix)]
#[inline]
fn pread_once(file: &File, buf: &mut [u8], offset: u64) -> io::Result<usize> {
    loop {
        match file.read_at(buf, offset) {
            Ok(n) => return Ok(n),
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
}

#[cfg(unix)]
fn pread_fill(file: &File, mut buf: &mut [u8], mut offset: u64) -> io::Result<usize> {
    let mut total = 0usize;
    while !buf.is_empty() {
        match file.read_at(buf, offset) {
            Ok(0) => break,
            Ok(n) => {
                total += n;
                offset += n as u64;
                buf = &mut buf[n..];
            }
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(_) if total > 0 => return Ok(total),
            Err(e) => return Err(e),
        }
    }
    Ok(total)
}

#[cfg(not(unix))]
fn read_fill(reader: &mut impl Read, mut buf: &mut [u8]) -> io::Result<usize> {
    let mut total = 0usize;
    while !buf.is_empty() {
        match reader.read(buf) {
            Ok(0) => break,
            Ok(n) => {
                total += n;
                buf = &mut buf[n..];
            }
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(_) if total > 0 => return Ok(total),
            Err(e) => return Err(e),
        }
    }
    Ok(total)
}

/// Reads exactly `buf.len()` bytes from `file` starting at `offset` without mutating the
/// shared file cursor on Unix (`FileExt::read_exact_at`, retrying `EINTR` automatically),
/// falling back to a cloned handle on non-Unix platforms.
#[inline]
pub(crate) fn pread_exact(file: &File, offset: u64, buf: &mut [u8]) -> io::Result<()> {
    #[cfg(unix)]
    {
        file.read_exact_at(buf, offset)
    }
    #[cfg(not(unix))]
    {
        let mut cloned = file.try_clone()?;
        cloned.seek(SeekFrom::Start(offset))?;
        cloned.read_exact(buf)
    }
}

#[inline]
fn adaptive_input_drop_interval(block_size: usize) -> u64 {
    (block_size as u64).clamp(1024 * 1024, 4 * 1024 * 1024)
}

#[cfg(target_os = "linux")]
#[inline]
fn fadvise_dontneed_raw(file: &File, offset: u64, len: u64) {
    use std::os::unix::io::AsRawFd;
    unsafe {
        let _ = libc::posix_fadvise(
            file.as_raw_fd(),
            offset as libc::off_t,
            len as libc::off_t,
            libc::POSIX_FADV_DONTNEED,
        );
    }
}

/// Advises the Linux kernel to evict clean page-cache pages in `[offset, offset + len)`.
/// Safely no-ops when `len == 0` (avoiding POSIX's `len = 0` "evict to EOF" semantics)
/// and on non-Linux platforms.
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
#[inline]
pub(crate) fn fadvise_dontneed_range(file: &File, offset: u64, len: u64) {
    #[cfg(target_os = "linux")]
    if len > 0 {
        fadvise_dontneed_raw(file, offset, len);
    }
    #[cfg(not(target_os = "linux"))]
    {
        let _ = (file, offset, len);
    }
}

/// Advises the Linux kernel to evict clean page-cache pages from `offset` through EOF
/// (`posix_fadvise(..., len = 0, POSIX_FADV_DONTNEED)`). No-ops on non-Linux platforms.
#[inline]
pub(crate) fn fadvise_dontneed_to_eof(file: &File, offset: u64) {
    #[cfg(target_os = "linux")]
    {
        fadvise_dontneed_raw(file, offset, 0);
    }
    #[cfg(not(target_os = "linux"))]
    {
        let _ = (file, offset);
    }
}

/// Evicts clean page cache strictly behind a forward-only sequential read cursor
/// so multi-hundred-gigabyte cohorts do not bloat the node/cgroup page cache.
#[inline]
fn maybe_drop_sequential_input_cache(
    file: &File,
    last_dropped: &mut u64,
    read_start: u64,
    bytes_read: usize,
    drop_interval: u64,
) {
    #[cfg(target_os = "linux")]
    {
        if bytes_read == 0 {
            if read_start > *last_dropped {
                fadvise_dontneed_range(file, *last_dropped, read_start - *last_dropped);
                *last_dropped = read_start;
            }
            return;
        }
        let end = read_start + (bytes_read as u64);
        if end.saturating_sub(*last_dropped) >= drop_interval {
            let drop_end = end & !4095u64;
            if drop_end > *last_dropped {
                fadvise_dontneed_range(file, *last_dropped, drop_end - *last_dropped);
                *last_dropped = drop_end;
            }
        }
    }
    #[cfg(not(target_os = "linux"))]
    {
        let _ = (file, last_dropped, read_start, bytes_read, drop_interval);
    }
}

/// BGZF file reader with a configurable read-ahead buffer and I/O counters.
/// Unix uses positional reads on cached handles; other platforms open/clone a per-reader file handle.
pub(crate) struct PreadFileReader<'a> {
    source: PreadSource<'a>,
    pos: u64,
    buf: Vec<u8>,
    buf_pos: usize,
    buf_len: usize,
    buf_cap: usize,
    counters: IoCounters,
}

impl<'a> PreadFileReader<'a> {
    pub(crate) fn from_borrowed_file(file: &'a File, buf_cap: usize) -> io::Result<Self> {
        #[cfg(unix)]
        let source = PreadSource::Borrowed(file);
        #[cfg(not(unix))]
        let source = PreadSource::Owned(file.try_clone()?, PhantomData);
        Ok(Self {
            source,
            pos: 0,
            buf: Vec::new(),
            buf_pos: 0,
            buf_len: 0,
            buf_cap: buf_cap.max(4096),
            counters: IoCounters::default(),
        })
    }

    /// Borrows `file` via positional `pread` on Unix (zero `open()`), or opens a fresh
    /// handle at `path` on non-Unix to avoid shared seek-offset races across concurrent readers.
    pub(crate) fn from_borrowed_or_open(
        file: &'a File,
        path: &Path,
        buf_cap: usize,
    ) -> Result<Self> {
        #[cfg(unix)]
        let source = {
            let _ = path;
            PreadSource::Borrowed(file)
        };
        #[cfg(not(unix))]
        let source = {
            let _ = file;
            let opened =
                File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
            PreadSource::Owned(opened, PhantomData)
        };
        Ok(Self {
            source,
            pos: 0,
            buf: Vec::new(),
            buf_pos: 0,
            buf_len: 0,
            buf_cap: buf_cap.max(4096),
            counters: IoCounters::default(),
        })
    }

    fn from_sample_with_options(sample: &'a SampleDataset, buf_cap: usize) -> Result<Self> {
        #[cfg(unix)]
        let source = match &sample.file {
            Some(f) => PreadSource::Borrowed(f.as_ref()),
            None => {
                let file = File::open(&sample.vcf_path)
                    .with_context(|| format!("failed to open {}", sample.vcf_path.display()))?;
                PreadSource::Owned(file, PhantomData)
            }
        };
        #[cfg(not(unix))]
        let source = {
            let file = File::open(&sample.vcf_path)
                .with_context(|| format!("failed to open {}", sample.vcf_path.display()))?;
            PreadSource::Owned(file, PhantomData)
        };
        Ok(Self {
            source,
            pos: 0,
            buf: Vec::new(),
            buf_pos: 0,
            buf_len: 0,
            buf_cap: buf_cap.max(4096),
            counters: IoCounters::default(),
        })
    }

    #[inline]
    fn take_counters(&mut self) -> IoCounters {
        std::mem::take(&mut self.counters)
    }

    fn refill_buf(&mut self) -> io::Result<bool> {
        if self.buf_pos < self.buf_len {
            return Ok(true);
        }

        if self.buf.len() != self.buf_cap {
            self.buf.resize(self.buf_cap, 0);
        }
        let read_start = self.pos;
        #[cfg(unix)]
        let (n, dt) = {
            let t_io = Instant::now();
            let n = pread_once(self.source.as_file(), &mut self.buf, read_start)?;
            (n, t_io.elapsed().as_nanos() as u64)
        };
        #[cfg(not(unix))]
        let (n, dt) = {
            let mut f = self.source.as_file();
            let t_io = Instant::now();
            f.seek(SeekFrom::Start(read_start))?;
            let n = f.read(&mut self.buf)?;
            (n, t_io.elapsed().as_nanos() as u64)
        };
        self.counters.pread_ns += dt;
        self.counters.io_stall_ns += dt;
        self.counters.pread_calls += 1;
        self.counters.pread_bytes += n as u64;
        self.buf_pos = 0;
        self.buf_len = n;
        Ok(n > 0)
    }
}

impl Read for PreadFileReader<'_> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.buf_pos < self.buf_len {
            let avail = self.buf_len - self.buf_pos;
            let n = avail.min(out.len());
            out[..n].copy_from_slice(&self.buf[self.buf_pos..self.buf_pos + n]);
            self.buf_pos += n;
            self.pos += n as u64;
            return Ok(n);
        }

        #[cfg(unix)]
        if out.len() >= self.buf_cap {
            let read_start = self.pos;
            let t_io = Instant::now();
            let n = pread_once(self.source.as_file(), out, read_start)?;
            let dt = t_io.elapsed().as_nanos() as u64;
            self.counters.pread_ns += dt;
            self.counters.io_stall_ns += dt;
            self.counters.pread_calls += 1;
            self.counters.pread_bytes += n as u64;
            self.pos += n as u64;
            return Ok(n);
        }

        if !self.refill_buf()? {
            return Ok(0);
        }
        let to_copy = self.buf_len.min(out.len());
        out[..to_copy].copy_from_slice(&self.buf[..to_copy]);
        self.buf_pos = to_copy;
        self.pos += to_copy as u64;
        Ok(to_copy)
    }
}

impl BufferedByteSource for PreadFileReader<'_> {
    #[inline]
    fn fill_compressed_buf(&mut self) -> io::Result<&[u8]> {
        if !self.refill_buf()? {
            return Ok(&[]);
        }
        Ok(&self.buf[self.buf_pos..self.buf_len])
    }

    #[inline]
    fn consume_compressed(&mut self, amt: usize) {
        let actual = amt.min(self.buf_len.saturating_sub(self.buf_pos));
        self.buf_pos += actual;
        self.pos += actual as u64;
    }
}

impl Seek for PreadFileReader<'_> {
    fn seek(&mut self, style: SeekFrom) -> io::Result<u64> {
        let target: u64 = match style {
            SeekFrom::Start(p) => p,
            SeekFrom::Current(delta) => self
                .pos
                .checked_add_signed(delta)
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "seek before byte 0"))?,
            SeekFrom::End(delta) => {
                let len = self.source.as_file().metadata()?.len();
                len.checked_add_signed(delta).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "seek before byte 0")
                })?
            }
        };
        let buf_start = self.pos - (self.buf_pos as u64);
        let buf_end = buf_start + (self.buf_len as u64);
        if self.buf_len > 0 && target >= buf_start && target <= buf_end {
            self.buf_pos = (target - buf_start) as usize;
        } else {
            self.counters.seeks += 1;
            self.buf_pos = 0;
            self.buf_len = 0;
        }
        self.pos = target;
        Ok(self.pos)
    }
}

#[inline(always)]
fn push_indexed_ref_block(
    rb: RefBlock,
    effective_end: u32,
    packer: &mut RegionWindowPacker,
    filter_intervals: Option<&[TargetInterval]>,
) -> bool {
    if rb.start > effective_end {
        // Coordinate-sorted within contig: can stop reading this chunk
        return true;
    }
    if filter_intervals.is_none_or(|ivs| overlaps_sorted_intervals(ivs, rb.start, rb.end)) {
        packer.push_ref_block(rb);
    }
    false
}

#[inline]
fn push_indexed_variant(
    var: VariantRecord,
    effective_end: u32,
    packer: &mut RegionWindowPacker,
    filter_intervals: Option<&[TargetInterval]>,
) -> bool {
    if var.pos > effective_end {
        return true;
    }
    if filter_intervals
        .is_none_or(|ivs| overlaps_sorted_intervals(ivs, var.pos, var.end_pos()))
    {
        packer.push_variant(var);
    }
    false
}

#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn handle_slow_indexed_eol(
    after_chrom: &[u8],
    pos: u32,
    after_pos_offset: usize,
    canonical_sample: Option<(u32, RefFormatSchema, usize)>,
    parser_state: &mut SampleParserState,
    effective_end: u32,
    packer: &mut RegionWindowPacker,
    filter_intervals: Option<&[TargetInterval]>,
) -> Result<(bool, usize)> {
    match parse_slow_after_pos_eol(
        after_chrom,
        pos,
        after_pos_offset,
        canonical_sample,
        parser_state,
    )? {
        StreamRecord::RefBlock(rb, consumed) => Ok((
            push_indexed_ref_block(rb, effective_end, packer, filter_intervals),
            consumed,
        )),
        StreamRecord::Variant(var, consumed) => Ok((
            push_indexed_variant(var, effective_end, packer, filter_intervals),
            consumed,
        )),
    }
}

#[cold]
#[inline(never)]
#[optimize(size)]
fn dispatch_indexed_line_with_eol(
    line_with_nl: &[u8],
    contig_with_tab: &[u8],
    effective_end: u32,
    saw_target_contig: &mut bool,
    parser_state: &mut SampleParserState,
    packer: &mut RegionWindowPacker,
    filter_intervals: Option<&[TargetInterval]>,
) -> Result<bool> {
    if let Some(after_chrom) = strip_contig_tab_fast(line_with_nl, contig_with_tab) {
        *saw_target_contig = true;
        return match parse_record_after_chrom_eol(after_chrom, parser_state)? {
            StreamRecord::RefBlock(rb, _) => Ok(push_indexed_ref_block(
                rb,
                effective_end,
                packer,
                filter_intervals,
            )),
            StreamRecord::Variant(var, _) => Ok(push_indexed_variant(
                var,
                effective_end,
                packer,
                filter_intervals,
            )),
        };
    }
    let no_nl = line_with_nl.strip_suffix(b"\n").unwrap_or(line_with_nl);
    let line_slice = no_nl.strip_suffix(b"\r").unwrap_or(no_nl);
    if line_slice.is_empty() || line_slice[0] == b'#' {
        return Ok(false);
    }
    if find_byte(line_slice, b'\t').is_none() {
        return Ok(false);
    }
    Ok(*saw_target_contig)
}

/// Seeks directly to the BGZF chunks overlapping `[sub_start, sub_end]` on `contig_name`
/// in `sample`, parses all overlapping DeepVariant records (`RefBlock` and `VariantRecord`),
/// and packs them into `window_size` `PackedWindowBuffer`s.
pub fn read_sample_sub_region(
    sample: &SampleDataset,
    contig_name: &str,
    sub_start: u32,
    sub_end: u32,
    window_size: u32,
    target_intervals: Option<&[TargetInterval]>,
) -> Result<Vec<(u32, PackedWindowBuffer)>> {
    let (windows, _) = read_sample_sub_region_with_options(
        sample,
        contig_name,
        sub_start,
        sub_end,
        window_size,
        target_intervals,
        PREAD_BUF_CAP,
    )?;
    Ok(windows)
}

/// Expands `intervals` overlapping `[sub_start, sub_end]` to the full `window_size`-aligned
/// window bounds overlapped by each interval inside `[sub_start, sub_end]`, returning sorted,
/// coalesced fetch/filter intervals.
///
/// Deletions overlapping a target interval boundary (`pos <= iv.end < end_pos` or
/// `pos < iv.start <= end_pos`) are still emitted as cohort sites because their reference span
/// overlaps the target interval. Genotyping `0/0` samples across the full deletion span requires
/// reading reference blocks and overlapping variants across the full enclosing window bounds
/// (since `genotyper` clamps `span_end` at `window_end`), while site emission in
/// [`crate::unifier`] and [`crate::pvcf`] continues to filter against the exact unexpanded
/// target intervals.
pub(crate) fn expand_target_intervals_to_windows(
    intervals: &[TargetInterval],
    sub_start: u32,
    sub_end: u32,
    window_size: u32,
) -> Vec<TargetInterval> {
    let sub_start = sub_start.max(1);
    if sub_start > sub_end {
        return Vec::new();
    }
    let ws = window_size.max(1);
    let mut expanded: Vec<TargetInterval> = intervals
        .iter()
        .filter(|iv| iv.start <= iv.end && iv.overlaps(sub_start, sub_end))
        .map(|iv| {
            let cs = iv.start.max(sub_start);
            let ce = iv.end.min(sub_end);
            let first_win_start = (cs.saturating_sub(1) / ws)
                .saturating_mul(ws)
                .saturating_add(1)
                .max(sub_start);
            let last_win_end = (ce.saturating_sub(1) / ws)
                .saturating_add(1)
                .saturating_mul(ws)
                .min(sub_end);
            TargetInterval::new(first_win_start, last_win_end)
        })
        .collect();
    TargetRegions::coalesce_in_place(&mut expanded);
    expanded
}

/// Clamps `intervals` overlapping `[sub_start, sub_end]` strictly to `[sub_start, sub_end]`
/// without expanding to full window bounds (used for sparse dirty-interval lookups).
fn clamp_target_intervals_for_fetch(
    intervals: &[TargetInterval],
    sub_start: u32,
    sub_end: u32,
) -> Vec<TargetInterval> {
    let sub_start = sub_start.max(1);
    if sub_start > sub_end {
        return Vec::new();
    }
    let mut clamped: Vec<TargetInterval> = intervals
        .iter()
        .filter(|iv| iv.start <= iv.end && iv.overlaps(sub_start, sub_end))
        .map(|iv| TargetInterval::new(iv.start.max(sub_start), iv.end.min(sub_end)))
        .collect();
    TargetRegions::coalesce_in_place(&mut clamped);
    clamped
}

/// Variant of [`read_sample_sub_region`] with configurable read-ahead buffer size and returned [`IoCounters`].
#[allow(clippy::too_many_arguments)]
pub fn read_sample_sub_region_with_options(
    sample: &SampleDataset,
    contig_name: &str,
    sub_start: u32,
    sub_end: u32,
    window_size: u32,
    target_intervals: Option<&[TargetInterval]>,
    buf_cap: usize,
) -> Result<(Vec<(u32, PackedWindowBuffer)>, IoCounters)> {
    read_sample_sub_region_inner(
        sample,
        contig_name,
        sub_start,
        sub_end,
        window_size,
        target_intervals,
        buf_cap,
        true,
    )
}

#[allow(clippy::too_many_arguments)]
fn read_sample_sub_region_inner(
    sample: &SampleDataset,
    contig_name: &str,
    sub_start: u32,
    sub_end: u32,
    window_size: u32,
    target_intervals: Option<&[TargetInterval]>,
    buf_cap: usize,
    expand_to_windows: bool,
) -> Result<(Vec<(u32, PackedWindowBuffer)>, IoCounters)> {
    let fetch_targets = target_intervals.map(|intervals| {
        if expand_to_windows {
            expand_target_intervals_to_windows(intervals, sub_start, sub_end, window_size)
        } else {
            clamp_target_intervals_for_fetch(intervals, sub_start, sub_end)
        }
    });
    let target_intervals = fetch_targets.as_deref();
    let (chunks, effective_end) = match target_intervals {
        None => (
            sample.index.query_chunks(contig_name, sub_start, sub_end)?,
            sub_end,
        ),
        Some(intervals) => {
            if intervals.is_empty() {
                return Ok((Vec::new(), IoCounters::default()));
            }
            let (query_intervals, max_end) = coalesce_intervals_for_tabix(intervals);
            let mut all_chunks = Vec::new();
            for qiv in query_intervals {
                let sub = sample.index.query_chunks(contig_name, qiv.start, qiv.end)?;
                all_chunks.extend(sub);
            }
            (coalesce_chunks(&mut all_chunks), max_end.min(sub_end))
        }
    };
    if chunks.is_empty() {
        return Ok((Vec::new(), IoCounters::default()));
    }

    let pread_reader = PreadFileReader::from_sample_with_options(sample, buf_cap)?;
    let mut reader = FastBgzfReader::new(pread_reader);
    let mut packer = RegionWindowPacker::new(sub_start, sub_end, window_size);
    let mut line_buf: Vec<u8> = Vec::with_capacity(512);
    let contig_bytes = contig_name.as_bytes();
    let mut contig_with_tab = Vec::with_capacity(contig_bytes.len() + 1);
    contig_with_tab.extend_from_slice(contig_bytes);
    contig_with_tab.push(b'\t');
    let mut parser_state = SampleParserState::with_allow_vcf(sample.allow_vcf);

    // Track the highest virtual position already consumed so coalesced or adjacent chunks
    // never re-parse a line that crossed a chunk boundary.
    let mut highest_vpos: Option<VirtualPosition> = None;
    let mut saw_target_contig = false;

    let read_res: Result<()> = (|| {
        'chunks: for chunk in chunks {
            if let Some(prev_vpos) = highest_vpos {
                if prev_vpos >= chunk.end() {
                    continue;
                }
                if chunk.start() > prev_vpos {
                    reader.seek(chunk.start())?;
                }
            } else {
                reader.seek(chunk.start())?;
            }

            let (chunk_end_cpos, chunk_end_upos): (u64, u16) = chunk.end().into();
            while !line_buf.is_empty() || reader.virtual_position() < chunk.end() {
                let (avail, base_vpos) = reader.fill_buf_with_vpos()?;
                if avail.is_empty() {
                    if !line_buf.is_empty() {
                        line_buf.push(b'\n');
                        let stop = dispatch_indexed_line_with_eol(
                            &line_buf,
                            &contig_with_tab,
                            effective_end,
                            &mut saw_target_contig,
                            &mut parser_state,
                            &mut packer,
                            target_intervals,
                        )?;
                        line_buf.clear();
                        if stop {
                            break 'chunks;
                        }
                    }
                    break;
                }

                let (base_cpos, base_upos): (u64, u16) = base_vpos.into();
                let start_limit = if base_cpos < chunk_end_cpos {
                    usize::MAX
                } else if base_cpos == chunk_end_cpos {
                    usize::from(chunk_end_upos).saturating_sub(usize::from(base_upos))
                } else {
                    0
                };

                let mut pos = 0usize;
                if !line_buf.is_empty() {
                    if let Some(nl_idx) = memchr::memchr(b'\n', avail) {
                        line_buf.extend_from_slice(&avail[..=nl_idx]);
                        pos = nl_idx + 1;
                        let stop = dispatch_indexed_line_with_eol(
                            &line_buf,
                            &contig_with_tab,
                            effective_end,
                            &mut saw_target_contig,
                            &mut parser_state,
                            &mut packer,
                            target_intervals,
                        )?;
                        line_buf.clear();
                        if stop {
                            reader.consume(pos);
                            break 'chunks;
                        }
                    } else {
                        line_buf.extend_from_slice(avail);
                        let len = avail.len();
                        reader.consume(len);
                        continue;
                    }
                }

                if pos >= start_limit {
                    reader.consume(pos);
                    break;
                }

                let mut stopped = false;
                if let Some(rel_last_nl) = memchr::memrchr(b'\n', &avail[pos..]) {
                    let block_end = pos + rel_last_nl + 1;
                    let block = &avail[..block_end];
                    let mut cur = pos;
                    while cur < block_end && cur < start_limit {
                        if let Some(after_chrom) =
                            strip_contig_tab_fast(&block[cur..], &contig_with_tab)
                        {
                            saw_target_contig = true;
                            let (stop, consumed) =
                                match parse_fast_after_chrom_eol(after_chrom, &parser_state)? {
                                    FastStreamParse::RefBlock { block: rb, consumed } => (
                                        push_indexed_ref_block(
                                            rb,
                                            effective_end,
                                            &mut packer,
                                            target_intervals,
                                        ),
                                        consumed,
                                    ),
                                    FastStreamParse::NeedSlowPath {
                                        pos: rec_pos,
                                        after_pos_offset,
                                        canonical_sample,
                                    } => handle_slow_indexed_eol(
                                        after_chrom,
                                        rec_pos,
                                        after_pos_offset,
                                        canonical_sample,
                                        &mut parser_state,
                                        effective_end,
                                        &mut packer,
                                        target_intervals,
                                    )?,
                                };
                            cur += contig_with_tab.len() + consumed;
                            if stop {
                                stopped = true;
                                break;
                            }
                            continue;
                        }

                        let rel_nl = memchr::memchr(b'\n', &block[cur..]).unwrap();
                        let raw_line = &block[cur..cur + rel_nl];
                        cur += rel_nl + 1;
                        if !raw_line.is_empty()
                            && raw_line[0] != b'#'
                            && find_byte(raw_line, b'\t').is_some()
                            && saw_target_contig
                        {
                            stopped = true;
                            break;
                        }
                    }
                    pos = cur;
                }

                if stopped {
                    reader.consume(pos);
                    break 'chunks;
                }
                if pos >= start_limit {
                    reader.consume(pos);
                    break;
                }
                if pos < avail.len() {
                    line_buf.extend_from_slice(&avail[pos..]);
                }
                let avail_len = avail.len();
                reader.consume(avail_len);
            }
            highest_vpos = Some(reader.virtual_position());
        }
        Ok(())
    })();
    read_res.with_context(|| {
        format!(
            "in sample '{}' ({})",
            sample.sample_name,
            sample.vcf_path.display()
        )
    })?;

    let counters = reader.get_mut().take_counters();
    Ok((packer.into_non_empty_windows(), counters))
}

enum PendingRecord {
    RefBlock {
        chrom: String,
        block: RefBlock,
    },
    Variant {
        chrom: String,
        record: VariantRecord,
    },
}

const CONSUMER_CV_STRIPES: usize = 64;
const MIN_EWMA_BATCH_BYTES: usize = 16 * 1024;

/// Maximum compressed byte gap bridged when coalescing adjacent `.tbi`/`.csi` target spans
/// for sequential `RingPrefetcher` streaming (`256 KiB` avoids multi-megabyte BGZF read and
/// inflate amplification across parent-bin or inter-slice gaps while still coalescing nearby
/// intervals).
pub const STREAM_SPAN_COALESCE_GAP_BYTES: u64 = 256 * 1024;

/// Per-sample BGZF stream span `[start_vpos, end_vpos)` for forward-only `RingPrefetcher`
/// target streaming.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SampleStreamBounds {
    pub start_vpos: VirtualPosition,
    pub end_vpos: VirtualPosition,
}

impl SampleStreamBounds {
    /// Returns the conservative compressed byte offset upper bound derived directly from
    /// `self.end_vpos`, ensuring `end_vpos` and its byte ceiling can never drift apart.
    #[inline]
    pub fn conservative_end_offset(self) -> u64 {
        let (end_cpos, end_upos): (u64, u16) = self.end_vpos.into();
        if end_upos == 0 {
            end_cpos
        } else {
            end_cpos.saturating_add(FAST_BGZF_MAX_ISIZE as u64)
        }
    }
}

/// Plans sorted, disjoint, forward-only BGZF spans per sample across `macro_regions` (which are
/// already ordered by cohort VCF contig and coordinate order), coalescing spans separated by at
/// most `coalesce_gap_bytes` so nearby targets share sequential reads while distant gaps jump.
pub fn plan_sample_stream_spans(
    samples: &[SampleDataset],
    macro_regions: &[MacroRegion],
    coalesce_gap_bytes: u64,
) -> Result<Vec<Vec<SampleStreamBounds>>> {
    if samples.is_empty() {
        return Ok(Vec::new());
    }
    let mut query_plan: Vec<(&str, u32, u32)> = Vec::new();
    for region in macro_regions {
        for (_, sub_start, sub_end) in region.active_window_sub_ranges() {
            if let Some(last) = query_plan.last_mut()
                && last.0 == region.contig_name.as_str()
                && sub_start <= last.2.saturating_add(TABIX_MIN_BIN_WIDTH)
            {
                last.2 = last.2.max(sub_end);
            } else {
                query_plan.push((region.contig_name.as_str(), sub_start, sub_end));
            }
        }
    }
    if query_plan.is_empty() {
        return Ok(vec![Vec::new(); samples.len()]);
    }

    samples
        .par_iter()
        .map(|sample| -> Result<Vec<SampleStreamBounds>> {
            let mut spans: Vec<SampleStreamBounds> = Vec::new();
            for &(contig_name, q_start, q_end) in &query_plan {
                for chunk in sample.index.query_chunks(contig_name, q_start, q_end)? {
                    if chunk.start() >= chunk.end() {
                        continue;
                    }
                    spans.push(SampleStreamBounds {
                        start_vpos: chunk.start(),
                        end_vpos: chunk.end(),
                    });
                }
            }
            if spans.len() > 1 {
                spans.sort_unstable_by_key(|s| {
                    let (sc, _): (u64, u16) = s.start_vpos.into();
                    (sc, s.start_vpos)
                });
                let mut write_idx = 0usize;
                for read_idx in 1..spans.len() {
                    let next = spans[read_idx];
                    let (next_sc, _): (u64, u16) = next.start_vpos.into();
                    let cur = &mut spans[write_idx];
                    if next_sc
                        <= cur
                            .conservative_end_offset()
                            .saturating_add(coalesce_gap_bytes)
                    {
                        if next.end_vpos > cur.end_vpos {
                            cur.end_vpos = next.end_vpos;
                        }
                    } else {
                        write_idx += 1;
                        spans[write_idx] = next;
                    }
                }
                spans.truncate(write_idx + 1);
            }
            Ok(spans)
        })
        .collect()
}

struct ReadyBlock {
    buf: Vec<u8>,
    len: usize,
    pread_ns: u64,
}

struct RingSlot {
    file: Option<Arc<File>>,
    spans: Option<Arc<[SampleStreamBounds]>>,
    cur_span_idx: usize,
    cur_span_end: u64,
    ready: VecDeque<ReadyBlock>,
    ready_bytes: usize,
    cur_rem_bytes: usize,
    ewma_batch_bytes: usize,
    next_offset: u64,
    last_dropped_offset: u64,
    heap_gen: u32,
    inflight: bool,
    waiting_consumer: bool,
    urgent: bool,
    in_waiting_queue: bool,
    in_urgent_queue: bool,
    batch_watched: bool,
    eof: bool,
    closed: bool,
    error: Option<io::Error>,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct RingReaderStats {
    pub pread_calls: u64,
    pub pread_bytes: u64,
    pub pread_ns: u64,
}

struct RingScheduler {
    slots: Vec<RingSlot>,
    free_bufs: Vec<Vec<u8>>,
    max_free_bufs: usize,
    max_blocks_per_slot: usize,
    block_size: usize,
    drop_interval: u64,
    waiting_queue: VecDeque<usize>,
    urgent_queue: VecDeque<usize>,
    prefetch_heap: BinaryHeap<Reverse<(u32, usize, u32)>>,
    waiting_consumers: usize,
    batch_waiters: usize,
    inflight_reads: usize,
    active_limit: usize,
    max_limit: usize,
    limit_epoch: u64,
    epoch_pread_calls: u64,
    epoch_pread_bytes: u64,
    epoch_pread_ns: u64,
    shutdown: bool,
}

impl RingScheduler {
    #[inline]
    fn recycle_buf(&mut self, buf: Vec<u8>) {
        if !buf.is_empty() && self.free_bufs.len() < self.max_free_bufs {
            self.free_bufs.push(buf);
        }
    }

    #[inline]
    fn runway_score(slot: &RingSlot) -> u32 {
        let total = slot.cur_rem_bytes.saturating_add(slot.ready_bytes) as u64;
        let denom = slot.ewma_batch_bytes.max(MIN_EWMA_BATCH_BYTES) as u64;
        (total.saturating_mul(1024) / denom).min(u32::MAX as u64) as u32
    }

    #[inline]
    fn is_slot_eligible(&self, idx: usize) -> bool {
        let slot = &self.slots[idx];
        !slot.closed
            && !slot.eof
            && !slot.inflight
            && slot.error.is_none()
            && slot.file.is_some()
            && slot.ready.len() < self.max_blocks_per_slot
    }

    #[inline]
    fn enqueue_eligible(&mut self, idx: usize) {
        if !self.is_slot_eligible(idx) {
            return;
        }
        let slot = &mut self.slots[idx];
        slot.heap_gen = slot.heap_gen.wrapping_add(1);
        let score = Self::runway_score(slot);
        let slot_gen = slot.heap_gen;
        self.prefetch_heap.push(Reverse((score, idx, slot_gen)));
        if self.prefetch_heap.len() > self.slots.len().saturating_mul(4).max(64) {
            self.rebuild_heap();
        }
    }

    fn rebuild_heap(&mut self) {
        let mut entries = Vec::with_capacity(self.slots.len());
        for idx in 0..self.slots.len() {
            if self.is_slot_eligible(idx) {
                let slot = &mut self.slots[idx];
                slot.heap_gen = slot.heap_gen.wrapping_add(1);
                let score = Self::runway_score(slot);
                entries.push(Reverse((score, idx, slot.heap_gen)));
            }
        }
        self.prefetch_heap = BinaryHeap::from(entries);
    }

    /// Picks the next eligible slot using 3-tier priority:
    /// 1) slots with a consumer thread actively stalled in `refill_buf`,
    /// 2) slots marked `urgent` for the current wave/batch,
    /// 3) lowest-runway slot (`(cur_rem + ready_bytes) / ewma_batch_bytes`) from the min-heap.
    fn pick_next_slot(&mut self) -> Option<usize> {
        while let Some(idx) = self.waiting_queue.pop_front() {
            self.slots[idx].in_waiting_queue = false;
            if self.slots[idx].waiting_consumer && self.is_slot_eligible(idx) {
                return Some(idx);
            }
        }
        while let Some(idx) = self.urgent_queue.pop_front() {
            self.slots[idx].in_urgent_queue = false;
            if self.slots[idx].urgent && self.is_slot_eligible(idx) {
                return Some(idx);
            }
        }
        while let Some(Reverse((_, idx, slot_gen))) = self.prefetch_heap.pop() {
            if self.slots[idx].heap_gen == slot_gen && self.is_slot_eligible(idx) {
                return Some(idx);
            }
        }
        None
    }
}

struct RingPrefetcherShared {
    state: Mutex<RingScheduler>,
    sample_spans: Option<Vec<Arc<[SampleStreamBounds]>>>,
    slot_ready_bytes: Vec<AtomicUsize>,
    slot_done: Vec<AtomicBool>,
    reader_cv: Condvar,
    consumer_cvs: [Condvar; CONSUMER_CV_STRIPES],
    batch_wait_cv: Condvar,
}

/// Asynchronous multi-sample ring-buffer prefetcher that keeps fixed-size
/// sequential OS reads in flight ahead of BGZF decompression so workers rarely stall on Lustre.
pub struct RingPrefetcher {
    shared: Arc<RingPrefetcherShared>,
    max_limit: usize,
    handles: Mutex<Vec<JoinHandle<()>>>,
}

impl RingPrefetcher {
    pub fn new(
        samples: &[SampleDataset],
        block_size: usize,
        max_blocks_per_slot: usize,
        reader_threads: usize,
    ) -> Result<Self> {
        Self::new_with_concurrency(
            samples,
            block_size,
            max_blocks_per_slot,
            reader_threads,
            reader_threads,
        )
    }

    pub fn new_with_concurrency(
        samples: &[SampleDataset],
        block_size: usize,
        max_blocks_per_slot: usize,
        initial_readers: usize,
        max_readers: usize,
    ) -> Result<Self> {
        Self::new_with_spans(
            samples,
            block_size,
            max_blocks_per_slot,
            initial_readers,
            max_readers,
            None,
        )
    }

    pub fn new_with_spans(
        samples: &[SampleDataset],
        block_size: usize,
        max_blocks_per_slot: usize,
        initial_readers: usize,
        max_readers: usize,
        sample_spans: Option<&[Vec<SampleStreamBounds>]>,
    ) -> Result<Self> {
        if let Some(sp) = sample_spans {
            assert_eq!(
                sp.len(),
                samples.len(),
                "sample_spans length must match samples"
            );
        }
        let shared_spans: Option<Vec<Arc<[SampleStreamBounds]>>> =
            sample_spans.map(|all| all.iter().map(|v| Arc::from(v.as_slice())).collect());
        let block_size = block_size.max(4096);
        let max_blocks_per_slot = max_blocks_per_slot.max(1);
        let init_ewma_bytes = (block_size / 4).max(MIN_EWMA_BATCH_BYTES);
        let drop_interval = adaptive_input_drop_interval(block_size);

        let mut active_files = 0usize;
        let mut slots = Vec::with_capacity(samples.len());
        let mut slot_done = Vec::with_capacity(samples.len());
        for (i, s) in samples.iter().enumerate() {
            let (spans_arc, start_offset, cur_span_end, initially_done) =
                match shared_spans.as_ref() {
                    None => (None, 0u64, u64::MAX, s.file.is_none()),
                    Some(all) => {
                        let sp = Arc::clone(&all[i]);
                        if s.file.is_none() || sp.is_empty() {
                            (Some(sp), 0u64, 0u64, true)
                        } else {
                            let (sc, _): (u64, u16) = sp[0].start_vpos.into();
                            let end_off = sp[0].conservative_end_offset();
                            (Some(sp), sc, end_off, sc >= end_off)
                        }
                    }
                };
            if !initially_done {
                active_files += 1;
            }
            slots.push(RingSlot {
                file: s.file.clone(),
                spans: spans_arc,
                cur_span_idx: 0,
                cur_span_end,
                ready: VecDeque::with_capacity(max_blocks_per_slot),
                ready_bytes: 0,
                cur_rem_bytes: 0,
                ewma_batch_bytes: init_ewma_bytes,
                next_offset: start_offset,
                last_dropped_offset: start_offset,
                heap_gen: 0,
                inflight: false,
                waiting_consumer: false,
                urgent: false,
                in_waiting_queue: false,
                in_urgent_queue: false,
                batch_watched: false,
                eof: initially_done,
                closed: s.file.is_none(),
                error: None,
            });
            slot_done.push(AtomicBool::new(initially_done));
        }

        let max_readers = max_readers.max(initial_readers).min(active_files);
        let active_limit = if active_files == 0 {
            0
        } else {
            initial_readers.min(max_readers).max(1)
        };
        let slot_ready_bytes: Vec<AtomicUsize> =
            (0..samples.len()).map(|_| AtomicUsize::new(0)).collect();
        let max_ring_blocks = active_files.saturating_mul(max_blocks_per_slot).max(16);
        let byte_budget_bufs = (256 * 1024 * 1024 / block_size).clamp(16, 256);
        let max_free_bufs = active_limit
            .saturating_mul(4)
            .max(active_files / 2)
            .min(byte_budget_bufs)
            .max(16)
            .min(max_ring_blocks);

        let mut scheduler = RingScheduler {
            slots,
            free_bufs: Vec::with_capacity(max_free_bufs),
            max_free_bufs,
            max_blocks_per_slot,
            block_size,
            drop_interval,
            waiting_queue: VecDeque::new(),
            urgent_queue: VecDeque::new(),
            prefetch_heap: BinaryHeap::with_capacity(samples.len()),
            waiting_consumers: 0,
            batch_waiters: 0,
            inflight_reads: 0,
            active_limit,
            max_limit: max_readers,
            limit_epoch: 0,
            epoch_pread_calls: 0,
            epoch_pread_bytes: 0,
            epoch_pread_ns: 0,
            shutdown: false,
        };
        scheduler.rebuild_heap();

        let shared = Arc::new(RingPrefetcherShared {
            state: Mutex::new(scheduler),
            sample_spans: shared_spans,
            slot_ready_bytes,
            slot_done,
            reader_cv: Condvar::new(),
            consumer_cvs: std::array::from_fn(|_| Condvar::new()),
            batch_wait_cv: Condvar::new(),
        });

        let mut handles = Vec::with_capacity(active_limit);
        for i in 0..active_limit {
            let shared_ref = Arc::clone(&shared);
            let handle = std::thread::Builder::new()
                .name(format!("globster-rd-{i}"))
                .spawn(move || Self::reader_loop(shared_ref))
                .with_context(|| format!("failed spawning async ring reader thread {i}"))?;
            handles.push(handle);
        }

        Ok(Self {
            shared,
            max_limit: max_readers,
            handles: Mutex::new(handles),
        })
    }

    pub fn active_reader_limit(&self) -> usize {
        self.shared.state.lock().unwrap().active_limit
    }

    pub fn spawned_reader_threads(&self) -> usize {
        self.handles.lock().unwrap().len()
    }

    pub fn set_active_reader_limit(&self, new_limit: usize) -> usize {
        let mut target = if self.max_limit == 0 {
            0
        } else {
            new_limit.clamp(1, self.max_limit)
        };
        if target > 0 {
            let mut handles = self.handles.lock().unwrap();
            while handles.len() < target {
                let idx = handles.len();
                let shared_ref = Arc::clone(&self.shared);
                match std::thread::Builder::new()
                    .name(format!("globster-rd-{idx}"))
                    .spawn(move || Self::reader_loop(shared_ref))
                {
                    Ok(handle) => handles.push(handle),
                    Err(_) => {
                        target = handles.len();
                        break;
                    }
                }
            }
        }
        let mut sched = self.shared.state.lock().unwrap();
        let final_target = if sched.max_limit == 0 {
            0
        } else {
            target.clamp(1, sched.max_limit)
        };
        let changed = final_target != sched.active_limit;
        let increased = final_target > sched.active_limit;
        sched.active_limit = final_target;
        if changed {
            sched.limit_epoch = sched.limit_epoch.wrapping_add(1);
            sched.epoch_pread_calls = 0;
            sched.epoch_pread_bytes = 0;
            sched.epoch_pread_ns = 0;
        }
        if increased {
            self.shared.reader_cv.notify_all();
        }
        final_target
    }

    pub fn take_reader_stats(&self) -> RingReaderStats {
        let mut sched = self.shared.state.lock().unwrap();
        let stats = RingReaderStats {
            pread_calls: sched.epoch_pread_calls,
            pread_bytes: sched.epoch_pread_bytes,
            pread_ns: sched.epoch_pread_ns,
        };
        sched.epoch_pread_calls = 0;
        sched.epoch_pread_bytes = 0;
        sched.epoch_pread_ns = 0;
        stats
    }

    fn reader_loop(shared: Arc<RingPrefetcherShared>) {
        loop {
            let (
                slot_idx,
                file,
                offset,
                mut last_dropped,
                maybe_buf,
                read_len,
                drop_interval,
                read_epoch,
            ) = {
                let mut sched = shared.state.lock().unwrap();
                loop {
                    if sched.shutdown {
                        return;
                    }
                    if sched.inflight_reads < sched.active_limit
                        && let Some(idx) = sched.pick_next_slot()
                    {
                        let block_size = sched.block_size;
                        let drop_interval = sched.drop_interval;
                        let read_epoch = sched.limit_epoch;
                        let read_len = {
                            let slot = &sched.slots[idx];
                            let mut len = slot
                                .cur_span_end
                                .saturating_sub(slot.next_offset)
                                .min(block_size as u64) as usize;
                            if let Some(ref spans) = slot.spans
                                && let Some(b) = spans.get(slot.cur_span_idx)
                            {
                                let (end_cpos, end_upos): (u64, u16) = b.end_vpos.into();
                                let next_end = slot.next_offset.saturating_add(len as u64);
                                if end_upos > 0
                                    && slot.next_offset < end_cpos
                                    && next_end > end_cpos
                                    && next_end < end_cpos.saturating_add(FAST_BGZF_HEADER_SIZE as u64)
                                {
                                    len = (end_cpos - slot.next_offset) as usize;
                                }
                            }
                            len
                        };
                        if read_len == 0 {
                            let slot = &mut sched.slots[idx];
                            let done = if let Some(spans) = slot.spans.as_deref() {
                                slot.cur_span_idx += 1;
                                if let Some(next_b) = spans.get(slot.cur_span_idx) {
                                    let (sc, _): (u64, u16) = next_b.start_vpos.into();
                                    slot.next_offset = sc;
                                    slot.cur_span_end = next_b.conservative_end_offset();
                                    slot.last_dropped_offset = sc;
                                    false
                                } else {
                                    true
                                }
                            } else {
                                true
                            };
                            if done {
                                slot.eof = true;
                                let waiting = slot.waiting_consumer;
                                let watched = slot.batch_watched;
                                shared.slot_done[idx].store(true, Ordering::Release);
                                if waiting {
                                    shared.consumer_cvs[idx & (CONSUMER_CV_STRIPES - 1)].notify_all();
                                }
                                if sched.batch_waiters > 0 && watched {
                                    shared.batch_wait_cv.notify_all();
                                }
                            } else {
                                sched.enqueue_eligible(idx);
                            }
                            continue;
                        }
                        sched.inflight_reads += 1;
                        let maybe_buf = sched.free_bufs.pop();
                        let slot = &mut sched.slots[idx];
                        slot.inflight = true;
                        slot.urgent = false;
                        let file = slot.file.as_ref().unwrap().clone();
                        let offset = slot.next_offset;
                        let last_dropped = slot.last_dropped_offset;
                        break (
                            idx,
                            file,
                            offset,
                            last_dropped,
                            maybe_buf,
                            read_len,
                            drop_interval,
                            read_epoch,
                        );
                    }
                    sched = shared.reader_cv.wait(sched).unwrap();
                }
            };

            let mut buf = maybe_buf.unwrap_or_else(|| vec![0u8; read_len]);
            if buf.len() < read_len {
                buf.resize(read_len, 0);
            }

            let t_io = Instant::now();
            #[cfg(unix)]
            let read_res = pread_fill(&file, &mut buf[..read_len], offset);
            #[cfg(not(unix))]
            let read_res = {
                let mut f = &*file;
                f.seek(SeekFrom::Start(offset))
                    .and_then(|_| read_fill(&mut f, &mut buf[..read_len]))
            };
            let pread_ns = t_io.elapsed().as_nanos() as u64;
            if let Ok(n) = &read_res {
                maybe_drop_sequential_input_cache(&file, &mut last_dropped, offset, *n, drop_interval);
            }

            let mut sched = shared.state.lock().unwrap();
            sched.inflight_reads = sched.inflight_reads.saturating_sub(1);
            let shutting_down = sched.shutdown;
            let closed = sched.slots[slot_idx].closed;
            sched.slots[slot_idx].inflight = false;

            if shutting_down || closed {
                sched.recycle_buf(buf);
                if shutting_down {
                    return;
                }
                if sched.batch_waiters > 0 && sched.slots[slot_idx].batch_watched {
                    shared.batch_wait_cv.notify_all();
                }
                continue;
            }

            sched.slots[slot_idx].last_dropped_offset = last_dropped;
            match read_res {
                Ok(0) => {
                    sched.slots[slot_idx].eof = true;
                    shared.slot_done[slot_idx].store(true, Ordering::Release);
                    sched.recycle_buf(buf);
                }
                Ok(mut n) => {
                    let slot = &mut sched.slots[slot_idx];
                    if let Some(spans) = slot.spans.as_deref()
                        && let Some(b) = spans.get(slot.cur_span_idx)
                    {
                        let (end_cpos, end_upos): (u64, u16) = b.end_vpos.into();
                        if end_upos > 0 && offset <= end_cpos {
                            let read_end = offset + (n as u64);
                            if read_end >= end_cpos + (FAST_BGZF_HEADER_SIZE as u64) {
                                let hdr_off = (end_cpos - offset) as usize;
                                if is_valid_bgzf_header(
                                    &buf[hdr_off..hdr_off + FAST_BGZF_HEADER_SIZE],
                                ) {
                                    let bsize =
                                        u16::from_le_bytes([buf[hdr_off + 16], buf[hdr_off + 17]]);
                                    let exact_end = end_cpos + u64::from(bsize) + 1;
                                    slot.cur_span_end = exact_end;
                                    if read_end > exact_end {
                                        n = (exact_end - offset) as usize;
                                    }
                                }
                            } else if offset < end_cpos && read_end > end_cpos {
                                n = (end_cpos - offset) as usize;
                            }
                        }
                    }
                    slot.next_offset += n as u64;
                    slot.ready_bytes += n;
                    slot.ready.push_back(ReadyBlock {
                        buf,
                        len: n,
                        pread_ns,
                    });
                    shared.slot_ready_bytes[slot_idx].fetch_add(n, Ordering::Release);
                    if slot.next_offset >= slot.cur_span_end {
                        if let Some(spans) = slot.spans.as_deref() {
                            slot.cur_span_idx += 1;
                            if let Some(next_b) = spans.get(slot.cur_span_idx) {
                                let (sc, _): (u64, u16) = next_b.start_vpos.into();
                                slot.next_offset = sc;
                                slot.cur_span_end = next_b.conservative_end_offset();
                                slot.last_dropped_offset = sc;
                            } else {
                                slot.eof = true;
                                shared.slot_done[slot_idx].store(true, Ordering::Release);
                            }
                        } else {
                            slot.eof = true;
                            shared.slot_done[slot_idx].store(true, Ordering::Release);
                        }
                    }
                    if read_epoch == sched.limit_epoch {
                        sched.epoch_pread_calls += 1;
                        sched.epoch_pread_bytes += n as u64;
                        sched.epoch_pread_ns += pread_ns;
                    }
                }
                Err(e) => {
                    sched.slots[slot_idx].error = Some(e);
                    shared.slot_done[slot_idx].store(true, Ordering::Release);
                    sched.recycle_buf(buf);
                }
            }

            if sched.slots[slot_idx].waiting_consumer {
                shared.consumer_cvs[slot_idx & (CONSUMER_CV_STRIPES - 1)].notify_all();
            }
            if sched.batch_waiters > 0 && sched.slots[slot_idx].batch_watched {
                shared.batch_wait_cv.notify_all();
            }
            sched.enqueue_eligible(slot_idx);
        }
    }

    #[inline]
    pub fn slot_buffered_bytes(&self, sample_idx: usize) -> usize {
        self.shared
            .slot_ready_bytes
            .get(sample_idx)
            .map_or(0, |a| a.load(Ordering::Acquire))
    }

    #[inline]
    pub fn slot_has_ready_or_done(&self, sample_idx: usize) -> bool {
        let ready = self
            .shared
            .slot_ready_bytes
            .get(sample_idx)
            .is_some_and(|a| a.load(Ordering::Acquire) > 0);
        if ready {
            return true;
        }
        self.shared
            .slot_done
            .get(sample_idx)
            .is_some_and(|a| a.load(Ordering::Acquire))
    }

    pub fn update_batch_hints(&self, hints: &[(usize, usize, usize)]) {
        if hints.is_empty() {
            return;
        }
        let mut sched = self.shared.state.lock().unwrap();
        for &(idx, cur_rem_bytes, expected_batch_bytes) in hints {
            if let Some(slot) = sched.slots.get_mut(idx) {
                slot.cur_rem_bytes = cur_rem_bytes;
                if expected_batch_bytes > 0 {
                    slot.ewma_batch_bytes = expected_batch_bytes.max(MIN_EWMA_BATCH_BYTES);
                }
            }
        }
        sched.rebuild_heap();
        self.shared.reader_cv.notify_all();
    }

    pub fn mark_urgent(&self, indices: &[usize]) {
        if indices.is_empty() {
            return;
        }
        let mut sched = self.shared.state.lock().unwrap();
        let mut pushed = false;
        for &idx in indices {
            if idx < sched.slots.len()
                && sched.slots[idx].ready.is_empty()
                && sched.is_slot_eligible(idx)
            {
                let slot = &mut sched.slots[idx];
                slot.urgent = true;
                if !slot.in_urgent_queue {
                    slot.in_urgent_queue = true;
                    sched.urgent_queue.push_back(idx);
                    pushed = true;
                }
            }
        }
        if pushed {
            self.shared.reader_cv.notify_all();
        }
    }

    pub fn wait_for_any_ready(&self, pending_indices: &[usize]) -> Vec<usize> {
        if pending_indices.is_empty() {
            return Vec::new();
        }
        let mut sched = self.shared.state.lock().unwrap();
        let is_slot_ready_or_done = |s: &RingSlot| -> bool {
            !s.ready.is_empty() || s.eof || s.closed || s.error.is_some() || s.file.is_none()
        };

        let mut ready: Vec<usize> = pending_indices
            .iter()
            .copied()
            .filter(|&idx| is_slot_ready_or_done(&sched.slots[idx]))
            .collect();
        if !ready.is_empty() || sched.shutdown {
            return if sched.shutdown && ready.is_empty() {
                pending_indices.to_vec()
            } else {
                ready
            };
        }

        let mut newly_urgent = false;
        for &idx in pending_indices {
            sched.slots[idx].batch_watched = true;
            if sched.is_slot_eligible(idx) {
                let slot = &mut sched.slots[idx];
                slot.urgent = true;
                if !slot.in_urgent_queue {
                    slot.in_urgent_queue = true;
                    sched.urgent_queue.push_back(idx);
                    newly_urgent = true;
                }
            }
        }
        if newly_urgent {
            self.shared.reader_cv.notify_all();
        }
        sched.batch_waiters += 1;

        loop {
            if sched.shutdown {
                ready = pending_indices.to_vec();
                break;
            }
            ready.clear();
            for &idx in pending_indices {
                if is_slot_ready_or_done(&sched.slots[idx]) {
                    ready.push(idx);
                }
            }
            if !ready.is_empty() {
                break;
            }
            sched = self.shared.batch_wait_cv.wait(sched).unwrap();
        }

        sched.batch_waiters -= 1;
        for &idx in pending_indices {
            sched.slots[idx].batch_watched = false;
        }
        ready
    }

    #[inline]
    pub(crate) fn sample_spans(&self, sample_idx: usize) -> Option<Arc<[SampleStreamBounds]>> {
        self.shared
            .sample_spans
            .as_ref()
            .map(|v| Arc::clone(&v[sample_idx]))
    }

    fn open_sample(&self, sample_idx: usize) -> RingSampleReader {
        let initial_seeks = match self.sample_spans(sample_idx) {
            Some(sp) if !sp.is_empty() => {
                let (sc0, _): (u64, u16) = sp[0].start_vpos.into();
                u64::from(sc0 > 0) + (sp.len().saturating_sub(1) as u64)
            }
            _ => 0,
        };
        RingSampleReader {
            shared: Arc::clone(&self.shared),
            slot_idx: sample_idx,
            pos: 0,
            cur_buf: Vec::new(),
            cur_pos: 0,
            cur_len: 0,
            counters: IoCounters {
                seeks: initial_seeks,
                ..IoCounters::default()
            },
        }
    }
}

impl Drop for RingPrefetcher {
    fn drop(&mut self) {
        {
            let mut sched = self.shared.state.lock().unwrap();
            sched.shutdown = true;
            self.shared.reader_cv.notify_all();
            for cv in &self.shared.consumer_cvs {
                cv.notify_all();
            }
            self.shared.batch_wait_cv.notify_all();
        }
        let handles: Vec<JoinHandle<()>> = self.handles.lock().unwrap().drain(..).collect();
        for handle in handles {
            let _ = handle.join();
        }
    }
}

struct RingSampleReader {
    shared: Arc<RingPrefetcherShared>,
    slot_idx: usize,
    pos: u64,
    cur_buf: Vec<u8>,
    cur_pos: usize,
    cur_len: usize,
    counters: IoCounters,
}

impl RingSampleReader {
    #[inline]
    fn take_counters(&mut self) -> IoCounters {
        std::mem::take(&mut self.counters)
    }

    #[inline]
    fn cur_buf_remaining(&self) -> usize {
        self.cur_len.saturating_sub(self.cur_pos)
    }

    #[inline]
    fn pos(&self) -> u64 {
        self.pos
    }

    fn refill_buf(&mut self) -> io::Result<bool> {
        if self.cur_pos < self.cur_len {
            return Ok(true);
        }

        let old_buf = std::mem::take(&mut self.cur_buf);
        self.cur_pos = 0;
        self.cur_len = 0;

        let mut waited_start: Option<Instant> = None;
        let next_block: Option<ReadyBlock> = {
            let mut sched = self.shared.state.lock().unwrap();
            sched.recycle_buf(old_buf);
            loop {
                if let Some(block) = sched.slots[self.slot_idx].ready.pop_front() {
                    sched.slots[self.slot_idx].ready_bytes = sched.slots[self.slot_idx]
                        .ready_bytes
                        .saturating_sub(block.len);
                    sched.slots[self.slot_idx].cur_rem_bytes = block.len;
                    self.shared.slot_ready_bytes[self.slot_idx]
                        .fetch_sub(block.len, Ordering::Release);
                    if sched.is_slot_eligible(self.slot_idx) {
                        sched.enqueue_eligible(self.slot_idx);
                        self.shared.reader_cv.notify_one();
                    }
                    break Ok(Some(block));
                }
                sched.slots[self.slot_idx].cur_rem_bytes = 0;
                if let Some(err) = sched.slots[self.slot_idx].error.take() {
                    sched.slots[self.slot_idx].closed = true;
                    self.shared.slot_done[self.slot_idx].store(true, Ordering::Release);
                    break Err(err);
                }
                if sched.slots[self.slot_idx].eof
                    || sched.slots[self.slot_idx].closed
                    || sched.shutdown
                {
                    break Ok(None);
                }
                if waited_start.is_none() {
                    waited_start = Some(Instant::now());
                }
                sched.slots[self.slot_idx].waiting_consumer = true;
                sched.waiting_consumers += 1;
                if sched.is_slot_eligible(self.slot_idx)
                    && !sched.slots[self.slot_idx].in_waiting_queue
                {
                    sched.slots[self.slot_idx].in_waiting_queue = true;
                    sched.waiting_queue.push_back(self.slot_idx);
                    self.shared.reader_cv.notify_one();
                }
                sched = self.shared.consumer_cvs[self.slot_idx & (CONSUMER_CV_STRIPES - 1)]
                    .wait(sched)
                    .unwrap();
                sched.waiting_consumers -= 1;
                sched.slots[self.slot_idx].waiting_consumer = false;
            }
        }?;

        if let Some(t_w) = waited_start {
            let w = t_w.elapsed().as_nanos() as u64;
            self.counters.wait_ns += w;
            self.counters.io_stall_ns += w;
        }

        let Some(block) = next_block else {
            return Ok(false);
        };
        self.counters.pread_calls += 1;
        self.counters.pread_bytes += block.len as u64;
        self.counters.pread_ns += block.pread_ns;
        self.cur_buf = block.buf;
        self.cur_pos = 0;
        self.cur_len = block.len;
        Ok(true)
    }
}

impl Read for RingSampleReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if !self.refill_buf()? {
            return Ok(0);
        }
        let avail = self.cur_len - self.cur_pos;
        let to_copy = avail.min(out.len());
        out[..to_copy].copy_from_slice(&self.cur_buf[self.cur_pos..self.cur_pos + to_copy]);
        self.cur_pos += to_copy;
        self.pos += to_copy as u64;
        Ok(to_copy)
    }
}

impl BufferedByteSource for RingSampleReader {
    #[inline]
    fn fill_compressed_buf(&mut self) -> io::Result<&[u8]> {
        if !self.refill_buf()? {
            return Ok(&[]);
        }
        Ok(&self.cur_buf[self.cur_pos..self.cur_len])
    }

    #[inline]
    fn consume_compressed(&mut self, amt: usize) {
        let actual = amt.min(self.cur_len.saturating_sub(self.cur_pos));
        self.cur_pos += actual;
        self.pos += actual as u64;
    }
}

impl Seek for RingSampleReader {
    fn seek(&mut self, style: SeekFrom) -> io::Result<u64> {
        match style {
            SeekFrom::Current(0) => Ok(self.pos),
            _ => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "seek unsupported on async ring stream",
            )),
        }
    }
}

impl Drop for RingSampleReader {
    fn drop(&mut self) {
        let old_buf = std::mem::take(&mut self.cur_buf);
        self.cur_pos = 0;
        self.cur_len = 0;
        let mut sched = self.shared.state.lock().unwrap();
        let slot = &mut sched.slots[self.slot_idx];
        slot.waiting_consumer = false;
        slot.urgent = false;
        let was_watched = slot.batch_watched;
        slot.batch_watched = false;
        slot.closed = true;
        slot.ready_bytes = 0;
        slot.cur_rem_bytes = 0;
        let mut drained = std::mem::take(&mut slot.ready);
        while let Some(block) = drained.pop_front() {
            sched.recycle_buf(block.buf);
        }
        sched.recycle_buf(old_buf);
        self.shared.slot_ready_bytes[self.slot_idx].store(0, Ordering::Release);
        self.shared.slot_done[self.slot_idx].store(true, Ordering::Release);
        if was_watched && sched.batch_waiters > 0 {
            self.shared.batch_wait_cv.notify_all();
        }
    }
}

pub(crate) trait BufferedByteSource: Read + Seek {
    fn fill_compressed_buf(&mut self) -> io::Result<&[u8]>;
    fn consume_compressed(&mut self, amt: usize);
}

thread_local! {
    static SIROCCO_DECOMPRESSOR: RefCell<Box<sirocco::inflate::Decoder>> =
        RefCell::new(Box::new(sirocco::inflate::Decoder::new(
            sirocco::Format::Deflate,
        )));
}

const FAST_BGZF_HEADER_SIZE: usize = 18;
const FAST_BGZF_TRAILER_SIZE: usize = 8;
const FAST_BGZF_MIN_FRAME_SIZE: usize = FAST_BGZF_HEADER_SIZE + FAST_BGZF_TRAILER_SIZE;
const FAST_BGZF_MAX_ISIZE: usize = 65_536;

#[inline]
fn is_valid_bgzf_header(src: &[u8]) -> bool {
    src.len() >= FAST_BGZF_HEADER_SIZE
        && src[0..2] == [0x1f, 0x8b]
        && src[2] == 0x08
        && src[3] == 0x04
        && src[10..12] == [0x06, 0x00]
        && src[12..14] == *b"BC"
        && src[14..16] == [0x02, 0x00]
}

pub(crate) fn read_exact_or_eof<R: Read>(
    reader: &mut R,
    buf: &mut [u8],
    eof_msg: &'static str,
) -> io::Result<bool> {
    let mut read = 0usize;
    while read < buf.len() {
        match reader.read(&mut buf[read..]) {
            Ok(0) => {
                if read == 0 {
                    return Ok(false);
                }
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, eof_msg));
            }
            Ok(n) => read += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok(true)
}

#[inline]
fn decode_bgzf_frame_slice(
    frame: &[u8],
    dst_full: &mut [u8; FAST_BGZF_MAX_ISIZE],
) -> io::Result<usize> {
    if frame.len() < FAST_BGZF_MIN_FRAME_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF frame size",
        ));
    }
    let cdata = &frame[FAST_BGZF_HEADER_SIZE..frame.len() - FAST_BGZF_TRAILER_SIZE];
    let trailer = &frame[frame.len() - FAST_BGZF_TRAILER_SIZE..];
    let expected_crc = u32::from_le_bytes(trailer[0..4].try_into().unwrap());
    let isize = u32::from_le_bytes(trailer[4..8].try_into().unwrap()) as usize;
    if isize > FAST_BGZF_MAX_ISIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF ISIZE",
        ));
    }
    let dst = &mut dst_full[..isize];
    let decoded = SIROCCO_DECOMPRESSOR.with(|cell| -> io::Result<usize> {
        let mut dec = cell.borrow_mut();
        let progress = match dec.decompress(cdata, dst, true) {
            Ok(p) => p,
            Err(e) => {
                dec.reset();
                return Err(io::Error::new(io::ErrorKind::InvalidData, e));
            }
        };
        if !progress.done || progress.consumed != cdata.len() {
            dec.reset();
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "incomplete or trailing data in BGZF DEFLATE stream",
            ));
        }
        Ok(progress.output.len())
    })?;
    if decoded != isize {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "decompressed BGZF block size mismatch",
        ));
    }
    if crc32fast::hash(dst) != expected_crc {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BGZF block data checksum mismatch",
        ));
    }
    Ok(isize)
}

/// High-throughput BGZF reader using a zero-copy compressed buffer fast path when a full frame
/// fits inside the source buffer and reusing a single thread-local `sirocco` decompressor.
pub(crate) struct FastBgzfReader<R> {
    inner: R,
    frame_buf: Vec<u8>,
    uncompressed: Box<[u8; FAST_BGZF_MAX_ISIZE]>,
    uncompressed_pos: usize,
    uncompressed_len: usize,
    block_cpos: u64,
    next_cpos: u64,
    spans: Option<(Arc<[SampleStreamBounds]>, usize)>,
}

impl<R: BufferedByteSource> FastBgzfReader<R> {
    pub(crate) fn new(inner: R) -> Self {
        Self {
            inner,
            frame_buf: Vec::with_capacity(65_536),
            uncompressed: Box::new([0u8; FAST_BGZF_MAX_ISIZE]),
            uncompressed_pos: 0,
            uncompressed_len: 0,
            block_cpos: 0,
            next_cpos: 0,
            spans: None,
        }
    }

    pub(crate) fn with_spans(inner: R, spans: Arc<[SampleStreamBounds]>) -> Self {
        let (start_cpos, _): (u64, u16) = spans[0].start_vpos.into();
        Self {
            inner,
            frame_buf: Vec::with_capacity(65_536),
            uncompressed: Box::new([0u8; FAST_BGZF_MAX_ISIZE]),
            uncompressed_pos: 0,
            uncompressed_len: 0,
            block_cpos: start_cpos,
            next_cpos: start_cpos,
            spans: Some((spans, 0)),
        }
    }

    #[inline]
    fn get_ref(&self) -> &R {
        &self.inner
    }

    #[inline]
    pub(crate) fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    #[inline]
    pub(crate) fn virtual_position(&self) -> VirtualPosition {
        if self.uncompressed_pos < self.uncompressed_len {
            VirtualPosition::try_from((self.block_cpos, self.uncompressed_pos as u16))
                .expect("BGZF compressed virtual position overflow")
        } else {
            VirtualPosition::try_from((self.next_cpos, 0))
                .expect("BGZF next virtual position overflow")
        }
    }

    fn read_next_nonempty_block(&mut self) -> io::Result<usize> {
        loop {
            if let Some((ref spans, ref mut idx)) = self.spans {
                while *idx < spans.len() {
                    let (end_cpos, end_upos): (u64, u16) = spans[*idx].end_vpos.into();
                    if self.next_cpos > end_cpos || (self.next_cpos == end_cpos && end_upos == 0) {
                        *idx += 1;
                        if let Some(next_b) = spans.get(*idx) {
                            let (sc, _): (u64, u16) = next_b.start_vpos.into();
                            self.block_cpos = sc;
                            self.next_cpos = sc;
                        }
                    } else {
                        break;
                    }
                }
                if *idx >= spans.len() {
                    self.block_cpos = self.next_cpos;
                    self.uncompressed_pos = 0;
                    self.uncompressed_len = 0;
                    return Ok(0);
                }
            }
            let fast_outcome: Option<(usize, usize)> = {
                let avail = self.inner.fill_compressed_buf()?;
                if avail.is_empty() {
                    self.block_cpos = self.next_cpos;
                    self.uncompressed_pos = 0;
                    self.uncompressed_len = 0;
                    return Ok(0);
                }
                if avail.len() >= FAST_BGZF_HEADER_SIZE {
                    if !is_valid_bgzf_header(&avail[..FAST_BGZF_HEADER_SIZE]) {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "invalid BGZF header",
                        ));
                    }
                    let bsize = u16::from_le_bytes([avail[16], avail[17]]);
                    let block_size = usize::from(bsize) + 1;
                    if block_size < FAST_BGZF_MIN_FRAME_SIZE {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "invalid BGZF frame size",
                        ));
                    }
                    if avail.len() >= block_size {
                        let isize =
                            decode_bgzf_frame_slice(&avail[..block_size], &mut self.uncompressed)?;
                        Some((block_size, isize))
                    } else {
                        None
                    }
                } else {
                    None
                }
            };

            let (block_size, isize) = if let Some((bs, isz)) = fast_outcome {
                self.inner.consume_compressed(bs);
                (bs, isz)
            } else {
                self.frame_buf.resize(FAST_BGZF_HEADER_SIZE, 0);
                if !read_exact_or_eof(
                    &mut self.inner,
                    &mut self.frame_buf[..FAST_BGZF_HEADER_SIZE],
                    "unexpected EOF reading BGZF header",
                )? {
                    self.block_cpos = self.next_cpos;
                    self.uncompressed_pos = 0;
                    self.uncompressed_len = 0;
                    return Ok(0);
                }
                if !is_valid_bgzf_header(&self.frame_buf[..FAST_BGZF_HEADER_SIZE]) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BGZF header",
                    ));
                }
                let bsize = u16::from_le_bytes([self.frame_buf[16], self.frame_buf[17]]);
                let bs = usize::from(bsize) + 1;
                if bs < FAST_BGZF_MIN_FRAME_SIZE {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BGZF frame size",
                    ));
                }
                self.frame_buf.resize(bs, 0);
                self.inner
                    .read_exact(&mut self.frame_buf[FAST_BGZF_HEADER_SIZE..bs])?;
                let isz = decode_bgzf_frame_slice(&self.frame_buf[..bs], &mut self.uncompressed)?;
                (bs, isz)
            };

            self.block_cpos = self.next_cpos;
            self.next_cpos += block_size as u64;
            let (mut start_pos, mut end_len) = (0usize, isize);
            if let Some((ref spans, idx)) = self.spans {
                let b = spans[idx];
                let (start_cpos, start_upos): (u64, u16) = b.start_vpos.into();
                let (end_cpos, end_upos): (u64, u16) = b.end_vpos.into();
                if self.block_cpos == start_cpos {
                    start_pos = usize::from(start_upos);
                }
                if self.block_cpos == end_cpos && end_upos > 0 {
                    end_len = end_len.min(usize::from(end_upos));
                }
            }
            start_pos = start_pos.min(end_len);
            self.uncompressed_pos = start_pos;
            self.uncompressed_len = end_len;
            if start_pos < end_len {
                return Ok(end_len - start_pos);
            }
        }
    }

    #[inline]
    pub(crate) fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.uncompressed_pos >= self.uncompressed_len {
            self.read_next_nonempty_block()?;
        }
        Ok(&self.uncompressed[self.uncompressed_pos..self.uncompressed_len])
    }

    #[inline]
    fn fill_buf_with_vpos(&mut self) -> io::Result<(&[u8], VirtualPosition)> {
        if self.uncompressed_pos >= self.uncompressed_len {
            self.read_next_nonempty_block()?;
        }
        let vpos = self.virtual_position();
        Ok((
            &self.uncompressed[self.uncompressed_pos..self.uncompressed_len],
            vpos,
        ))
    }

    #[inline]
    pub(crate) fn consume(&mut self, amt: usize) {
        self.uncompressed_pos = (self.uncompressed_pos + amt).min(self.uncompressed_len);
    }

    pub(crate) fn seek(&mut self, pos: VirtualPosition) -> io::Result<VirtualPosition> {
        let (cpos, upos) = pos.into();
        self.inner.seek(SeekFrom::Start(cpos))?;
        self.block_cpos = cpos;
        self.next_cpos = cpos;
        self.uncompressed_pos = 0;
        self.uncompressed_len = 0;
        self.spans = None;

        if let Err(e) = self.read_next_nonempty_block() {
            self.block_cpos = cpos;
            self.next_cpos = cpos;
            self.uncompressed_pos = 0;
            self.uncompressed_len = 0;
            return Err(e);
        }

        if usize::from(upos) <= self.uncompressed_len {
            self.uncompressed_pos = usize::from(upos);
        } else {
            return Err(io::Error::from(io::ErrorKind::InvalidInput));
        }
        Ok(pos)
    }
}

impl<R: BufferedByteSource> Read for FastBgzfReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let avail = self.fill_buf()?;
        let n = avail.len().min(buf.len());
        buf[..n].copy_from_slice(&avail[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl<R: BufferedByteSource> BufRead for FastBgzfReader<R> {
    #[inline]
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        FastBgzfReader::fill_buf(self)
    }

    #[inline]
    fn consume(&mut self, amt: usize) {
        FastBgzfReader::consume(self, amt);
    }
}

enum StreamReader {
    Unopened,
    Open(FastBgzfReader<RingSampleReader>),
    Eof,
}

#[inline(always)]
fn strip_contig_tab_fast<'a>(line: &'a [u8], contig_with_tab: &[u8]) -> Option<&'a [u8]> {
    let n = contig_with_tab.len();
    if line.len() < n {
        return None;
    }
    let matched = match n {
        2 => line[0] == contig_with_tab[0] && line[1] == contig_with_tab[1],
        3 => {
            line[0] == contig_with_tab[0]
                && line[1] == contig_with_tab[1]
                && line[2] == contig_with_tab[2]
        }
        4 => line[0..4] == contig_with_tab[0..4],
        5 => line[0..4] == contig_with_tab[0..4] && line[4] == contig_with_tab[4],
        6 => line[0..4] == contig_with_tab[0..4] && line[4..6] == contig_with_tab[4..6],
        7..=8 => line[0..4] == contig_with_tab[0..4] && line[n - 4..n] == contig_with_tab[n - 4..n],
        9..=16 => line[0..8] == contig_with_tab[0..8] && line[n - 8..n] == contig_with_tab[n - 8..n],
        _ => &line[..n] == contig_with_tab,
    };
    if matched { Some(&line[n..]) } else { None }
}

#[cold]
#[inline(never)]
#[optimize(size)]
#[allow(clippy::too_many_arguments)]
fn push_stream_ref_block_boundary(
    rb: RefBlock,
    contig_name: &str,
    sub_start: u32,
    sub_end: u32,
    packer: &mut RegionWindowPacker,
    carryover_ref_blocks: &mut Vec<(String, RefBlock)>,
    pending: &mut Option<PendingRecord>,
) -> bool {
    if rb.start > sub_end {
        *pending = Some(PendingRecord::RefBlock {
            chrom: contig_name.to_string(),
            block: rb,
        });
        return true;
    }
    if rb.end > sub_end {
        carryover_ref_blocks.push((contig_name.to_string(), rb));
    }
    if rb.end >= sub_start {
        packer.push_ref_block(rb);
    }
    false
}

#[inline(always)]
fn push_stream_ref_block(
    rb: RefBlock,
    contig_name: &str,
    sub_start: u32,
    sub_end: u32,
    packer: &mut RegionWindowPacker,
    carryover_ref_blocks: &mut Vec<(String, RefBlock)>,
    pending: &mut Option<PendingRecord>,
) -> bool {
    if rb.start <= sub_end && rb.end <= sub_end {
        if rb.end >= sub_start {
            packer.push_ref_block(rb);
        }
        return false;
    }
    push_stream_ref_block_boundary(
        rb,
        contig_name,
        sub_start,
        sub_end,
        packer,
        carryover_ref_blocks,
        pending,
    )
}

#[cold]
#[inline(never)]
fn push_stream_variant(
    var: VariantRecord,
    contig_name: &str,
    sub_start: u32,
    sub_end: u32,
    packer: &mut RegionWindowPacker,
    carryover_variants: &mut Vec<(String, VariantRecord)>,
    pending: &mut Option<PendingRecord>,
) -> bool {
    if var.pos > sub_end {
        *pending = Some(PendingRecord::Variant {
            chrom: contig_name.to_string(),
            record: var,
        });
        return true;
    }
    let var_end = var.end_pos();
    if var_end > sub_end {
        carryover_variants.push((contig_name.to_string(), var.clone()));
    }
    if var_end >= sub_start {
        packer.push_variant(var);
    }
    false
}

#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn handle_slow_same_contig_eol(
    after_chrom: &[u8],
    pos: u32,
    after_pos_offset: usize,
    canonical_sample: Option<(u32, RefFormatSchema, usize)>,
    parser_state: &mut SampleParserState,
    contig_name: &str,
    sub_start: u32,
    sub_end: u32,
    packer: &mut RegionWindowPacker,
    carryover_ref_blocks: &mut Vec<(String, RefBlock)>,
    carryover_variants: &mut Vec<(String, VariantRecord)>,
    pending: &mut Option<PendingRecord>,
) -> Result<(bool, usize)> {
    match parse_slow_after_pos_eol(after_chrom, pos, after_pos_offset, canonical_sample, parser_state)?
    {
        StreamRecord::RefBlock(rb, consumed) => Ok((
            push_stream_ref_block(
                rb,
                contig_name,
                sub_start,
                sub_end,
                packer,
                carryover_ref_blocks,
                pending,
            ),
            consumed,
        )),
        StreamRecord::Variant(var, consumed) => Ok((
            push_stream_variant(
                var,
                contig_name,
                sub_start,
                sub_end,
                packer,
                carryover_variants,
                pending,
            ),
            consumed,
        )),
    }
}

#[cold]
#[inline(never)]
#[optimize(size)]
fn process_other_contig_stream_line(
    line_slice: &[u8],
    target_rank: usize,
    contig_ranks: &HashMap<&[u8], usize>,
    allow_vcf: bool,
    pending: &mut Option<PendingRecord>,
) -> Result<bool> {
    if line_slice.is_empty() || line_slice[0] == b'#' {
        return Ok(false);
    }
    let Some((chrom, after_chrom)) = line_slice.split_once(|&b| b == b'\t') else {
        return Ok(false);
    };
    if contig_ranks.get(chrom).is_some_and(|&r| r > target_rank)
        && let Some(rec) =
            parse_gvcf_line_after_chrom_with_options(chrom, after_chrom, allow_vcf)?
    {
        let chrom_str = String::from_utf8_lossy(chrom).into_owned();
        *pending = Some(match rec {
            ParsedGvcfRecord::RefBlock { block, .. } => PendingRecord::RefBlock {
                chrom: chrom_str,
                block,
            },
            ParsedGvcfRecord::Variant { record, .. } => PendingRecord::Variant {
                chrom: chrom_str,
                record,
            },
        });
        return Ok(true);
    }
    Ok(false)
}

#[cold]
#[inline(never)]
#[optimize(size)]
#[allow(clippy::too_many_arguments)]
fn dispatch_line_with_eol(
    line_with_nl: &[u8],
    parser_state: &mut SampleParserState,
    contig_name: &str,
    contig_with_tab: &[u8],
    target_rank: usize,
    contig_ranks: &HashMap<&[u8], usize>,
    sub_start: u32,
    sub_end: u32,
    packer: &mut RegionWindowPacker,
    carryover_ref_blocks: &mut Vec<(String, RefBlock)>,
    carryover_variants: &mut Vec<(String, VariantRecord)>,
    pending: &mut Option<PendingRecord>,
) -> Result<bool> {
    if let Some(after_chrom) = strip_contig_tab_fast(line_with_nl, contig_with_tab) {
        return match parse_record_after_chrom_eol(after_chrom, parser_state)? {
            StreamRecord::RefBlock(rb, _) => Ok(push_stream_ref_block(
                rb,
                contig_name,
                sub_start,
                sub_end,
                packer,
                carryover_ref_blocks,
                pending,
            )),
            StreamRecord::Variant(var, _) => Ok(push_stream_variant(
                var,
                contig_name,
                sub_start,
                sub_end,
                packer,
                carryover_variants,
                pending,
            )),
        };
    }
    let raw = &line_with_nl[..line_with_nl.len() - 1];
    let line_slice = raw.strip_suffix(b"\r").unwrap_or(raw);
    process_other_contig_stream_line(
        line_slice,
        target_rank,
        contig_ranks,
        parser_state.allow_vcf,
        pending,
    )
}

/// Persistent sequential BGZF stream cursor per sample for whole-genome passes,
/// avoiding per-batch backward seeks and keeping large stripe-aligned reads forward-only.
pub struct SampleStreamState<'a> {
    sample_idx: usize,
    ring: &'a RingPrefetcher,
    reader: StreamReader,
    last_consumed_pos: u64,
    pending: Option<PendingRecord>,
    carryover_ref_blocks: Vec<(String, RefBlock)>,
    carryover_variants: Vec<(String, VariantRecord)>,
    line_buf: Vec<u8>,
    parser_state: SampleParserState,
    ref_block_cap_hint: usize,
    variant_cap_hint: usize,
}

impl<'a> SampleStreamState<'a> {
    pub fn new(sample_idx: usize, ring: &'a RingPrefetcher) -> Self {
        Self {
            sample_idx,
            ring,
            reader: StreamReader::Unopened,
            last_consumed_pos: 0,
            pending: None,
            carryover_ref_blocks: Vec::new(),
            carryover_variants: Vec::new(),
            line_buf: Vec::with_capacity(512),
            parser_state: SampleParserState::default(),
            ref_block_cap_hint: 0,
            variant_cap_hint: 0,
        }
    }

    #[inline]
    pub fn with_allow_vcf(mut self, allow_vcf: bool) -> Self {
        self.parser_state.allow_vcf = allow_vcf;
        self
    }

    /// Returns true once the underlying compressed stream has reached EOF.
    #[inline]
    pub fn is_eof(&self) -> bool {
        matches!(self.reader, StreamReader::Eof)
    }

    /// Returns remaining compressed bytes in the active `cur_buf` (excluding queued ring blocks).
    #[inline]
    pub fn cur_buf_remaining(&self) -> usize {
        match &self.reader {
            StreamReader::Open(r) => r.get_ref().cur_buf_remaining(),
            StreamReader::Unopened | StreamReader::Eof => 0,
        }
    }

    /// Returns the total compressed byte offset consumed across batches so far.
    #[inline]
    pub fn total_bytes_consumed(&self) -> u64 {
        match &self.reader {
            StreamReader::Open(r) => r.get_ref().pos(),
            StreamReader::Unopened | StreamReader::Eof => self.last_consumed_pos,
        }
    }

    pub fn read_region(
        &mut self,
        contig_name: &str,
        target_rank: usize,
        contig_ranks: &HashMap<&[u8], usize>,
        sub_start: u32,
        sub_end: u32,
        window_size: u32,
    ) -> Result<(Vec<(u32, PackedWindowBuffer)>, IoCounters)> {
        let mut packer = RegionWindowPacker::with_capacity_hints(
            sub_start,
            sub_end,
            window_size,
            self.ref_block_cap_hint,
            self.variant_cap_hint,
        );

        // Step A: Replay carryover records from prior regions that still overlap this window range.
        if !self.carryover_ref_blocks.is_empty() {
            let prev = std::mem::take(&mut self.carryover_ref_blocks);
            for (chrom, rb) in prev {
                if chrom == contig_name {
                    if rb.end >= sub_start {
                        packer.push_ref_block(rb);
                    }
                    if rb.end > sub_end {
                        self.carryover_ref_blocks.push((chrom, rb));
                    }
                }
            }
        }
        if !self.carryover_variants.is_empty() {
            let prev = std::mem::take(&mut self.carryover_variants);
            for (chrom, var) in prev {
                if chrom == contig_name {
                    let var_end = var.end_pos();
                    if var_end >= sub_start {
                        packer.push_variant(var.clone());
                    }
                    if var_end > sub_end {
                        self.carryover_variants.push((chrom, var));
                    }
                }
            }
        }

        // Step B: Inspect single lookahead record left over from the previous read_region call.
        if let Some(pending) = self.pending.take() {
            match pending {
                PendingRecord::RefBlock { chrom, block: rb } => {
                    if chrom == contig_name {
                        if rb.start > sub_end {
                            self.pending = Some(PendingRecord::RefBlock { chrom, block: rb });
                            return Ok((packer.into_non_empty_windows(), IoCounters::default()));
                        }
                        if rb.end > sub_end {
                            self.carryover_ref_blocks.push((chrom, rb));
                        }
                        if rb.end >= sub_start {
                            packer.push_ref_block(rb);
                        }
                    } else if contig_ranks
                        .get(chrom.as_bytes())
                        .is_some_and(|&r| r > target_rank)
                    {
                        self.pending = Some(PendingRecord::RefBlock { chrom, block: rb });
                        return Ok((packer.into_non_empty_windows(), IoCounters::default()));
                    }
                }
                PendingRecord::Variant { chrom, record: var } => {
                    if chrom == contig_name {
                        if var.pos > sub_end {
                            self.pending = Some(PendingRecord::Variant { chrom, record: var });
                            return Ok((packer.into_non_empty_windows(), IoCounters::default()));
                        }
                        let var_end = var.end_pos();
                        if var_end > sub_end {
                            self.carryover_variants.push((chrom, var.clone()));
                        }
                        if var_end >= sub_start {
                            packer.push_variant(var);
                        }
                    } else if contig_ranks
                        .get(chrom.as_bytes())
                        .is_some_and(|&r| r > target_rank)
                    {
                        self.pending = Some(PendingRecord::Variant { chrom, record: var });
                        return Ok((packer.into_non_empty_windows(), IoCounters::default()));
                    }
                }
            }
        }

        // Step C: Open (or reuse) sequential BGZF reader positioned at the next unconsumed line.
        match &self.reader {
            StreamReader::Eof => {
                return Ok((packer.into_non_empty_windows(), IoCounters::default()));
            }
            StreamReader::Unopened => {
                let reader = match self.ring.sample_spans(self.sample_idx) {
                    Some(sp) if sp.is_empty() => {
                        self.reader = StreamReader::Eof;
                        return Ok((packer.into_non_empty_windows(), IoCounters::default()));
                    }
                    Some(sp) => {
                        FastBgzfReader::with_spans(self.ring.open_sample(self.sample_idx), sp)
                    }
                    None => FastBgzfReader::new(self.ring.open_sample(self.sample_idx)),
                };
                self.reader = StreamReader::Open(reader);
            }
            StreamReader::Open(_) => {}
        }

        let StreamReader::Open(reader) = &mut self.reader else {
            unreachable!();
        };

        // Step D: Scan forward sequentially until past `sub_end`, onto a later contig, or EOF.
        let contig_bytes = contig_name.as_bytes();
        let mut stack_contig_tab = [0u8; 64];
        let mut heap_contig_tab = Vec::new();
        let contig_with_tab: &[u8] = if contig_bytes.len() < stack_contig_tab.len() {
            let n = contig_bytes.len();
            stack_contig_tab[..n].copy_from_slice(contig_bytes);
            stack_contig_tab[n] = b'\t';
            &stack_contig_tab[..=n]
        } else {
            heap_contig_tab.reserve(contig_bytes.len() + 1);
            heap_contig_tab.extend_from_slice(contig_bytes);
            heap_contig_tab.push(b'\t');
            &heap_contig_tab
        };
        let mut hit_eof = false;
        loop {
            let avail = reader.fill_buf()?;
            if avail.is_empty() {
                if !self.line_buf.is_empty() {
                    self.line_buf.push(b'\n');
                    let _ = dispatch_line_with_eol(
                        &self.line_buf,
                        &mut self.parser_state,
                        contig_name,
                        contig_with_tab,
                        target_rank,
                        contig_ranks,
                        sub_start,
                        sub_end,
                        &mut packer,
                        &mut self.carryover_ref_blocks,
                        &mut self.carryover_variants,
                        &mut self.pending,
                    )?;
                    self.line_buf.clear();
                }
                hit_eof = true;
                break;
            }

            let mut pos = 0usize;
            if !self.line_buf.is_empty() {
                if let Some(nl_idx) = memchr::memchr(b'\n', avail) {
                    self.line_buf.extend_from_slice(&avail[..=nl_idx]);
                    pos = nl_idx + 1;
                    let stop = dispatch_line_with_eol(
                        &self.line_buf,
                        &mut self.parser_state,
                        contig_name,
                        contig_with_tab,
                        target_rank,
                        contig_ranks,
                        sub_start,
                        sub_end,
                        &mut packer,
                        &mut self.carryover_ref_blocks,
                        &mut self.carryover_variants,
                        &mut self.pending,
                    )?;
                    self.line_buf.clear();
                    if stop {
                        reader.consume(pos);
                        break;
                    }
                } else {
                    self.line_buf.extend_from_slice(avail);
                    let len = avail.len();
                    reader.consume(len);
                    continue;
                }
            }

            let mut stopped = false;
            if let Some(rel_last_nl) = memchr::memrchr(b'\n', &avail[pos..]) {
                let block_end = pos + rel_last_nl + 1;
                let block = &avail[..block_end];
                let mut cur = pos;
                while cur < block_end {
                    if let Some(after_chrom) = strip_contig_tab_fast(&block[cur..], contig_with_tab)
                    {
                        let (stop, consumed) =
                            match parse_fast_after_chrom_eol(after_chrom, &self.parser_state)? {
                                FastStreamParse::RefBlock { block: rb, consumed } => (
                                    push_stream_ref_block(
                                        rb,
                                        contig_name,
                                        sub_start,
                                        sub_end,
                                        &mut packer,
                                        &mut self.carryover_ref_blocks,
                                        &mut self.pending,
                                    ),
                                    consumed,
                                ),
                                FastStreamParse::NeedSlowPath {
                                    pos,
                                    after_pos_offset,
                                    canonical_sample,
                                } => handle_slow_same_contig_eol(
                                    after_chrom,
                                    pos,
                                    after_pos_offset,
                                    canonical_sample,
                                    &mut self.parser_state,
                                    contig_name,
                                    sub_start,
                                    sub_end,
                                    &mut packer,
                                    &mut self.carryover_ref_blocks,
                                    &mut self.carryover_variants,
                                    &mut self.pending,
                                )?,
                            };
                        cur += contig_with_tab.len() + consumed;
                        if stop {
                            stopped = true;
                            break;
                        }
                        continue;
                    }

                    let rel_nl = memchr::memchr(b'\n', &block[cur..]).unwrap();
                    let raw_line = &block[cur..cur + rel_nl];
                    cur += rel_nl + 1;
                    let line_slice = if !raw_line.is_empty() && raw_line[raw_line.len() - 1] == b'\r' {
                        &raw_line[..raw_line.len() - 1]
                    } else {
                        raw_line
                    };
                    if process_other_contig_stream_line(
                        line_slice,
                        target_rank,
                        contig_ranks,
                        self.parser_state.allow_vcf,
                        &mut self.pending,
                    )? {
                        stopped = true;
                        break;
                    }
                }
                pos = cur;
            }

            if stopped {
                reader.consume(pos);
                break;
            }
            if pos < avail.len() {
                self.line_buf.extend_from_slice(&avail[pos..]);
            }
            let avail_len = avail.len();
            reader.consume(avail_len);
        }

        // Step E: Collect I/O counters and retire EOF streams.
        let consumed_pos = reader.get_ref().pos();
        let counters = reader.get_mut().take_counters();
        self.last_consumed_pos = consumed_pos;
        if hit_eof {
            self.reader = StreamReader::Eof;
        }

        let windows = packer.into_non_empty_windows();
        if !windows.is_empty() {
            let mut total_rb = 0usize;
            let mut total_var = 0usize;
            for (_, w) in &windows {
                total_rb += w.ref_blocks.len();
                total_var += w.variants.len();
            }
            let avg_rb = total_rb / windows.len();
            let avg_var = total_var / windows.len();
            let target_rb = (avg_rb + avg_rb / 8 + 16).min(65_536);
            let target_var = (avg_var + avg_var / 8 + 8).min(4_096);
            self.ref_block_cap_hint = if self.ref_block_cap_hint == 0 {
                target_rb
            } else {
                (self.ref_block_cap_hint * 3 + target_rb) / 4
            };
            self.variant_cap_hint = if self.variant_cap_hint == 0 {
                target_var
            } else {
                (self.variant_cap_hint * 3 + target_var) / 4
            };
        }

        Ok((windows, counters))
    }
}

/// Reads only indexed records overlapping `intervals` within a macro-region, bounding
/// window allocation to the tight window range covering `intervals` and dropping any
/// intermediate non-overlapping windows spanned by multi-window records.
pub fn read_sample_intervals(
    sample: &SampleDataset,
    region: &MacroRegion,
    intervals: &[TargetInterval],
) -> Result<Vec<(u32, PackedWindowBuffer)>> {
    if intervals.is_empty() {
        return Ok(Vec::new());
    }

    let mut sorted_ivs: Vec<TargetInterval> = intervals
        .iter()
        .filter(|iv| iv.overlaps(region.start, region.end))
        .map(|iv| TargetInterval {
            start: iv.start.max(region.start),
            end: iv.end.min(region.end),
        })
        .collect();
    if sorted_ivs.is_empty() {
        return Ok(Vec::new());
    }
    TargetRegions::coalesce_in_place(&mut sorted_ivs);

    let first_pos = sorted_ivs[0].start;
    let last_pos = sorted_ivs[sorted_ivs.len() - 1].end;
    let first_win = (first_pos - 1) / region.window_size;
    let last_win = (last_pos - 1) / region.window_size;
    let sub_start = (first_win * region.window_size + 1).max(region.start);
    let sub_end = ((last_win + 1) * region.window_size).min(region.end);

    let (mut windows, _) = read_sample_sub_region_inner(
        sample,
        &region.contig_name,
        sub_start,
        sub_end,
        region.window_size,
        Some(&sorted_ivs),
        PREAD_BUF_CAP,
        false,
    )?;
    windows.retain(|(win_id, _)| {
        let (ws, we) = region.window_bounds(*win_id);
        overlaps_sorted_intervals(&sorted_ivs, ws, we)
    });
    Ok(windows)
}

/// Seeks directly to the BGZF chunks overlapping `region` in `sample.vcf_path`, parses all
/// overlapping DeepVariant records (`RefBlock` and `VariantRecord`), and packs them into
/// `PackedWindowBuffer`s (e.g., 131,072 bp windows).
pub fn read_sample_macro_region(
    sample: &SampleDataset,
    region: &MacroRegion,
) -> Result<Vec<(u32, PackedWindowBuffer)>> {
    read_sample_sub_region(
        sample,
        &region.contig_name,
        region.start,
        region.end,
        region.window_size,
        region.target_intervals.as_deref(),
    )
}

#[cfg(test)]
pub(crate) fn write_indexed_gvcf_from_str(vcf_gz_path: &Path, vcf_text: &str) -> Result<()> {
    use crate::writer::{
        BGZF_EOF_BLOCK, DEFAULT_BGZF_COMPRESSION_LEVEL, compress_bgzf_chunk_with_level,
    };
    use std::io::Write;

    let mut file = File::create(vcf_gz_path)
        .with_context(|| format!("failed to create {}", vcf_gz_path.display()))?;
    let mut indexer = tabix::index::Indexer::default();
    indexer.set_header(csi::binning_index::index::header::Builder::vcf().build());

    let mut cpos = 0u64;
    let mut block_buf = Vec::with_capacity(32 * 1024);
    let flush_block = |file: &mut File, buf: &mut Vec<u8>, cpos: &mut u64| -> Result<()> {
        if buf.is_empty() {
            return Ok(());
        }
        let gz = compress_bgzf_chunk_with_level(buf, DEFAULT_BGZF_COMPRESSION_LEVEL)?;
        file.write_all(&gz)?;
        *cpos += gz.len() as u64;
        buf.clear();
        Ok(())
    };

    let mut lines = vcf_text.lines().peekable();
    while let Some(raw_line) = lines.next() {
        let line = raw_line.trim_end_matches('\r');
        if line.is_empty() || line == "//BGZF_FLUSH" {
            continue;
        }
        if block_buf.len() + line.len() + 1 > 32 * 1024 {
            flush_block(&mut file, &mut block_buf, &mut cpos)?;
        }
        let start_cpos = cpos;
        let start_upos = block_buf.len() as u16;
        block_buf.extend_from_slice(line.as_bytes());
        block_buf.push(b'\n');
        let mut end_vpos = VirtualPosition::try_from((cpos, block_buf.len() as u16))?;
        if lines
            .peek()
            .is_some_and(|next| next.trim_end_matches('\r') == "//BGZF_FLUSH")
        {
            flush_block(&mut file, &mut block_buf, &mut cpos)?;
            end_vpos = VirtualPosition::try_from((cpos, 0))?;
        }

        if !line.starts_with('#') {
            let start_vpos = VirtualPosition::try_from((start_cpos, start_upos))?;
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() >= 8 {
                let chrom = fields[0];
                let pos: usize = fields[1].parse()?;
                let ref_len = fields[3].len();
                let info = fields[7];

                let mut end_pos = pos + ref_len.saturating_sub(1);
                for token in info.split(';') {
                    if let Some(end_str) = token.strip_prefix("END=")
                        && let Ok(parsed_end) = end_str.parse::<usize>()
                    {
                        end_pos = parsed_end.max(pos);
                    }
                }

                let start_p = Position::try_from(pos)?;
                let end_p = Position::try_from(end_pos)?;
                indexer.add_record(chrom, start_p, end_p, Chunk::new(start_vpos, end_vpos))?;
            }
        }
    }

    flush_block(&mut file, &mut block_buf, &mut cpos)?;
    file.write_all(&BGZF_EOF_BLOCK)?;
    file.flush()?;

    let index = indexer.build();
    let mut tbi_os = vcf_gz_path.as_os_str().to_os_string();
    tbi_os.push(".tbi");
    let tbi_path = PathBuf::from(tbi_os);
    tabix::fs::write(&tbi_path, &index)
        .with_context(|| format!("failed to write tabix index {}", tbi_path.display()))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::bgzf;
    use tempfile::tempdir;

    #[test]
    fn test_indexed_gvcf_metadata_and_macro_region_read() -> Result<()> {
        let dir = tempdir()?;
        let s1_path = dir.path().join("sample1.g.vcf.gz");
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=250000>
##contig=<ID=chr2,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001
chr1\t1\t.\tA\t<*>\t0\t.\tEND=999\tGT:DP:GQ:MIN_DP:PL\t0/0:30:50:25:0,60,600
chr1\t1000\t.\tA\tG,<*>\t45.2\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:32:16,16,0:0.5,0:45,0,50,60,65,990
chr1\t1001\t.\tC\t<*>\t0\t.\tEND=150000\tGT:DP:GQ:MIN_DP:PL\t0/0:28:48:22:0,55,550
chr2\t500\t.\tT\tC,<*>\t80.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:40:0,40,0:1,0:800,120,0,800,120,800
";
        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;

        let meta = load_cohort_metadata(std::slice::from_ref(&s1_path))?;
        assert_eq!(meta.samples.len(), 1);
        assert_eq!(meta.samples[0].sample_name, "HG001");
        assert_eq!(meta.contigs.len(), 2);
        assert_eq!(meta.contigs[0].name, "chr1");
        assert_eq!(meta.contigs[0].length, Some(250_000));

        // Plan macro-regions with 200kb macro-region and 100kb micro-windows
        let regions = plan_macro_regions_with_targets(&meta.contigs, 200_000, 100_000, None);
        assert_eq!(regions.len(), 3); // chr1: 1..=200000, chr1: 200001..=250000, chr2: 1..=100000

        // Query first macro-region on chr1 (1..=200000), which has two 100kb windows (win 0 and win 1)
        let windows = read_sample_macro_region(&meta.samples[0], &regions[0])?;
        assert_eq!(windows.len(), 2);
        assert_eq!(windows[0].0, 0);
        assert_eq!(windows[0].1.variants.len(), 1);
        assert_eq!(windows[0].1.variants[0].pos, 1000);
        assert_eq!(windows[0].1.ref_blocks.len(), 2);
        assert_eq!(windows[0].1.ref_blocks[1].end, 100_000);

        // Window 1 (100001..=200000) receives the clamped second half of the spanning RefBlock (1001..=150000)
        assert_eq!(windows[1].0, 1);
        assert_eq!(windows[1].1.ref_blocks.len(), 1);
        assert_eq!(windows[1].1.ref_blocks[0].start, 100_001);
        assert_eq!(windows[1].1.ref_blocks[0].end, 150_000);

        Ok(())
    }

    #[test]
    fn test_target_regions_parsing_coalescing_and_planning() -> Result<()> {
        let mut targets = TargetRegions::new();
        targets.add_region_str("chr1:1000-2000,chr1:1800-3000,chr1:3001,chr2:500_001-")?;

        let bed_data = b"# comment\ntrack name=test\nchr1\t99\t200\nchr3\t0\t500\n";
        targets.add_bed_reader(&bed_data[..])?;

        // chr1 intervals: BED 0-based [99, 200) -> 1-based [100, 200]; [1000, 2000] + [1800, 3000] + [3001, 3001] -> [1000, 3001]
        assert_eq!(
            targets.contig_intervals("chr1"),
            Some(
                &[
                    TargetInterval {
                        start: 100,
                        end: 200
                    },
                    TargetInterval {
                        start: 1000,
                        end: 3001
                    }
                ][..]
            )
        );
        assert_eq!(
            targets.contig_intervals("chr3"),
            Some(&[TargetInterval { start: 1, end: 500 }][..])
        );

        let contigs = vec![
            ContigInfo {
                id: 0,
                name: "chr1".to_string(),
                length: Some(500_000),
            },
            ContigInfo {
                id: 1,
                name: "chr2".to_string(),
                length: Some(600_000),
            },
            ContigInfo {
                id: 2,
                name: "chr4".to_string(),
                length: Some(100_000),
            },
        ];

        // With 200kb macro-regions:
        // - chr1 only overlaps macro-region 1..=200000 (skips 200001..=400000 and 400001..=500000)
        // - chr2 only overlaps macro-region 400001..=600000 (since target starts at 500_000)
        // - chr4 is skipped completely
        let planned = plan_macro_regions_with_targets(&contigs, 200_000, 100_000, Some(&targets));
        assert_eq!(planned.len(), 2);
        assert_eq!(planned[0].contig_name, "chr1");
        assert_eq!((planned[0].start, planned[0].end), (1, 200_000));
        assert!(planned[0].window_overlaps_targets(0));
        assert!(!planned[0].window_overlaps_targets(1));

        assert_eq!(planned[1].contig_name, "chr2");
        assert_eq!((planned[1].start, planned[1].end), (400_001, 600_000));
        assert!(!planned[1].window_overlaps_targets(4)); // 400001..=500000 overlaps at 500000! Wait: 400001..=500000 includes 500_000!
        assert!(planned[1].window_overlaps_targets(5));

        Ok(())
    }

    #[test]
    fn test_ring_prefetcher_delivers_exact_file_bytes_across_multiple_blocks() -> Result<()> {
        use std::io::Write;

        let dir = tempdir()?;
        let specs = [
            (0usize, dir.path().join("s0_13k.bin"), 13 * 1024 + 137),
            (1usize, dir.path().join("s1_empty.bin"), 0usize),
            (2usize, dir.path().join("s2_27k.bin"), 27 * 1024 + 91),
        ];

        let mut expected_bytes = Vec::new();
        let mut samples = Vec::new();
        for (idx, path, size) in &specs {
            let payload: Vec<u8> = (0..*size)
                .map(|j| (((j * 31) ^ (*idx * 97)) & 0xff) as u8)
                .collect();
            let mut f = File::create(path)?;
            f.write_all(&payload)?;
            f.sync_all()?;
            drop(f);
            expected_bytes.push(payload);

            samples.push(SampleDataset {
                sample_id: *idx as u32,
                sample_name: format!("S{idx}"),
                vcf_path: path.clone(),
                index: LoadedIndex::MetadataOnly {
                    all_contigs: Vec::new(),
                    active_contigs: Vec::new(),
                },
                file: Some(Arc::new(File::open(path)?)),
                provenance: SampleCallerProvenance::default(),
                raw_header_lines: None,
                allow_vcf: false,
            });
        }

        // 4096-byte ring blocks with queue depth 3 across 2 background reader threads.
        let ring = RingPrefetcher::new(&samples, 4096, 3, 2)?;
        for (idx, expected) in expected_bytes.iter().enumerate() {
            let mut reader = ring.open_sample(idx);
            let mut actual = Vec::new();
            let mut chunk = [0u8; 773];
            loop {
                let n = reader.read(&mut chunk)?;
                if n == 0 {
                    break;
                }
                actual.extend_from_slice(&chunk[..n]);
            }
            assert_eq!(&actual, expected);
            let c = reader.take_counters();
            assert_eq!(c.pread_bytes, expected.len() as u64);
        }

        Ok(())
    }

    #[test]
    fn test_ring_scheduler_prioritizes_waiting_consumer_over_non_waiting_empty_slots() -> Result<()>
    {
        let dir = tempdir()?;
        let dummy_path = dir.path().join("dummy.bin");
        File::create(&dummy_path)?;
        let shared_file = Arc::new(File::open(&dummy_path)?);

        let mk_slot = |waiting_consumer: bool, urgent: bool| RingSlot {
            file: Some(Arc::clone(&shared_file)),
            ready: VecDeque::new(),
            ready_bytes: 0,
            cur_rem_bytes: 0,
            ewma_batch_bytes: 64 * 1024,
            next_offset: 0,
            spans: None,
            cur_span_idx: 0,
            cur_span_end: u64::MAX,
            last_dropped_offset: 0,
            heap_gen: 0,
            inflight: false,
            waiting_consumer,
            urgent,
            in_waiting_queue: waiting_consumer,
            in_urgent_queue: urgent,
            batch_watched: false,
            eof: false,
            closed: false,
            error: None,
        };

        let mut sched = RingScheduler {
            slots: vec![
                mk_slot(false, false),
                mk_slot(false, true),
                mk_slot(true, false),
            ],
            free_bufs: Vec::new(),
            max_free_bufs: 4,
            max_blocks_per_slot: 4,
            block_size: 4096,
            drop_interval: adaptive_input_drop_interval(4096),
            waiting_queue: VecDeque::from([2]),
            urgent_queue: VecDeque::from([1]),
            prefetch_heap: BinaryHeap::new(),
            waiting_consumers: 1,
            batch_waiters: 0,
            inflight_reads: 0,
            active_limit: 4,
            max_limit: 4,
            limit_epoch: 0,
            epoch_pread_calls: 0,
            epoch_pread_bytes: 0,
            epoch_pread_ns: 0,
            shutdown: false,
        };
        sched.rebuild_heap();

        // Tier 1: waiting_consumer (slot 2) beats urgent (slot 1) and heap (slot 0).
        assert_eq!(sched.pick_next_slot(), Some(2));
        sched.slots[2].waiting_consumer = false;
        sched.waiting_consumers = 0;

        // Tier 2: urgent (slot 1) beats heap (slot 0).
        assert_eq!(sched.pick_next_slot(), Some(1));
        sched.slots[1].urgent = false;

        // Tier 3: lowest-runway slot from heap (slot 0).
        assert_eq!(sched.pick_next_slot(), Some(0));

        Ok(())
    }

    #[test]
    fn test_ring_scheduler_runway_prioritizes_dense_samples_over_shallow_samples() -> Result<()> {
        let dir = tempdir()?;
        let dummy_path = dir.path().join("dummy.bin");
        File::create(&dummy_path)?;
        let shared_file = Arc::new(File::open(&dummy_path)?);

        // Slot 0: shallow sample (0 ready blocks, 512 KiB cur_buf, 64 KiB/batch => runway = 8 batches).
        // Slot 1: dense sample (1 ready block of 1 MiB, 0 cur_buf, 1 MiB/batch => runway = 1 batch).
        let slot0 = RingSlot {
            file: Some(Arc::clone(&shared_file)),
            ready: VecDeque::new(),
            ready_bytes: 0,
            cur_rem_bytes: 512 * 1024,
            ewma_batch_bytes: 64 * 1024,
            next_offset: 0,
            spans: None,
            cur_span_idx: 0,
            cur_span_end: u64::MAX,
            last_dropped_offset: 0,
            heap_gen: 0,
            inflight: false,
            waiting_consumer: false,
            urgent: false,
            in_waiting_queue: false,
            in_urgent_queue: false,
            batch_watched: false,
            eof: false,
            closed: false,
            error: None,
        };
        let mut ready1 = VecDeque::new();
        ready1.push_back(ReadyBlock {
            buf: Vec::new(),
            len: 1024 * 1024,
            pread_ns: 0,
        });
        let slot1 = RingSlot {
            file: Some(Arc::clone(&shared_file)),
            ready: ready1,
            ready_bytes: 1024 * 1024,
            cur_rem_bytes: 0,
            ewma_batch_bytes: 1024 * 1024,
            next_offset: 1024 * 1024,
            spans: None,
            cur_span_idx: 0,
            cur_span_end: u64::MAX,
            last_dropped_offset: 0,
            heap_gen: 0,
            inflight: false,
            waiting_consumer: false,
            urgent: false,
            in_waiting_queue: false,
            in_urgent_queue: false,
            batch_watched: false,
            eof: false,
            closed: false,
            error: None,
        };

        let mut sched = RingScheduler {
            slots: vec![slot0, slot1],
            free_bufs: Vec::new(),
            max_free_bufs: 4,
            max_blocks_per_slot: 2,
            block_size: 1024 * 1024,
            drop_interval: adaptive_input_drop_interval(1024 * 1024),
            waiting_queue: VecDeque::new(),
            urgent_queue: VecDeque::new(),
            prefetch_heap: BinaryHeap::new(),
            waiting_consumers: 0,
            batch_waiters: 0,
            inflight_reads: 0,
            active_limit: 4,
            max_limit: 4,
            limit_epoch: 0,
            epoch_pread_calls: 0,
            epoch_pread_bytes: 0,
            epoch_pread_ns: 0,
            shutdown: false,
        };
        sched.rebuild_heap();

        assert_eq!(sched.pick_next_slot(), Some(1));
        assert_eq!(sched.pick_next_slot(), Some(0));

        Ok(())
    }

    #[test]
    fn test_ring_prefetcher_hints_urgent_and_wait_for_any_ready() -> Result<()> {
        use std::io::Write;

        let dir = tempdir()?;
        let specs = [
            (0usize, dir.path().join("s0.bin"), 10 * 1024 + 19),
            (1usize, dir.path().join("s1_empty.bin"), 0usize),
            (2usize, dir.path().join("s2.bin"), 20 * 1024 + 57),
        ];
        let mut expected_bytes = Vec::new();
        let mut samples = Vec::new();
        for (idx, path, size) in &specs {
            let payload: Vec<u8> = (0..*size)
                .map(|j| (((j * 17) ^ (*idx * 53)) & 0xff) as u8)
                .collect();
            let mut f = File::create(path)?;
            f.write_all(&payload)?;
            f.sync_all()?;
            drop(f);
            expected_bytes.push(payload);
            samples.push(SampleDataset {
                sample_id: *idx as u32,
                sample_name: format!("S{idx}"),
                vcf_path: path.clone(),
                index: LoadedIndex::MetadataOnly {
                    all_contigs: Vec::new(),
                    active_contigs: Vec::new(),
                },
                file: Some(Arc::new(File::open(path)?)),
                provenance: SampleCallerProvenance::default(),
                raw_header_lines: None,
                allow_vcf: false,
            });
        }

        let ring = RingPrefetcher::new(&samples, 4096, 2, 1)?;
        ring.update_batch_hints(&[(0, 0, 128 * 1024), (1, 0, 0), (2, 2048, 32 * 1024)]);
        ring.mark_urgent(&[0, 1, 2]);

        let mut remaining = vec![0usize, 1, 2];
        while !remaining.is_empty() {
            let ready = ring.wait_for_any_ready(&remaining);
            assert!(!ready.is_empty());
            for idx in &ready {
                assert!(ring.slot_has_ready_or_done(*idx));
            }
            remaining.retain(|idx| !ready.contains(idx));
        }

        for (idx, expected) in expected_bytes.iter().enumerate() {
            let mut reader = ring.open_sample(idx);
            let mut actual = Vec::new();
            reader.read_to_end(&mut actual)?;
            assert_eq!(&actual, expected);
        }

        Ok(())
    }

    #[test]
    fn test_ring_prefetcher_dynamic_concurrency_scale_up_and_down() -> Result<()> {
        use std::io::Write;

        let dir = tempdir()?;
        let mut expected_bytes = Vec::new();
        let mut samples = Vec::new();
        for idx in 0..4usize {
            let path = dir.path().join(format!("s{idx}.bin"));
            let size = 16 * 1024 + idx * 1337 + 77;
            let payload: Vec<u8> = (0..size)
                .map(|j| (((j * 29) ^ (idx * 71)) & 0xff) as u8)
                .collect();
            let mut f = File::create(&path)?;
            f.write_all(&payload)?;
            f.sync_all()?;
            drop(f);
            expected_bytes.push(payload);
            samples.push(SampleDataset {
                sample_id: idx as u32,
                sample_name: format!("S{idx}"),
                vcf_path: path.clone(),
                index: LoadedIndex::MetadataOnly {
                    all_contigs: Vec::new(),
                    active_contigs: Vec::new(),
                },
                file: Some(Arc::new(File::open(path)?)),
                provenance: SampleCallerProvenance::default(),
                raw_header_lines: None,
                allow_vcf: false,
            });
        }

        let ring = RingPrefetcher::new_with_concurrency(&samples, 4096, 2, 1, 3)?;
        assert_eq!(ring.active_reader_limit(), 1);
        assert_eq!(ring.spawned_reader_threads(), 1);
        assert_eq!(ring.set_active_reader_limit(3), 3);
        assert_eq!(ring.active_reader_limit(), 3);
        assert_eq!(ring.spawned_reader_threads(), 3);
        assert_eq!(ring.set_active_reader_limit(10), 3);
        assert_eq!(ring.spawned_reader_threads(), 3);
        assert_eq!(ring.set_active_reader_limit(0), 1);
        assert_eq!(ring.spawned_reader_threads(), 3);
        assert_eq!(ring.set_active_reader_limit(2), 2);
        assert_eq!(ring.spawned_reader_threads(), 3);

        let total_expected_bytes: u64 = expected_bytes.iter().map(|v| v.len() as u64).sum();

        for (idx, expected) in expected_bytes.iter().enumerate() {
            let mut reader = ring.open_sample(idx);
            let mut actual = Vec::new();
            reader.read_to_end(&mut actual)?;
            assert_eq!(&actual, expected);
        }

        // Verify epoch-tagged reader stats snapshot & reset on take_reader_stats().
        let ring_stats = RingPrefetcher::new_with_concurrency(&samples, 4096, 2, 2, 3)?;
        for (idx, expected) in expected_bytes.iter().enumerate() {
            let mut reader = ring_stats.open_sample(idx);
            let mut actual = Vec::new();
            reader.read_to_end(&mut actual)?;
            assert_eq!(&actual, expected);
        }
        let s1 = ring_stats.take_reader_stats();
        assert!(s1.pread_calls > 0);
        assert_eq!(s1.pread_bytes, total_expected_bytes);
        assert_eq!(ring_stats.take_reader_stats(), RingReaderStats::default());

        // Verify changing set_active_reader_limit increments epoch and clears accumulated counters.
        let ring_epoch = RingPrefetcher::new_with_concurrency(&samples, 4096, 2, 1, 2)?;
        for (idx, expected) in expected_bytes.iter().enumerate() {
            let mut reader = ring_epoch.open_sample(idx);
            let mut actual = Vec::new();
            reader.read_to_end(&mut actual)?;
            assert_eq!(&actual, expected);
        }
        assert!(ring_epoch.shared.state.lock().unwrap().epoch_pread_bytes > 0);
        assert_eq!(ring_epoch.set_active_reader_limit(2), 2);
        assert_eq!(ring_epoch.shared.state.lock().unwrap().limit_epoch, 1);
        assert_eq!(ring_epoch.take_reader_stats(), RingReaderStats::default());

        Ok(())
    }

    #[test]
    fn test_fast_bgzf_reader_parity_straddling_seek_and_errors() -> Result<()> {
        use std::io::Write;

        struct SmallChunkSource {
            data: Vec<u8>,
            pos: usize,
            max_chunk: usize,
        }

        impl Read for SmallChunkSource {
            fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
                if self.pos >= self.data.len() {
                    return Ok(0);
                }
                let n = out.len().min(self.max_chunk).min(self.data.len() - self.pos);
                out[..n].copy_from_slice(&self.data[self.pos..self.pos + n]);
                self.pos += n;
                Ok(n)
            }
        }

        impl Seek for SmallChunkSource {
            fn seek(&mut self, style: SeekFrom) -> io::Result<u64> {
                let target = match style {
                    SeekFrom::Start(p) => p as i64,
                    SeekFrom::Current(d) => self.pos as i64 + d,
                    SeekFrom::End(d) => self.data.len() as i64 + d,
                };
                if target < 0 {
                    return Err(io::Error::new(io::ErrorKind::InvalidInput, "negative seek"));
                }
                self.pos = (target as usize).min(self.data.len());
                Ok(self.pos as u64)
            }
        }

        impl BufferedByteSource for SmallChunkSource {
            fn fill_compressed_buf(&mut self) -> io::Result<&[u8]> {
                let end = (self.pos + self.max_chunk).min(self.data.len());
                Ok(&self.data[self.pos..end])
            }
            fn consume_compressed(&mut self, amt: usize) {
                self.pos = (self.pos + amt).min(self.data.len());
            }
        }

        // Build > 200 KiB synthetic lines spanning 4+ BGZF blocks PLUS an embedded empty BGZF block.
        let mut lines = Vec::new();
        for i in 0..4000 {
            let line = format!("chr1\t{}\t.\tA\t<*>\t0\t.\tEND={}\tGT:GQ:MIN_DP:PL\t0/0:45:30:0,45,450\n", i * 100 + 1, i * 100 + 99);
            lines.push(line);
        }
        let payload: Vec<u8> = lines.iter().flat_map(|s| s.as_bytes()).copied().collect();
        let half = payload.len() / 2;

        let mut raw_bgzf = Vec::new();
        {
            let mut w1 = bgzf::io::Writer::new(&mut raw_bgzf);
            w1.write_all(&payload[..half])?;
            let _ = w1.finish()?; // writes EOF empty block in the middle
        }
        let mid_cpos = raw_bgzf.len() as u64;
        {
            let mut w2 = bgzf::io::Writer::new(&mut raw_bgzf);
            w2.write_all(&payload[half..])?;
            let _ = w2.finish()?;
        }

        let dir = tempdir()?;
        let bgzf_path = dir.path().join("test_fast.g.vcf.gz");
        std::fs::write(&bgzf_path, &raw_bgzf)?;

        // 1. Verify full decoded bytes + line virtual positions match noodles::bgzf::io::Reader
        //    under BOTH tiny 25-byte straddling chunks AND large buffered PreadFileReader + RingPrefetcher.
        let mut noodles_reader = bgzf::io::Reader::new(std::io::Cursor::new(&raw_bgzf));
        let mut noodles_vpos = Vec::new();
        let mut line = String::new();
        loop {
            noodles_vpos.push(noodles_reader.virtual_position());
            line.clear();
            if noodles_reader.read_line(&mut line)? == 0 {
                break;
            }
        }

        {
            let mut straddle_reader = FastBgzfReader::new(SmallChunkSource {
                data: raw_bgzf.clone(),
                pos: 0,
                max_chunk: 25,
            });
            let mut straddle_vpos = Vec::new();
            let mut straddle_out = Vec::new();
            loop {
                straddle_vpos.push(straddle_reader.virtual_position());
                line.clear();
                if straddle_reader.read_line(&mut line)? == 0 {
                    break;
                }
                straddle_out.extend_from_slice(line.as_bytes());
            }
            assert_eq!(straddle_out, payload);
            assert_eq!(straddle_vpos, noodles_vpos);

            // Large buffer fast-path via PreadFileReader
            let sample = SampleDataset {
                sample_id: 0,
                sample_name: "S0".to_string(),
                vcf_path: bgzf_path.clone(),
                index: LoadedIndex::MetadataOnly {
                    all_contigs: Vec::new(),
                    active_contigs: Vec::new(),
                },
                file: Some(Arc::new(File::open(&bgzf_path)?)),
                provenance: SampleCallerProvenance::default(),
                raw_header_lines: None,
                allow_vcf: false,
            };
            let mut pread_bgzf = FastBgzfReader::new(PreadFileReader::from_sample_with_options(
                &sample,
                256 * 1024,
            )?);
            let mut pread_out = Vec::new();
            pread_bgzf.read_to_end(&mut pread_out)?;
            assert_eq!(pread_out, payload);
            assert_eq!(
                pread_bgzf.virtual_position(),
                bgzf::VirtualPosition::try_from((raw_bgzf.len() as u64, 0))?
            );

            // Seek tests: start, middle virtual position, exact mid empty block -> skips to half payload
            pread_bgzf.seek(noodles_vpos[0])?;
            line.clear();
            pread_bgzf.read_line(&mut line)?;
            assert_eq!(line, lines[0]);

            let mid_idx = lines.len() / 3;
            pread_bgzf.seek(noodles_vpos[mid_idx])?;
            line.clear();
            pread_bgzf.read_line(&mut line)?;
            assert_eq!(line, lines[mid_idx]);

            pread_bgzf.seek(bgzf::VirtualPosition::try_from((mid_cpos, 0))?)?;
            let mut tail = Vec::new();
            pread_bgzf.read_to_end(&mut tail)?;
            assert_eq!(tail, payload[half..]);

            // RingPrefetcher + FastBgzfReader path
            let ring = RingPrefetcher::new(std::slice::from_ref(&sample), 64 * 1024, 2, 1)?;
            let mut ring_bgzf = FastBgzfReader::new(ring.open_sample(0));
            let mut ring_out = Vec::new();
            ring_bgzf.read_to_end(&mut ring_out)?;
            assert_eq!(ring_out, payload);

            // CRC32 corruption detection + reusable thread-local recovery
            let mut corrupt = raw_bgzf.clone();
            corrupt[30] ^= 0xff;
            let mut bad_reader = FastBgzfReader::new(SmallChunkSource {
                data: corrupt,
                pos: 0,
                max_chunk: 1024 * 1024,
            });
            let mut sink = Vec::new();
            let err = bad_reader.read_to_end(&mut sink).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);

            // Verify valid decode immediately after an error still succeeds on same thread
            let mut ok_after_err = FastBgzfReader::new(SmallChunkSource {
                data: raw_bgzf.clone(),
                pos: 0,
                max_chunk: 1024 * 1024,
            });
            let mut recovered = Vec::new();
            ok_after_err.read_to_end(&mut recovered)?;
            assert_eq!(recovered, payload);
        }

        Ok(())
    }

    #[test]
    fn test_strip_contig_tab_fast_all_lengths() {
        for len in 1..=20 {
            let name: String = (0..len).map(|i| (b'a' + (i as u8 % 26)) as char).collect();
            let contig_with_tab = format!("{name}\t");
            let mut matching = contig_with_tab.clone();
            matching.push_str("100\t.");
            assert_eq!(
                strip_contig_tab_fast(matching.as_bytes(), contig_with_tab.as_bytes()),
                Some(b"100\t.".as_slice()),
                "expected match for len={len}"
            );

            // Mutate every single byte position in prefix (including the trailing tab) to ensure exact mismatch
            for bad_pos in 0..contig_with_tab.len() {
                let mut mismatch = matching.as_bytes().to_vec();
                mismatch[bad_pos] ^= 0x01;
                assert_eq!(
                    strip_contig_tab_fast(&mismatch, contig_with_tab.as_bytes()),
                    None,
                    "expected mismatch at pos={bad_pos} for len={len}"
                );
            }

            // Shorter line than prefix
            assert_eq!(
                strip_contig_tab_fast(&matching.as_bytes()[..contig_with_tab.len() - 1], contig_with_tab.as_bytes()),
                None
            );
        }
    }

    #[test]
    fn test_expand_target_intervals_to_windows() {
        // Mid-window interval expands to its full enclosing window.
        assert_eq!(
            expand_target_intervals_to_windows(
                &[TargetInterval::new(10_000, 10_200)],
                1,
                100_000,
                100_000,
            ),
            vec![TargetInterval::new(1, 100_000)]
        );

        // Non-window-aligned interval snaps to its overlapped windows (`[1..=500]` .. `[1001..=1500]`)
        // without pulling in out-of-target window 3 (`1501..=2000`).
        assert_eq!(
            expand_target_intervals_to_windows(&[TargetInterval::new(480, 1_020)], 1, 2_000, 500),
            vec![TargetInterval::new(1, 1_500)]
        );

        // Window-aligned interval incurs zero extra expansion beyond its own window bounds.
        assert_eq!(
            expand_target_intervals_to_windows(&[TargetInterval::new(501, 1_000)], 1, 2_000, 500),
            vec![TargetInterval::new(501, 1_000)]
        );

        // Unsorted intervals spanning adjacent windows coalesce cleanly; separate windows stay disjoint.
        assert_eq!(
            expand_target_intervals_to_windows(
                &[
                    TargetInterval::new(250_000, 250_100),
                    TargetInterval::new(50_000, 50_100),
                    TargetInterval::new(110_000, 110_100),
                ],
                1,
                400_000,
                100_000,
            ),
            vec![TargetInterval::new(1, 300_000)]
        );
        assert_eq!(
            expand_target_intervals_to_windows(
                &[
                    TargetInterval::new(250_000, 250_100),
                    TargetInterval::new(50_000, 50_100),
                ],
                1,
                400_000,
                100_000,
            ),
            vec![
                TargetInterval::new(1, 100_000),
                TargetInterval::new(200_001, 300_000),
            ]
        );
        assert_eq!(
            expand_target_intervals_to_windows(
                &[TargetInterval::new(1_000, u32::MAX)],
                1,
                u32::MAX,
                100_000,
            ),
            vec![TargetInterval::new(1, u32::MAX)]
        );

        // Intervals outside [sub_start, sub_end], inverted intervals, or empty/zero bounds return empty.
        assert!(
            expand_target_intervals_to_windows(&[TargetInterval::new(1, 500)], 1_001, 2_000, 500)
                .is_empty()
        );
        assert!(
            expand_target_intervals_to_windows(&[TargetInterval::new(600, 500)], 1, 2_000, 500)
                .is_empty()
        );
        assert!(
            expand_target_intervals_to_windows(&[TargetInterval::new(100, 200)], 500, 400, 500)
                .is_empty()
        );
        assert!(
            expand_target_intervals_to_windows(&[TargetInterval::new(0, 0)], 0, 0, 500).is_empty()
        );
    }

    #[test]
    fn test_target_regions_padded_right() -> Result<()> {
        let mut targets = TargetRegions::new();
        targets.add_region_str("chr1:10-50,chr1:70-90,chr1:180-220,chr2:1-100,chr3:1-50,chr4:500-520")?;
        let mut contig_lengths = HashMap::new();
        contig_lengths.insert("chr1", 200u32);
        contig_lengths.insert("chr2", 100u32);
        contig_lengths.insert("chr3", 100u32);
        contig_lengths.insert("chr4", 200u32);

        let padded = targets.padded_right(25, &contig_lengths);
        // chr1: 10..=50 -> 10..=75 coalesces with 70..=90 -> 70..=115 => 10..=115;
        // 180..=220 already has end >= contig_len (200) so it stays unchanged.
        assert_eq!(
            padded.contig_intervals("chr1"),
            Some(
                [
                    TargetInterval::new(10, 115),
                    TargetInterval::new(180, 220),
                ]
                .as_slice()
            )
        );
        // Whole-contig 1..=len stays unchanged.
        assert_eq!(
            padded.contig_intervals("chr2"),
            Some([TargetInterval::new(1, 100)].as_slice())
        );
        // Partial interval extends right and clamps at contig_len.
        assert_eq!(
            padded.contig_intervals("chr3"),
            Some([TargetInterval::new(1, 75)].as_slice())
        );
        // Interval starting past contig_len is preserved unchanged.
        assert_eq!(
            padded.contig_intervals("chr4"),
            Some([TargetInterval::new(500, 520)].as_slice())
        );
        // Zero pad is a no-op clone; whole-contig u32::MAX remains unchanged.
        assert_eq!(targets.padded_right(0, &contig_lengths), targets);
        let mut unbounded = TargetRegions::new();
        unbounded.add_region_str("chr1")?;
        assert_eq!(
            unbounded.padded_right(500, &contig_lengths).contig_intervals("chr1"),
            Some([TargetInterval::new(1, u32::MAX)].as_slice())
        );

        assert_eq!(resolve_window_emit_targets(None, "chr1", 1, 100), (true, None));
        assert_eq!(
            resolve_window_emit_targets(Some(&targets), "chr1", 120, 150),
            (false, None)
        );
        assert_eq!(
            resolve_window_emit_targets(Some(&targets), "chr1", 40, 80),
            (
                true,
                Some(vec![
                    TargetInterval::new(40, 50),
                    TargetInterval::new(70, 80),
                ])
            )
        );
        Ok(())
    }

    #[test]
    fn test_validate_whole_contigs() -> Result<()> {
        let contigs = vec![
            ContigInfo {
                id: 0,
                name: "chr1".to_string(),
                length: Some(1_000),
            },
            ContigInfo {
                id: 1,
                name: "chr2".to_string(),
                length: Some(2_000),
            },
            ContigInfo {
                id: 2,
                name: "chrUn".to_string(),
                length: None,
            },
            ContigInfo {
                id: 3,
                name: "chrZero".to_string(),
                length: Some(0),
            },
        ];

        // Empty target set is rejected.
        let empty = TargetRegions::new();
        assert!(empty.preflight_whole_contigs().is_err());
        assert!(empty.validate_whole_contigs(&contigs).is_err());

        // Whole-contig names, open-ended `1-`, explicit full length, and coalesced adjacent spans
        // pass for contigs with positive declared lengths.
        let mut ok_named = TargetRegions::new();
        ok_named.add_region_str("chr2,chr1:1-")?;
        ok_named.validate_whole_contigs(&contigs)?;

        let mut ok_explicit = TargetRegions::new();
        ok_explicit.add_region_str("chr1:1-500,chr1:501-1000,chr2:1-2000")?;
        ok_explicit.validate_whole_contigs(&contigs)?;

        let mut ok_bed = TargetRegions::new();
        ok_bed.add_bed_reader(std::io::Cursor::new("chr2\t0\t2000\n"))?;
        ok_bed.validate_whole_contigs(&contigs)?;

        // Partial starts, truncated ends, disjoint intervals, missing/zero-length contigs
        // (even unbounded), and unknown contigs are all rejected.
        for bad_spec in [
            "chr1:2-1000",
            "chr1:1-999",
            "chr1:1-400,chr1:600-1000",
            "chrUn",
            "chrUn:1-1000",
            "chrZero",
            "chrZero:1-1",
            "chr99",
            "chr99:1-200",
        ] {
            let mut tr = TargetRegions::new();
            tr.add_region_str(bad_spec)?;
            assert!(
                tr.validate_whole_contigs(&contigs).is_err(),
                "expected validate_whole_contigs to reject '{bad_spec}'"
            );
        }

        Ok(())
    }
}
