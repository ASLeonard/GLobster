use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::marker::PhantomData;
#[cfg(unix)]
use std::os::unix::fs::FileExt;
#[cfg(target_os = "linux")]
use std::os::unix::io::AsRawFd;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use anyhow::{Context, Result, anyhow, bail};
use noodles::bgzf;
use noodles::core::Position;
use noodles::csi::{
    self, BinningIndex,
    binning_index::index::{
        Header as CsiIndexHeader, ReferenceSequence as CsiReferenceSequence,
        reference_sequence::{
            bin::Chunk,
            index::{BinnedIndex, LinearIndex},
        },
    },
};
use noodles::tabix;
use rayon::prelude::*;

use crate::parser::{ParsedGvcfRecord, RegionWindowPacker, find_byte, parse_gvcf_line_after_chrom};
use crate::schema::PackedWindowBuffer;

#[inline]
fn reg2bin_0based(beg: usize, end_inclusive: usize, min_shift: u8, depth: u8) -> usize {
    let mut l = depth;
    let mut s = min_shift;
    let mut t = ((1usize << (u32::from(depth) * 3)) - 1) / 7;

    while l > 0 {
        if (beg >> s) == (end_inclusive >> s) {
            return t + (beg >> s);
        }
        l -= 1;
        s += 3;
        t -= 1usize << (u32::from(l) * 3);
    }

    0
}

#[derive(Debug, Clone, Copy)]
struct CompactBin {
    bin_id: u32,
    chunk_offset: u32,
    chunk_len: u32,
    lo_offset: bgzf::VirtualPosition,
}

#[derive(Debug, Clone)]
struct CompactContigIndex {
    bins: Box<[CompactBin]>,
    chunks: Box<[Chunk]>,
    linear_index: Box<[bgzf::VirtualPosition]>,
    is_tabix: bool,
}

impl CompactContigIndex {
    fn from_sequence<I, F>(rs: &CsiReferenceSequence<I>, lo_lookup: F, is_tabix: bool) -> Option<Self>
    where
        I: csi::binning_index::index::reference_sequence::Index,
        F: Fn(&I, usize) -> bgzf::VirtualPosition,
    {
        if rs.bins().is_empty() {
            return None;
        }
        let mut sorted_bins: Vec<(usize, &_)> =
            rs.bins().iter().map(|(&id, b)| (id, b)).collect();
        sorted_bins.sort_unstable_by_key(|(id, _)| *id);

        let total_chunks: usize = sorted_bins.iter().map(|(_, b)| b.chunks().len()).sum();
        let mut bins = Vec::with_capacity(sorted_bins.len());
        let mut chunks = Vec::with_capacity(total_chunks);
        let idx_data = rs.index();

        for (bin_id, bin) in sorted_bins {
            let offset = chunks.len();
            let bin_chunks = bin.chunks();
            chunks.extend_from_slice(bin_chunks);
            bins.push(CompactBin {
                bin_id: u32::try_from(bin_id).ok()?,
                chunk_offset: u32::try_from(offset).ok()?,
                chunk_len: u32::try_from(bin_chunks.len()).ok()?,
                lo_offset: lo_lookup(idx_data, bin_id),
            });
        }

        Some(Self {
            bins: bins.into_boxed_slice(),
            chunks: chunks.into_boxed_slice(),
            linear_index: Box::default(),
            is_tabix,
        })
    }

    fn from_tabix(rs: &CsiReferenceSequence<LinearIndex>) -> Option<Self> {
        let mut compact = Self::from_sequence(
            rs,
            |_, _| bgzf::VirtualPosition::default(),
            true,
        )?;
        let mut linear = rs.index().clone();
        if let Some(first_nz) = linear
            .iter()
            .position(|&v| v != bgzf::VirtualPosition::default())
        {
            for j in ((first_nz + 1)..linear.len()).rev() {
                if linear[j - 1] == bgzf::VirtualPosition::default() {
                    linear[j - 1] = linear[j];
                }
            }
        }
        compact.linear_index = linear.into_boxed_slice();
        Some(compact)
    }

    fn from_csi(rs: &CsiReferenceSequence<BinnedIndex>) -> Option<Self> {
        Self::from_sequence(
            rs,
            |binned, bin_id| binned.get(&bin_id).copied().unwrap_or_default(),
            false,
        )
    }

    #[inline]
    fn min_offset(&self, min_shift: u8, depth: u8, beg_0based: usize) -> bgzf::VirtualPosition {
        if self.is_tabix {
            return self
                .linear_index
                .get(beg_0based >> u32::from(min_shift))
                .or_else(|| self.linear_index.last())
                .copied()
                .unwrap_or_default();
        }
        let mut bin_id = reg2bin_0based(beg_0based, beg_0based, min_shift, depth);
        loop {
            if let Ok(bin_u32) = u32::try_from(bin_id)
                && let Ok(i) = self.bins.binary_search_by_key(&bin_u32, |b| b.bin_id)
            {
                return self.bins[i].lo_offset;
            }
            if bin_id == 0 {
                break;
            }
            bin_id = (bin_id - 1) >> 3;
        }
        bgzf::VirtualPosition::default()
    }

    fn query(
        &self,
        min_shift: u8,
        depth: u8,
        start_1based: u32,
        end_1based: u32,
    ) -> Result<Vec<Chunk>> {
        let max_pos = 1usize
            .checked_shl(u32::from(min_shift) + 3 * u32::from(depth))
            .unwrap_or(usize::MAX);
        let beg = (start_1based.max(1) as usize) - 1;
        let end = (end_1based.max(start_1based.max(1)) as usize)
            .min(max_pos)
            .saturating_sub(1);
        if beg > end {
            return Ok(Vec::new());
        }

        let min_offset = self.min_offset(min_shift, depth, beg);
        let mut raw_chunks = Vec::new();

        let mut l = 0u8;
        let mut t = 0usize;
        let mut s = u32::from(min_shift) + u32::from(depth) * 3;
        while l <= depth {
            let b = u32::try_from(t + (beg >> s)).unwrap_or(u32::MAX);
            let e = u32::try_from(t + (end >> s)).unwrap_or(u32::MAX);

            let lo = self.bins.partition_point(|bin| bin.bin_id < b);
            let hi = self.bins[lo..].partition_point(|bin| bin.bin_id <= e) + lo;
            for bin in &self.bins[lo..hi] {
                let start_idx = bin.chunk_offset as usize;
                let end_idx = start_idx + bin.chunk_len as usize;
                for &chunk in &self.chunks[start_idx..end_idx] {
                    if chunk.end() > min_offset {
                        let clamped_start = chunk.start().max(min_offset);
                        raw_chunks.push(Chunk::new(clamped_start, chunk.end()));
                    }
                }
            }

            if l == depth {
                break;
            }
            s -= 3;
            t += 1usize << (u32::from(l) * 3);
            l += 1;
        }

        Ok(coalesce_chunks(&mut raw_chunks))
    }
}

/// Compact in-memory representation of a sample's `.tbi` or `.csi` index.
/// Contigs store flattened, contiguous arrays (`CompactBin`, `Chunk`, `LinearIndex`) rather than
/// per-bin heap allocations, and completed contigs are evicted incrementally via [`Self::evict_contig`].
#[derive(Debug, Clone)]
pub struct LoadedIndex {
    min_shift: u8,
    depth: u8,
    contig_names: Vec<String>,
    contigs: HashMap<String, CompactContigIndex>,
}

impl LoadedIndex {
    fn from_index_parts<I, F>(
        min_shift: u8,
        depth: u8,
        header: Option<&CsiIndexHeader>,
        reference_sequences: &[CsiReferenceSequence<I>],
        convert: F,
    ) -> Self
    where
        I: csi::binning_index::index::reference_sequence::Index,
        F: Fn(&CsiReferenceSequence<I>) -> Option<CompactContigIndex>,
    {
        let contig_names: Vec<String> = header
            .map(|h| {
                h.reference_sequence_names()
                    .iter()
                    .map(|b| String::from_utf8_lossy(b.as_ref()).into_owned())
                    .collect()
            })
            .unwrap_or_default();
        let mut contigs = HashMap::new();
        for (ref_seq_id, rs) in reference_sequences.iter().enumerate() {
            if let Some(name) = contig_names.get(ref_seq_id)
                && let Some(compact) = convert(rs)
            {
                contigs.insert(name.clone(), compact);
            }
        }
        contigs.shrink_to_fit();
        Self {
            min_shift,
            depth,
            contig_names,
            contigs,
        }
    }

    /// Automatically detects, reads, and compacts `<vcf_path>.tbi` or `<vcf_path>.csi`.
    pub fn load_for_vcf(vcf_path: &Path) -> Result<Self> {
        let mut tbi_os = vcf_path.as_os_str().to_os_string();
        tbi_os.push(".tbi");
        let tbi_path = PathBuf::from(tbi_os);
        if tbi_path.exists() {
            let file = File::open(&tbi_path)
                .with_context(|| format!("failed to open tabix index {}", tbi_path.display()))?;
            let idx = tabix::io::Reader::new(&file)
                .read_index()
                .with_context(|| format!("failed to read tabix index {}", tbi_path.display()))?;
            #[cfg(target_os = "linux")]
            unsafe {
                let _ = libc::posix_fadvise(
                    file.as_raw_fd(),
                    0,
                    0,
                    libc::POSIX_FADV_DONTNEED,
                );
            }
            return Ok(Self::from_index_parts(
                idx.min_shift(),
                idx.depth(),
                idx.header(),
                idx.reference_sequences(),
                CompactContigIndex::from_tabix,
            ));
        }

        let mut csi_os = vcf_path.as_os_str().to_os_string();
        csi_os.push(".csi");
        let csi_path = PathBuf::from(csi_os);
        if csi_path.exists() {
            let file = File::open(&csi_path)
                .with_context(|| format!("failed to open CSI index {}", csi_path.display()))?;
            let idx = csi::io::Reader::new(&file)
                .read_index()
                .with_context(|| format!("failed to read CSI index {}", csi_path.display()))?;
            #[cfg(target_os = "linux")]
            unsafe {
                let _ = libc::posix_fadvise(
                    file.as_raw_fd(),
                    0,
                    0,
                    libc::POSIX_FADV_DONTNEED,
                );
            }
            return Ok(Self::from_index_parts(
                idx.min_shift(),
                idx.depth(),
                idx.header(),
                idx.reference_sequences(),
                CompactContigIndex::from_csi,
            ));
        }

        bail!(
            "missing required .tbi or .csi index for input gVCF: {} (looked for {} and {})",
            vcf_path.display(),
            tbi_path.display(),
            csi_path.display()
        )
    }

    /// Returns the ordered list of reference sequence names stored in this index header, if present.
    pub fn reference_sequence_names(&self) -> Vec<String> {
        self.contig_names.clone()
    }

    /// Returns true if this index contains at least one non-empty bin for `contig_name`.
    pub fn has_contig_data(&self, contig_name: &str) -> bool {
        self.contigs.contains_key(contig_name)
    }

    /// Evicts in-memory index structures for `contig_name` after that contig finishes processing.
    pub fn evict_contig(&mut self, contig_name: &str) {
        self.contigs.remove(contig_name);
    }

    /// Queries the index for coalesced BGZF virtual-offset chunks overlapping `[start_1based, end_1based]`.
    /// Returns an empty `Vec` if `contig_name` is not present in this sample's index.
    pub fn query_chunks(
        &self,
        contig_name: &str,
        start_1based: u32,
        end_1based: u32,
    ) -> Result<Vec<Chunk>> {
        match self.contigs.get(contig_name) {
            Some(contig) => contig.query(self.min_shift, self.depth, start_1based, end_1based),
            None => Ok(Vec::new()),
        }
    }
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
        if chunk.start() <= cur_end || chunk.start().compressed() <= cur_end.compressed() {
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
                .max(DEFAULT_MAX_CACHED_SAMPLE_FDS)
                .min(HARD_MAX_CACHED_SAMPLE_FDS);
        }
    }
    let _ = needed_samples;
    DEFAULT_MAX_CACHED_SAMPLE_FDS
}

/// Metadata and in-memory index for a single input sample gVCF.
#[derive(Debug)]
pub struct SampleDataset {
    pub sample_id: u32,
    pub sample_name: String,
    pub vcf_path: PathBuf,
    pub index: LoadedIndex,
    /// Cached open file handle for stateless concurrent `pread` (`read_at`) across worker threads.
    pub file: Option<Arc<File>>,
    pub(crate) max_read_offset: AtomicU64,
    pub(crate) evicted_offset: AtomicU64,
}

impl Clone for SampleDataset {
    fn clone(&self) -> Self {
        Self {
            sample_id: self.sample_id,
            sample_name: self.sample_name.clone(),
            vcf_path: self.vcf_path.clone(),
            index: self.index.clone(),
            file: self.file.clone(),
            max_read_offset: AtomicU64::new(self.max_read_offset.load(Ordering::Relaxed)),
            evicted_offset: AtomicU64::new(self.evicted_offset.load(Ordering::Relaxed)),
        }
    }
}

impl SampleDataset {
    #[inline]
    pub(crate) fn record_read_offset(&self, offset: u64) {
        self.max_read_offset.fetch_max(offset, Ordering::Relaxed);
        self.evict_behind_cursor_page_cache();
    }

    /// Evicts Linux page cache strictly behind the current read cursor (leaving a 16 MiB
    /// trailing safety window for active BGZF blocks and Lustre readahead).
    pub fn evict_behind_cursor_page_cache(&self) {
        #[cfg(target_os = "linux")]
        if let Some(file) = &self.file {
            const TRAILING_KEEP_BYTES: u64 = 16 * 1024 * 1024;
            const MIN_EVICT_STEP_BYTES: u64 = 32 * 1024 * 1024;
            let max_off = self.max_read_offset.load(Ordering::Relaxed);
            let safe_end = max_off.saturating_sub(TRAILING_KEEP_BYTES) & !4095;
            let prev = self.evicted_offset.load(Ordering::Relaxed);
            if safe_end >= prev.saturating_add(MIN_EVICT_STEP_BYTES)
                && self
                    .evicted_offset
                    .compare_exchange(prev, safe_end, Ordering::Relaxed, Ordering::Relaxed)
                    .is_ok()
            {
                unsafe {
                    let _ = libc::posix_fadvise(
                        file.as_raw_fd(),
                        prev as libc::off_t,
                        (safe_end - prev) as libc::off_t,
                        libc::POSIX_FADV_DONTNEED,
                    );
                }
            }
        }
    }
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

    /// Evicts cached index structures for `contig_name` across all samples once processed
    /// and releases behind-cursor input page cache on Linux.
    pub fn evict_contig(&mut self, contig_name: &str) {
        for sample in &mut self.samples {
            sample.index.evict_contig(contig_name);
        }
        self.samples
            .par_iter()
            .for_each(SampleDataset::evict_behind_cursor_page_cache);
    }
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

/// A scheduled genomic Macro-Region (e.g., 30 Mb on a single contig) processed as an independent batch.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MacroRegion {
    pub contig_id: u16,
    pub contig_name: String,
    pub start: u32,
    pub end: u32,
    pub window_size: u32,
    /// Optional sorted, coalesced 1-based closed target intervals clipped to `[self.start, self.end]`.
    /// When `None`, the entire `[self.start, self.end]` macro-region is targeted.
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

    /// Returns true if `window_id` overlaps at least one target interval (or if no target filter is active).
    #[inline]
    pub fn window_overlaps_targets(&self, window_id: u32) -> bool {
        let Some(targets) = &self.target_intervals else {
            return true;
        };
        let (win_start, win_end) = self.window_bounds(window_id);
        targets.iter().any(|iv| iv.overlaps(win_start, win_end))
    }

    /// Returns the target intervals clipped to `window_id`'s bounds, or `None` if no target filter is active.
    pub fn window_target_intervals(&self, window_id: u32) -> Option<Vec<TargetInterval>> {
        let targets = self.target_intervals.as_ref()?;
        let (win_start, win_end) = self.window_bounds(window_id);
        Some(
            targets
                .iter()
                .filter(|iv| iv.overlaps(win_start, win_end))
                .map(|iv| TargetInterval {
                    start: iv.start.max(win_start),
                    end: iv.end.min(win_end),
                })
                .collect(),
        )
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
        } else if let Some(val) = part.strip_prefix("length=") {
            if let Ok(len) = val.parse::<u32>() {
                length = Some(len);
            }
        }
    }
    id.map(|name| (name, length))
}

/// Reads the header of an open BGZF-compressed `.g.vcf.gz` file to extract its sample name
/// and `##contig` lines.
fn inspect_gvcf_header_from_file(
    file: &File,
    vcf_path: &Path,
) -> Result<(String, Vec<(String, Option<u32>)>)> {
    let mut reader = bgzf::io::Reader::new(BufReader::new(file));
    let mut line_buf = String::new();
    let mut contigs = Vec::new();
    let mut sample_name = None;

    loop {
        line_buf.clear();
        let bytes_read = reader
            .read_line(&mut line_buf)
            .with_context(|| format!("failed reading header from {}", vcf_path.display()))?;
        if bytes_read == 0 {
            break;
        }
        let line = line_buf.trim_end_matches(&['\r', '\n'][..]);
        if line.starts_with("##contig=<") {
            if let Some(c) = parse_contig_header_line(line) {
                contigs.push(c);
            }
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
        } else if !line.starts_with('#') {
            break;
        }
    }

    let sample_name = sample_name.ok_or_else(|| {
        anyhow!(
            "missing #CHROM header line in input gVCF: {}",
            vcf_path.display()
        )
    })?;
    Ok((sample_name, contigs))
}

/// Loads all sample `.tbi`/`.csi` indexes into memory and extracts sample names and contigs
/// in parallel across all input files while preserving deterministic sample and contig order.
pub fn load_cohort_metadata(vcf_paths: &[PathBuf]) -> Result<CohortMetadata> {
    if vcf_paths.is_empty() {
        bail!("no input gVCF files provided");
    }

    let cache_fds = vcf_paths.len() <= max_cached_sample_fds(vcf_paths.len());
    let loaded_per_sample: Vec<_> = vcf_paths
        .par_iter()
        .map(|path| -> Result<_> {
            let index = LoadedIndex::load_for_vcf(path)?;
            let file = File::open(path)
                .with_context(|| format!("failed to open gVCF {}", path.display()))?;
            let (sample_name, header_contigs) = inspect_gvcf_header_from_file(&file, path)?;
            let cached_file = if cache_fds {
                Some(Arc::new(file))
            } else {
                None
            };
            Ok((sample_name, header_contigs, index, cached_file))
        })
        .collect::<Result<Vec<_>>>()?;

    let mut samples = Vec::with_capacity(vcf_paths.len());
    let mut contig_order: Vec<String> = Vec::new();
    let mut contig_lengths: HashMap<String, Option<u32>> = HashMap::new();
    let mut seen_samples: HashMap<String, PathBuf> = HashMap::new();

    for (idx, (path, (sample_name, header_contigs, index, cached_file))) in
        vcf_paths.iter().zip(loaded_per_sample).enumerate()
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
            if !contig_lengths.contains_key(&c_name) {
                contig_order.push(c_name.clone());
                contig_lengths.insert(c_name, c_len);
            } else if let Some(len) = c_len {
                let entry = contig_lengths.get_mut(&c_name).unwrap();
                *entry = Some(entry.map_or(len, |prev| prev.max(len)));
            }
        }

        for idx_contig in index.reference_sequence_names() {
            if !contig_lengths.contains_key(&idx_contig) {
                contig_order.push(idx_contig.clone());
                contig_lengths.insert(idx_contig, None);
            }
        }

        samples.push(SampleDataset {
            sample_id: idx as u32,
            sample_name,
            vcf_path: path.clone(),
            index,
            file: cached_file,
            max_read_offset: AtomicU64::new(0),
            evicted_offset: AtomicU64::new(0),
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

/// Plans non-overlapping `MacroRegion`s across all contigs, aligning macro-region boundaries
/// to multiples of `window_size`.
pub fn plan_macro_regions(
    contigs: &[ContigInfo],
    macro_region_size: u32,
    window_size: u32,
) -> Vec<MacroRegion> {
    plan_macro_regions_with_targets(contigs, macro_region_size, window_size, None)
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
        ((macro_region_size.max(window_size) + window_size - 1) / window_size) * window_size;

    let mut regions = Vec::new();
    for contig in contigs {
        if let Some(target_regions) = targets {
            if !target_regions.contains_contig(&contig.name) {
                continue;
            }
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

/// BGZF file reader with a 64 KiB read-ahead buffer. Unix uses positional reads on cached handles;
/// other platforms open a per-reader file handle to avoid sharing a mutable OS file offset.
struct PreadFileReader<'a> {
    source: PreadSource<'a>,
    pos: u64,
    buf: Vec<u8>,
    buf_pos: usize,
    buf_len: usize,
}

impl<'a> PreadFileReader<'a> {
    fn from_sample(sample: &'a SampleDataset) -> Result<Self> {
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
        })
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
        {
            if out.len() >= PREAD_BUF_CAP {
                let n = pread_once(self.source.as_file(), out, self.pos)?;
                self.pos += n as u64;
                return Ok(n);
            }
            if self.buf.len() != PREAD_BUF_CAP {
                self.buf.resize(PREAD_BUF_CAP, 0);
            }
            let n = pread_once(self.source.as_file(), &mut self.buf, self.pos)?;
            self.buf_pos = 0;
            self.buf_len = n;
            if n == 0 {
                return Ok(0);
            }
            let to_copy = n.min(out.len());
            out[..to_copy].copy_from_slice(&self.buf[..to_copy]);
            self.buf_pos = to_copy;
            self.pos += to_copy as u64;
            Ok(to_copy)
        }

        #[cfg(not(unix))]
        {
            let mut f = self.source.as_file();
            f.seek(SeekFrom::Start(self.pos))?;
            let n = f.read(out)?;
            self.pos += n as u64;
            Ok(n)
        }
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
            self.buf_pos = 0;
            self.buf_len = 0;
        }
        self.pos = target;
        Ok(self.pos)
    }
}

#[inline]
fn process_gvcf_line_bytes(
    line_slice: &[u8],
    contig_bytes: &[u8],
    effective_end: u32,
    saw_target_contig: &mut bool,
    packer: &mut RegionWindowPacker,
    filter_intervals: Option<&[TargetInterval]>,
) -> Result<bool> {
    if line_slice.is_empty() || line_slice[0] == b'#' {
        return Ok(false);
    }
    let Some(tab_idx) = find_byte(line_slice, b'\t') else {
        return Ok(false);
    };
    let chrom = &line_slice[..tab_idx];
    if chrom != contig_bytes {
        return Ok(*saw_target_contig);
    }
    *saw_target_contig = true;
    match parse_gvcf_line_after_chrom(chrom, &line_slice[tab_idx + 1..])? {
        Some(ParsedGvcfRecord::RefBlock { block: rb, .. }) => {
            if rb.start > effective_end {
                // Coordinate-sorted within contig: can stop reading this chunk
                return Ok(true);
            }
            if filter_intervals.is_none_or(|ivs| overlaps_sorted_intervals(ivs, rb.start, rb.end)) {
                packer.push_ref_block(rb);
            }
        }
        Some(ParsedGvcfRecord::Variant { record: var, .. }) => {
            if var.pos > effective_end {
                return Ok(true);
            }
            if filter_intervals
                .is_none_or(|ivs| overlaps_sorted_intervals(ivs, var.pos, var.end_pos()))
            {
                packer.push_variant(var);
            }
        }
        None => {}
    }
    Ok(false)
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
    let target_intervals = target_intervals.map(|intervals| {
        let mut sorted = intervals.to_vec();
        TargetRegions::coalesce_in_place(&mut sorted);
        sorted
    });
    let target_intervals = target_intervals.as_deref();
    let (chunks, effective_end) = match target_intervals {
        None => (
            sample.index.query_chunks(contig_name, sub_start, sub_end)?,
            sub_end,
        ),
        Some(intervals) => {
            let mut all_chunks = Vec::new();
            let mut max_end = 0u32;
            let mut has_overlap = false;
            for iv in intervals {
                if !iv.overlaps(sub_start, sub_end) {
                    continue;
                }
                has_overlap = true;
                let cs = iv.start.max(sub_start);
                let ce = iv.end.min(sub_end);
                max_end = max_end.max(ce);
                let sub = sample.index.query_chunks(contig_name, cs, ce)?;
                all_chunks.extend(sub);
            }
            if !has_overlap {
                return Ok(Vec::new());
            }
            (coalesce_chunks(&mut all_chunks), max_end.min(sub_end))
        }
    };
    if chunks.is_empty() {
        return Ok(Vec::new());
    }

    let pread_reader = PreadFileReader::from_sample(sample)?;
    let mut reader = bgzf::io::Reader::new(pread_reader);
    let mut packer = RegionWindowPacker::new(sub_start, sub_end, window_size);
    let mut line_buf: Vec<u8> = Vec::with_capacity(512);
    let contig_bytes = contig_name.as_bytes();

    // Track the highest virtual position already consumed so coalesced or adjacent chunks
    // never re-parse a line that crossed a chunk boundary.
    let mut highest_vpos: Option<bgzf::VirtualPosition> = None;
    let mut saw_target_contig = false;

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

        while !line_buf.is_empty() || reader.virtual_position() < chunk.end() {
            let avail = reader.fill_buf()?;
            if avail.is_empty() {
                if !line_buf.is_empty() {
                    let line_slice = line_buf.strip_suffix(b"\r").unwrap_or(&line_buf);
                    let stop = process_gvcf_line_bytes(
                        line_slice,
                        contig_bytes,
                        effective_end,
                        &mut saw_target_contig,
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

            if line_buf.is_empty() {
                if let Some(nl_idx) = find_byte(avail, b'\n') {
                    let raw = &avail[..nl_idx];
                    let line_slice = raw.strip_suffix(b"\r").unwrap_or(raw);
                    let stop = process_gvcf_line_bytes(
                        line_slice,
                        contig_bytes,
                        effective_end,
                        &mut saw_target_contig,
                        &mut packer,
                        target_intervals,
                    )?;
                    reader.consume(nl_idx + 1);
                    if stop {
                        break 'chunks;
                    }
                    continue;
                }
            }

            if let Some(nl_idx) = find_byte(avail, b'\n') {
                line_buf.extend_from_slice(&avail[..nl_idx]);
                reader.consume(nl_idx + 1);
                let line_slice = line_buf.strip_suffix(b"\r").unwrap_or(&line_buf);
                let stop = process_gvcf_line_bytes(
                    line_slice,
                    contig_bytes,
                    effective_end,
                    &mut saw_target_contig,
                    &mut packer,
                    target_intervals,
                )?;
                line_buf.clear();
                if stop {
                    break 'chunks;
                }
            } else {
                line_buf.extend_from_slice(avail);
                let len = avail.len();
                reader.consume(len);
            }
        }
        highest_vpos = Some(reader.virtual_position());
    }

    sample.record_read_offset(reader.get_ref().pos);
    Ok(packer.into_non_empty_windows())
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

    let mut windows = read_sample_sub_region(
        sample,
        &region.contig_name,
        sub_start,
        sub_end,
        region.window_size,
        Some(&sorted_ivs),
    )?;
    windows.retain(|(win_id, _)| {
        let (ws, we) = region.window_bounds(*win_id);
        overlaps_sorted_intervals(&sorted_ivs, ws, we)
    });
    Ok(windows)
}

/// Seeks directly to the BGZF chunks overlapping `region` in `sample.vcf_path`, parses all
/// overlapping DeepVariant records (`RefBlock` and `VariantRecord`), and packs them into
/// 100 kb `PackedWindowBuffer`s.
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

/// Utility helper to write a BGZF-compressed `.g.vcf.gz` file and its `.tbi` Tabix index
/// from raw VCF text. Used for testing and self-contained fixture creation.
pub fn write_indexed_gvcf_from_str(vcf_gz_path: &Path, vcf_text: &str) -> Result<()> {
    use std::io::Write;

    let file = File::create(vcf_gz_path)
        .with_context(|| format!("failed to create {}", vcf_gz_path.display()))?;
    let mut writer = bgzf::io::Writer::new(file);
    let mut indexer = tabix::index::Indexer::default();
    indexer.set_header(csi::binning_index::index::header::Builder::vcf().build());

    for raw_line in vcf_text.lines() {
        let line = raw_line.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let start_vpos = writer.virtual_position();
        writer.write_all(line.as_bytes())?;
        writer.write_all(b"\n")?;
        let end_vpos = writer.virtual_position();

        if !line.starts_with('#') {
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() >= 8 {
                let chrom = fields[0];
                let pos: usize = fields[1].parse()?;
                let ref_len = fields[3].len();
                let info = fields[7];

                let mut end_pos = pos + ref_len.saturating_sub(1);
                for token in info.split(';') {
                    if let Some(end_str) = token.strip_prefix("END=") {
                        if let Ok(parsed_end) = end_str.parse::<usize>() {
                            end_pos = parsed_end.max(pos);
                        }
                    }
                }

                let start_p = Position::try_from(pos)?;
                let end_p = Position::try_from(end_pos)?;
                indexer.add_record(chrom, start_p, end_p, Chunk::new(start_vpos, end_vpos))?;
            }
        }
    }

    writer.finish()?;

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

        let meta = load_cohort_metadata(&[s1_path.clone()])?;
        assert_eq!(meta.samples.len(), 1);
        assert_eq!(meta.samples[0].sample_name, "HG001");
        assert_eq!(meta.contigs.len(), 2);
        assert_eq!(meta.contigs[0].name, "chr1");
        assert_eq!(meta.contigs[0].length, Some(250_000));

        // Plan macro-regions with 200kb macro-region and 100kb micro-windows
        let regions = plan_macro_regions(&meta.contigs, 200_000, 100_000);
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
    fn test_compact_tabix_index_gap_and_tail_min_offset_filtering() -> Result<()> {
        use noodles::csi::binning_index::index::reference_sequence::Bin;

        // Bin 4681 covers 0-based [0, 16384), bin 4682 covers [16384, 32768),
        // bin 4684 covers [49152, 65536), and parent bin 0 covers the entire contig.
        let early_chunk = Chunk::new(
            bgzf::VirtualPosition::from(100),
            bgzf::VirtualPosition::from(200),
        );
        let span_chunk = Chunk::new(
            bgzf::VirtualPosition::from(150),
            bgzf::VirtualPosition::from(450),
        );
        let mid_chunk = Chunk::new(
            bgzf::VirtualPosition::from(250),
            bgzf::VirtualPosition::from(350),
        );
        let tail_chunk = Chunk::new(
            bgzf::VirtualPosition::from(500),
            bgzf::VirtualPosition::from(700),
        );
        let bins = [
            (0usize, Bin::new(vec![span_chunk])),
            (4681usize, Bin::new(vec![early_chunk])),
            (4682usize, Bin::new(vec![mid_chunk])),
            (4684usize, Bin::new(vec![tail_chunk])),
        ]
        .into_iter()
        .collect();

        // Linear index has slots for [0..16384), [16384..32768), [32768..49152) (0 gap), [49152..65536).
        // `from_tabix` backward-fills interior gap slot [32768..49152) to 500 (matching htslib).
        let linear = vec![
            bgzf::VirtualPosition::from(100),
            bgzf::VirtualPosition::from(250),
            bgzf::VirtualPosition::default(),
            bgzf::VirtualPosition::from(500),
        ];
        let rs = CsiReferenceSequence::new(bins, linear, None);
        let compact = CompactContigIndex::from_tabix(&rs).expect("non-empty bins");

        // Query in [16384..32768) has min_offset=250: clamps bin 0's spanning chunk start from 150 -> 250
        // and coalesces with mid_chunk (250..350).
        assert_eq!(
            compact.query(14, 5, 17_000, 30_000)?,
            vec![Chunk::new(
                bgzf::VirtualPosition::from(250),
                bgzf::VirtualPosition::from(450),
            )]
        );

        // Interior 16 kb gap [32768..49152) backward-fills min_offset=500: skips span_chunk (end=450 <= 500).
        assert!(compact.query(14, 5, 35_000, 40_000)?.is_empty());

        // Beyond last linear-index bin (>= 65536): falls back to last=500 so early/spanning chunks are filtered out.
        assert!(compact.query(14, 5, 80_000, 90_000)?.is_empty());

        // Tail region overlapping bin 4684 returns tail_chunk cleanly.
        assert_eq!(compact.query(14, 5, 50_000, 90_000)?, vec![tail_chunk]);

        Ok(())
    }
}
