use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, anyhow, bail};
use noodles::bgzf;
use noodles::core::Position;
use noodles::core::region::Interval;
use noodles::csi::{self, BinningIndex, binning_index::index::reference_sequence::bin::Chunk};
use noodles::tabix;

use crate::parser::{ParsedGvcfRecord, RegionWindowPacker, parse_gvcf_line};
use crate::schema::PackedWindowBuffer;

/// In-memory representation of a sample's `.tbi` or `.csi` index.
/// Keeping the index in memory (~50-100 KB per sample) avoids opening index file descriptors
/// during parallel macro-region sweeps.
#[derive(Debug, Clone)]
pub enum LoadedIndex {
    Tabix(tabix::Index),
    Csi(csi::Index),
}

impl LoadedIndex {
    /// Automatically detects and loads `<vcf_path>.tbi` or `<vcf_path>.csi`.
    pub fn load_for_vcf(vcf_path: &Path) -> Result<Self> {
        let mut tbi_os = vcf_path.as_os_str().to_os_string();
        tbi_os.push(".tbi");
        let tbi_path = PathBuf::from(tbi_os);
        if tbi_path.exists() {
            let idx = tabix::fs::read(&tbi_path)
                .with_context(|| format!("failed to read tabix index {}", tbi_path.display()))?;
            return Ok(LoadedIndex::Tabix(idx));
        }

        let mut csi_os = vcf_path.as_os_str().to_os_string();
        csi_os.push(".csi");
        let csi_path = PathBuf::from(csi_os);
        if csi_path.exists() {
            let idx = csi::fs::read(&csi_path)
                .with_context(|| format!("failed to read CSI index {}", csi_path.display()))?;
            return Ok(LoadedIndex::Csi(idx));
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
        let header = match self {
            LoadedIndex::Tabix(idx) => idx.header(),
            LoadedIndex::Csi(idx) => idx.header(),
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

    /// Returns true if this index contains at least one non-empty bin for `contig_name`.
    pub fn has_contig_data(&self, contig_name: &str) -> bool {
        let header = match self {
            LoadedIndex::Tabix(idx) => idx.header(),
            LoadedIndex::Csi(idx) => idx.header(),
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
        let header = match self {
            LoadedIndex::Tabix(idx) => idx.header(),
            LoadedIndex::Csi(idx) => idx.header(),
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

        let start_pos = Position::try_from(start_1based.max(1) as usize)
            .map_err(|e| anyhow!("invalid start position {}: {}", start_1based, e))?;
        let end_pos = Position::try_from(end_1based.max(start_1based.max(1)) as usize)
            .map_err(|e| anyhow!("invalid end position {}: {}", end_1based, e))?;
        let interval = Interval::from(start_pos..=end_pos);

        let mut chunks = match self {
            LoadedIndex::Tabix(idx) => idx.query(ref_seq_id, interval)?,
            LoadedIndex::Csi(idx) => idx.query(ref_seq_id, interval)?,
        };

        Ok(coalesce_chunks(&mut chunks))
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

/// Metadata and in-memory index for a single input sample gVCF.
#[derive(Debug, Clone)]
pub struct SampleDataset {
    pub sample_id: u32,
    pub sample_name: String,
    pub vcf_path: PathBuf,
    pub index: LoadedIndex,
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
            .filter(|c| self.samples.iter().any(|s| s.index.has_contig_data(&c.name)))
            .cloned()
            .collect()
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
pub(crate) fn overlaps_sorted_intervals(intervals: &[TargetInterval], start: u32, end: u32) -> bool {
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

/// Reads the header of a single BGZF-compressed `.g.vcf.gz` file to extract its sample name
/// and `##contig` lines, then immediately closes the file descriptor.
fn inspect_gvcf_header(vcf_path: &Path) -> Result<(String, Vec<(String, Option<u32>)>)> {
    let file = File::open(vcf_path)
        .with_context(|| format!("failed to open gVCF {}", vcf_path.display()))?;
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

/// Loads all sample `.tbi`/`.csi` indexes into memory and extracts sample names and contigs.
pub fn load_cohort_metadata(vcf_paths: &[PathBuf]) -> Result<CohortMetadata> {
    if vcf_paths.is_empty() {
        bail!("no input gVCF files provided");
    }

    let mut samples = Vec::with_capacity(vcf_paths.len());
    let mut contig_order: Vec<String> = Vec::new();
    let mut contig_lengths: HashMap<String, Option<u32>> = HashMap::new();
    let mut seen_samples: HashMap<String, PathBuf> = HashMap::new();

    for (idx, path) in vcf_paths.iter().enumerate() {
        let index = LoadedIndex::load_for_vcf(path)?;
        let (sample_name, header_contigs) = inspect_gvcf_header(path)?;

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
    let aligned_macro_size = ((macro_region_size.max(window_size) + window_size - 1) / window_size)
        * window_size;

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
            let end = start
                .saturating_add(aligned_macro_size - 1)
                .min(total_len);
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

/// Seeks directly to the BGZF chunks overlapping `region` in `sample.vcf_path`, parses all
/// overlapping DeepVariant records (`RefBlock` and `VariantRecord`), and packs them into
/// 100 kb `PackedWindowBuffer`s. The file handle is closed upon return.
pub fn read_sample_macro_region(
    sample: &SampleDataset,
    region: &MacroRegion,
) -> Result<Vec<(u32, PackedWindowBuffer)>> {
    let chunks = match &region.target_intervals {
        None => sample
            .index
            .query_chunks(&region.contig_name, region.start, region.end)?,
        Some(intervals) => {
            let mut all_chunks = Vec::new();
            for iv in intervals {
                let sub = sample
                    .index
                    .query_chunks(&region.contig_name, iv.start, iv.end)?;
                all_chunks.extend(sub);
            }
            coalesce_chunks(&mut all_chunks)
        }
    };
    let effective_end = region
        .target_intervals
        .as_ref()
        .and_then(|ivs| ivs.last().map(|iv| iv.end))
        .unwrap_or(region.end)
        .min(region.end);

    read_sample_chunks_filtered(sample, region, &chunks, effective_end, None)
}

/// Seeks directly to the BGZF chunks overlapping `intervals` in `sample.vcf_path`, parses only
/// DeepVariant records overlapping at least one interval in `intervals`, and packs them into
/// 100 kb `PackedWindowBuffer`s for windows overlapping `intervals`. Returns immediately without
/// opening `sample.vcf_path` if `intervals` is empty.
pub fn read_sample_intervals(
    sample: &SampleDataset,
    region: &MacroRegion,
    intervals: &[TargetInterval],
) -> Result<Vec<(u32, PackedWindowBuffer)>> {
    if intervals.is_empty() {
        return Ok(Vec::new());
    }
    let mut sorted_ivs = intervals.to_vec();
    TargetRegions::coalesce_in_place(&mut sorted_ivs);

    let mut all_chunks = Vec::new();
    for iv in &sorted_ivs {
        let q_start = iv.start.max(1);
        let q_end = iv.end.min(region.end);
        if q_start > q_end {
            continue;
        }
        let sub = sample
            .index
            .query_chunks(&region.contig_name, q_start, q_end)?;
        all_chunks.extend(sub);
    }
    let chunks = coalesce_chunks(&mut all_chunks);
    if chunks.is_empty() {
        return Ok(Vec::new());
    }

    let effective_end = sorted_ivs
        .last()
        .map_or(region.end, |iv| iv.end)
        .min(region.end);

    let windows = read_sample_chunks_filtered(
        sample,
        region,
        &chunks,
        effective_end,
        Some(&sorted_ivs),
    )?;
    Ok(windows
        .into_iter()
        .filter(|(win_id, _)| {
            let (win_start, win_end) = region.window_bounds(*win_id);
            overlaps_sorted_intervals(&sorted_ivs, win_start, win_end)
        })
        .collect())
}

fn read_sample_chunks_filtered(
    sample: &SampleDataset,
    region: &MacroRegion,
    chunks: &[Chunk],
    effective_end: u32,
    filter_intervals: Option<&[TargetInterval]>,
) -> Result<Vec<(u32, PackedWindowBuffer)>> {
    if chunks.is_empty() {
        return Ok(Vec::new());
    }

    let file = File::open(&sample.vcf_path)
        .with_context(|| format!("failed to open {}", sample.vcf_path.display()))?;
    let mut reader = bgzf::io::Reader::new(BufReader::new(file));
    let mut packer = RegionWindowPacker::new(region.start, region.end, region.window_size);
    let mut line_buf: Vec<u8> = Vec::with_capacity(512);

    // Track the highest virtual position already consumed so coalesced or adjacent chunks
    // never re-parse a line that crossed a chunk boundary.
    let mut highest_vpos: Option<bgzf::VirtualPosition> = None;

    for chunk in chunks {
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

        while reader.virtual_position() < chunk.end() {
            line_buf.clear();
            let n = reader.read_until(b'\n', &mut line_buf)?;
            if n == 0 {
                break;
            }
            if line_buf.first() == Some(&b'#') {
                continue;
            }

            // Quick contig check before full parse in case a BGZF block spans a contig boundary
            let line_slice = line_buf.strip_suffix(b"\n").unwrap_or(&line_buf);
            let line_slice = line_slice.strip_suffix(b"\r").unwrap_or(line_slice);
            if line_slice.is_empty() {
                continue;
            }
            let Some(tab_idx) = line_slice.iter().position(|&b| b == b'\t') else {
                continue;
            };
            if &line_slice[..tab_idx] != region.contig_name.as_bytes() {
                continue;
            }

            match parse_gvcf_line(line_slice)? {
                Some(ParsedGvcfRecord::RefBlock { block: rb, .. }) => {
                    if rb.start > effective_end {
                        // Coordinate-sorted within contig: can stop reading this chunk
                        break;
                    }
                    if filter_intervals
                        .is_none_or(|ivs| overlaps_sorted_intervals(ivs, rb.start, rb.end))
                    {
                        packer.push_ref_block(rb);
                    }
                }
                Some(ParsedGvcfRecord::Variant { record: var, .. }) => {
                    if var.pos > effective_end {
                        break;
                    }
                    if filter_intervals
                        .is_none_or(|ivs| overlaps_sorted_intervals(ivs, var.pos, var.end_pos()))
                    {
                        packer.push_variant(var);
                    }
                }
                None => {}
            }
        }
        highest_vpos = Some(reader.virtual_position());
    }

    Ok(packer.into_non_empty_windows())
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
            Some(&[
                TargetInterval {
                    start: 100,
                    end: 200
                },
                TargetInterval {
                    start: 1000,
                    end: 3001
                }
            ][..])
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
}
