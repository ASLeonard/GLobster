use std::borrow::Cow;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, Read};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Context, Result, anyhow, bail};
use noodles::bcf;
use noodles::bgzf::VirtualPosition;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::record::ReferenceBases as _;
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record_buf::info::field::{
    Value as InfoValue, value::Array as InfoArray,
};
use noodles::vcf::variant::record_buf::samples::sample::value::{
    Array as SampleArray, Value as SampleValue,
};
use rayon::prelude::*;
use smallvec::SmallVec;

use crate::genotyper::{
    FilterConfig, FormatAggregator, MergedSiteRecord, NoCallReason, RichInfoAccum, RichInfoFields,
    SampleColumns, SampleGenotypeCall, SiteFilter, advance_sample_cursors, apply_sample_masking,
    compute_sample_allele_aq, expand_local_call_to_dense, finalize_merged_site,
    genotype_sample_with_cursors, localize_dense_call, record_site_evidence,
    resolve_effective_ploidy,
};
use crate::index::{
    ContigInfo, FastBgzfReader, LoadedIndex, MacroRegion, PreadFileReader, SampleCallerProvenance,
    TargetInterval, TargetRegions, coalesce_chunks, overlaps_sorted_intervals,
    parse_caller_provenance_line, parse_contig_header_line,
};
use crate::parser::{
    parse_ad_slice, parse_f32_fast, parse_filter_status, parse_gt, parse_pl_slice,
    parse_u8_clamped, parse_u16_clamped, parse_u32_fast, parse_vaf_slice,
};
use crate::pl::{allele_matches_padded, diploid_pl_index};
use crate::ploidy::{ContigPloidyContext, EffectivePloidy};
use crate::schema::{
    AlleleBytes, FilterStatus, GenotypeAllele, PackedWindowBuffer, REF_FLAG_HAPLOID,
    REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT, REF_FLAG_PHASED, RefBlock, VariantRecord,
};
use crate::unifier::{
    UnifiedSite, format_uncalled_alt, has_called_spanning_deletion, is_local_allele_called,
    is_qualifying_variant,
};
use crate::writer::OutputFormat;

/// Loaded metadata, cached file handle, and index for an existing population VCF/BCF (`--pVCF`).
#[derive(Debug, Clone)]
pub struct BasePvcfDataset {
    pub path: PathBuf,
    pub format: OutputFormat,
    pub index: LoadedIndex,
    pub sample_names: Vec<String>,
    pub contigs: Vec<ContigInfo>,
    pub sample_provenance: Vec<SampleCallerProvenance>,
    file: Arc<File>,
    bcf_header: Option<Arc<noodles::vcf::Header>>,
}

/// Lustre stripe-aligned read buffer size (1 MiB) for sequential `--pvcf` chunk scans.
const PVCF_READ_BUF_BYTES: usize = 1024 * 1024;

impl BasePvcfDataset {
    /// Opens an indexed population VCF/BCF (`.vcf.gz`, `.bgz`, or `.bcf`), loads its
    /// `.tbi`/`.csi` index into memory, and extracts its contigs, sample names, and provenance.
    pub fn load(path: &Path) -> Result<Self> {
        let format = OutputFormat::from_path(path).with_context(|| {
            format!(
                "--pvcf requires a BGZF-compressed and indexed population VCF/BCF (.vcf.gz, .bgz, or .bcf), got {}",
                path.display()
            )
        })?;

        let index = LoadedIndex::load_for_vcf(path).with_context(|| {
            format!(
                "missing required .tbi or .csi index for --pvcf {}",
                path.display()
            )
        })?;

        let file = Arc::new(
            File::open(path)
                .with_context(|| format!("failed to open --pvcf {}", path.display()))?,
        );

        let meta = match format {
            OutputFormat::VcfBgzf => inspect_pvcf_bgzf_header(path, &file, &index)?,
            OutputFormat::Bcf => inspect_pvcf_bcf_header(path, &file, &index)?,
        };

        if meta.sample_names.is_empty() {
            bail!(
                "--pvcf {} contains no sample columns in header",
                path.display()
            );
        }

        Ok(Self {
            path: path.to_path_buf(),
            format,
            index,
            sample_names: meta.sample_names,
            contigs: meta.contigs,
            sample_provenance: meta.sample_provenance,
            file,
            bcf_header: meta.bcf_header.map(Arc::new),
        })
    }

    /// Reads only the header of an existing `--pvcf` (`.vcf.gz`, `.bgz`, or `.bcf`) to return
    /// its sample count for upfront `--memory-budget` window-size sizing.
    pub fn sample_count(path: &Path) -> Result<usize> {
        let format = OutputFormat::from_path(path).with_context(|| {
            format!(
                "--pvcf requires a BGZF-compressed and indexed population VCF/BCF (.vcf.gz, .bgz, or .bcf), got {}",
                path.display()
            )
        })?;
        let file = File::open(path)
            .with_context(|| format!("failed to open --pvcf {}", path.display()))?;
        let pread = PreadFileReader::from_borrowed_or_open(&file, path, 64 * 1024)?;
        match format {
            OutputFormat::VcfBgzf => {
                let mut reader = FastBgzfReader::new(pread);
                let mut line_buf = String::new();
                loop {
                    line_buf.clear();
                    if reader.read_line(&mut line_buf)? == 0 {
                        break;
                    }
                    let line = line_buf.trim_end_matches(&['\r', '\n'][..]);
                    if line.starts_with("#CHROM\t") {
                        return Ok(line.split('\t').count().saturating_sub(9));
                    } else if !line.starts_with('#') {
                        break;
                    }
                }
                bail!("missing #CHROM header line in --pvcf {}", path.display());
            }
            OutputFormat::Bcf => {
                let mut reader = bcf::io::Reader::new(pread);
                let (header, _) = read_bcf_header_vcf45_compat(&mut reader).with_context(|| {
                    format!("failed to read BCF header from --pvcf {}", path.display())
                })?;
                Ok(header.sample_names().len())
            }
        }
    }
}

fn parse_structured_header_fields(inner: &str) -> Vec<(String, String)> {
    let mut fields = Vec::new();
    let bytes = inner.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        while i < bytes.len() && (bytes[i] == b',' || bytes[i] == b' ') {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let key_start = i;
        while i < bytes.len() && bytes[i] != b'=' {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let key = inner[key_start..i].trim().to_string();
        i += 1;
        let val = if i < bytes.len() && bytes[i] == b'"' {
            i += 1;
            let mut unescaped = String::new();
            while i < bytes.len() {
                if bytes[i] == b'\\' && i + 1 < bytes.len() {
                    unescaped.push(bytes[i + 1] as char);
                    i += 2;
                } else if bytes[i] == b'"' {
                    i += 1;
                    break;
                } else {
                    unescaped.push(bytes[i] as char);
                    i += 1;
                }
            }
            unescaped
        } else {
            let val_start = i;
            while i < bytes.len() && bytes[i] != b',' {
                i += 1;
            }
            inner[val_start..i].trim().to_string()
        };
        if !key.is_empty() {
            fields.push((key, val));
        }
    }
    fields
}

#[derive(Default)]
struct PvcfHeaderProvenanceCollector {
    top_level_entries: Vec<(String, String)>,
    profiles: std::collections::HashMap<String, SampleCallerProvenance>,
    profile_counts: Vec<(String, usize)>,
}

impl PvcfHeaderProvenanceCollector {
    fn feed_line(&mut self, line: &str) {
        if let Some((k, v)) = parse_caller_provenance_line(line) {
            if !self
                .top_level_entries
                .iter()
                .any(|(ek, ev)| ek == k && ev == v)
            {
                self.top_level_entries.push((k.to_string(), v.to_string()));
            }
        } else if let Some(inner) = line
            .strip_prefix("##GLobster_input_profile=<")
            .and_then(|s| s.strip_suffix('>'))
        {
            let mut id: Option<String> = None;
            let mut count: usize = 0;
            let mut entries = Vec::new();
            for (k, v) in parse_structured_header_fields(inner) {
                match k.as_str() {
                    "ID" => id = Some(v),
                    "Count" => count = v.parse::<usize>().unwrap_or(0),
                    "Caller" if v == "unknown" => {}
                    _ => entries.push((k, v)),
                }
            }
            if let Some(pid) = id {
                if count > 0 {
                    self.profile_counts.push((pid.clone(), count));
                }
                self.profiles.insert(pid, SampleCallerProvenance { entries });
            }
        }
    }

    fn into_sample_provenance(self, num_samples: usize) -> Vec<SampleCallerProvenance> {
        if !self.profiles.is_empty() {
            let mut out = Vec::with_capacity(num_samples);
            for (pid, count) in &self.profile_counts {
                let prov = self.profiles.get(pid).cloned().unwrap_or_default();
                for _ in 0..*count {
                    if out.len() == num_samples {
                        break;
                    }
                    out.push(prov.clone());
                }
            }
            while out.len() < num_samples {
                out.push(SampleCallerProvenance::default());
            }
            out
        } else {
            let shared = SampleCallerProvenance {
                entries: self.top_level_entries,
            };
            vec![shared; num_samples]
        }
    }
}

fn finalize_pvcf_contigs(
    mut raw_contigs: Vec<(String, Option<u32>)>,
    mut seen_contigs: HashSet<String>,
    index: &LoadedIndex,
) -> Vec<ContigInfo> {
    for idx_contig in index.reference_sequence_names() {
        if seen_contigs.insert(idx_contig.clone()) {
            raw_contigs.push((idx_contig, None));
        }
    }
    raw_contigs
        .into_iter()
        .enumerate()
        .map(|(i, (name, length))| ContigInfo {
            id: i as u16,
            name,
            length,
        })
        .collect()
}

struct PvcfHeaderMetadata {
    sample_names: Vec<String>,
    contigs: Vec<ContigInfo>,
    sample_provenance: Vec<SampleCallerProvenance>,
    bcf_header: Option<noodles::vcf::Header>,
}

fn inspect_pvcf_bgzf_header(
    path: &Path,
    file: &File,
    index: &LoadedIndex,
) -> Result<PvcfHeaderMetadata> {
    let pread = PreadFileReader::from_borrowed_file(file, 64 * 1024)
        .with_context(|| format!("failed to borrow --pvcf {}", path.display()))?;
    let mut reader = FastBgzfReader::new(pread);
    let mut line_buf = String::new();
    let mut raw_contigs: Vec<(String, Option<u32>)> = Vec::new();
    let mut seen_contigs = HashSet::new();
    let mut prov_collector = PvcfHeaderProvenanceCollector::default();
    let mut sample_names: Option<Vec<String>> = None;

    loop {
        line_buf.clear();
        let n = reader
            .read_line(&mut line_buf)
            .with_context(|| format!("failed reading header from --pvcf {}", path.display()))?;
        if n == 0 {
            break;
        }
        let line = line_buf.trim_end_matches(&['\r', '\n'][..]);
        if line.starts_with("##contig=<") {
            if let Some((name, len)) = parse_contig_header_line(line)
                && seen_contigs.insert(name.clone())
            {
                raw_contigs.push((name, len));
            }
        } else if line.starts_with("##") {
            prov_collector.feed_line(line);
        } else if line.starts_with("#CHROM\t") {
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 10 {
                bail!(
                    "--pvcf {} #CHROM header has fewer than 10 columns",
                    path.display()
                );
            }
            sample_names = Some(fields[9..].iter().map(|s| (*s).to_string()).collect());
            break;
        } else if !line.starts_with('#') {
            break;
        }
    }

    let contigs = finalize_pvcf_contigs(raw_contigs, seen_contigs, index);
    let samples = sample_names
        .ok_or_else(|| anyhow!("missing #CHROM header line in --pvcf {}", path.display()))?;
    let sample_provenance = prov_collector.into_sample_provenance(samples.len());
    Ok(PvcfHeaderMetadata {
        sample_names: samples,
        contigs,
        sample_provenance,
        bcf_header: None,
    })
}

/// Rewrites VCF v4.5 local-allele `Number=LA`/`LR`/`LG` in `##FORMAT` header lines to
/// `Number=.` solely for in-memory `noodles-vcf 0.97` header parsing (which lacks parser arms
/// for `LA`/`LR`/`LG` despite defining them internally). Emitted files retain the spec tokens.
pub(crate) fn sanitize_vcf45_local_number_line(line: &str) -> Cow<'_, str> {
    if line == "##fileformat=VCFv4.5" {
        Cow::Borrowed("##fileformat=VCFv4.4")
    } else if line.starts_with("##FORMAT=<")
        && (line.contains(",Number=LR,")
            || line.contains(",Number=LA,")
            || line.contains(",Number=LG,"))
    {
        let replaced = line
            .replace(",Number=LR,", ",Number=.,")
            .replace(",Number=LA,", ",Number=.,")
            .replace(",Number=LG,", ",Number=.,");
        Cow::Owned(replaced)
    } else {
        Cow::Borrowed(line)
    }
}

/// Reads a BCF header via `noodles-bcf`'s low-level header reader while sanitizing VCF v4.5
/// `Number=LA`/`LR`/`LG` lines for `noodles-vcf`, returning both the parsed `vcf::Header` (with
/// string maps populated) and the unmodified raw header text.
pub(crate) fn read_bcf_header_vcf45_compat<R: Read>(
    reader: &mut bcf::io::Reader<R>,
) -> Result<(noodles::vcf::Header, String)> {
    let mut hr = reader.header_reader();
    let magic = hr.read_magic_number()?;
    if magic != *b"BCF" {
        bail!("invalid BCF magic number");
    }
    let _ver = hr.read_format_version()?;
    let mut raw_hr = hr.raw_vcf_header_reader()?;
    let mut raw_text = String::new();
    raw_hr.read_to_string(&mut raw_text)?;
    raw_hr.discard_to_end()?;

    let mut parser = noodles::vcf::header::Parser::default();
    let mut string_maps = noodles::vcf::header::StringMaps::default();
    for line in raw_text.lines() {
        let trimmed = line.trim_end_matches('\r');
        if trimmed.is_empty() {
            continue;
        }
        let sanitized = sanitize_vcf45_local_number_line(trimmed);
        let entry = parser.parse_partial(sanitized.as_bytes())?;
        string_maps.insert_entry(&entry)?;
    }
    let mut header = parser.finish()?;
    *header.string_maps_mut() = string_maps;
    Ok((header, raw_text))
}

fn inspect_pvcf_bcf_header(
    path: &Path,
    file: &File,
    index: &LoadedIndex,
) -> Result<PvcfHeaderMetadata> {
    let pread = PreadFileReader::from_borrowed_file(file, 64 * 1024)
        .with_context(|| format!("failed to borrow --pvcf {}", path.display()))?;
    let mut reader = bcf::io::Reader::new(pread);
    let (header, raw_text) = read_bcf_header_vcf45_compat(&mut reader)
        .with_context(|| format!("failed to read BCF header from --pvcf {}", path.display()))?;

    let sample_names: Vec<String> = header.sample_names().iter().cloned().collect();
    let mut prov_collector = PvcfHeaderProvenanceCollector::default();
    for line in raw_text.lines() {
        prov_collector.feed_line(line);
    }
    let sample_provenance = prov_collector.into_sample_provenance(sample_names.len());

    let mut raw_contigs: Vec<(String, Option<u32>)> = Vec::new();
    let mut seen_contigs = HashSet::new();

    for (name, contig_map) in header.contigs() {
        let len = contig_map.length().and_then(|l| u32::try_from(l).ok());
        if seen_contigs.insert(name.clone()) {
            raw_contigs.push((name.clone(), len));
        }
    }
    let contigs = finalize_pvcf_contigs(raw_contigs, seen_contigs, index);

    Ok(PvcfHeaderMetadata {
        sample_names,
        contigs,
        sample_provenance,
        bcf_header: Some(header),
    })
}

/// Population VCF records read across a single `MacroRegion`, bucketed into per-Micro-Window
/// owned records (`win_start <= site.pos <= win_end`) and upstream spanning records
/// (`site.pos < win_start && site.end_pos() >= win_start`).
#[derive(Debug, Default)]
pub struct PvcfMacroRegionData {
    pub window_records: Vec<Vec<MergedSiteRecord>>,
    pub spanning_records: Vec<Vec<MergedSiteRecord>>,
}

impl PvcfMacroRegionData {
    fn new(num_windows: usize) -> Self {
        Self {
            window_records: (0..num_windows).map(|_| Vec::new()).collect(),
            spanning_records: (0..num_windows).map(|_| Vec::new()).collect(),
        }
    }

    fn push_record(&mut self, region: &MacroRegion, rec: MergedSiteRecord) {
        let pos = rec.site.pos;
        let end_pos = rec.site.end_pos();
        if end_pos < region.start || pos > region.end {
            return;
        }
        let num_windows = self.window_records.len();

        let first_span_w = if pos < region.start {
            0
        } else {
            let own_w = ((pos - region.start) / region.window_size) as usize;
            own_w + 1
        };
        let last_span_w = ((end_pos.min(region.end) - region.start) / region.window_size) as usize;
        if first_span_w <= last_span_w {
            for dst in self
                .spanning_records
                .iter_mut()
                .take(last_span_w.min(num_windows - 1) + 1)
                .skip(first_span_w)
            {
                dst.push(rec.clone());
            }
        }

        if pos >= region.start {
            let own_w = ((pos - region.start) / region.window_size) as usize;
            if own_w < num_windows {
                self.window_records[own_w].push(rec);
            }
        }
    }
}

fn query_pvcf_region_chunks(pvcf: &BasePvcfDataset, region: &MacroRegion) -> Result<Vec<Chunk>> {
    match &region.target_intervals {
        None => pvcf
            .index
            .query_chunks(&region.contig_name, region.start, region.end),
        Some(intervals) => {
            let mut all_chunks = Vec::new();
            for iv in intervals {
                let sub = pvcf
                    .index
                    .query_chunks(&region.contig_name, iv.start, iv.end)?;
                all_chunks.extend(sub);
            }
            Ok(coalesce_chunks(&mut all_chunks))
        }
    }
}

/// Reads all population VCF/BCF records overlapping `region` from `pvcf`, partitioned by
/// Micro-Window (`window_records` + upstream `spanning_records`).
pub fn read_pvcf_macro_region(
    pvcf: &BasePvcfDataset,
    region: &MacroRegion,
) -> Result<PvcfMacroRegionData> {
    let (start_win, end_win) = region.window_id_range();
    let num_windows = (end_win - start_win + 1) as usize;
    let mut data = PvcfMacroRegionData::new(num_windows);

    let chunks = query_pvcf_region_chunks(pvcf, region)?;
    if chunks.is_empty() {
        return Ok(data);
    }

    let effective_end = region
        .target_intervals
        .as_ref()
        .and_then(|ivs| ivs.last().map(|iv| iv.end))
        .unwrap_or(region.end)
        .min(region.end);

    match pvcf.format {
        OutputFormat::VcfBgzf => {
            read_pvcf_bgzf_chunks(pvcf, region, &chunks, effective_end, &mut data)?;
        }
        OutputFormat::Bcf => {
            read_pvcf_bcf_chunks(pvcf, region, &chunks, effective_end, &mut data)?;
        }
    }

    Ok(data)
}

fn visit_pvcf_chunks<S>(
    chunks: &[Chunk],
    state: &mut S,
    mut seek: impl FnMut(&mut S, VirtualPosition) -> Result<()>,
    mut vpos: impl FnMut(&mut S) -> VirtualPosition,
    mut read_chunk: impl FnMut(&mut S, VirtualPosition) -> Result<()>,
) -> Result<()> {
    let mut highest_vpos: Option<VirtualPosition> = None;
    for chunk in chunks {
        if let Some(prev_vpos) = highest_vpos {
            if prev_vpos >= chunk.end() {
                continue;
            }
            if chunk.start() > prev_vpos {
                seek(state, chunk.start())?;
            }
        } else {
            seek(state, chunk.start())?;
        }
        read_chunk(state, chunk.end())?;
        highest_vpos = Some(vpos(state));
    }
    Ok(())
}

/// Maximum raw decompressed VCF bytes buffered before dispatching a parallel line-parse batch.
/// Keeps I/O strictly sequential (Lustre-friendly) while parallelizing CPU-bound sample parsing.
const PVCF_BGZF_PARSE_BATCH_BYTES: usize = 16 * 1024 * 1024;
const PVCF_BGZF_PARSE_BATCH_LINES: usize = 4096;
/// Maximum raw BCF bytes/records buffered before dispatching a parallel decode batch.
/// Kept smaller than VCF text because binary BCF expands into heap-allocated `RecordBuf`s.
const PVCF_BCF_PARSE_BATCH_BYTES: usize = 4 * 1024 * 1024;
const PVCF_BCF_PARSE_BATCH_RECORDS: usize = 512;

/// Parses buffered BGZF VCF lines in `raw_bytes` (indexed by `line_spans`) in parallel for
/// `expected_samples`, appends records overlapping `region` up to `effective_end` into `out`
/// in input order, and clears both buffers.
fn flush_pvcf_bgzf_batch(
    raw_bytes: &mut Vec<u8>,
    line_spans: &mut Vec<(usize, usize)>,
    expected_samples: usize,
    region: &MacroRegion,
    effective_end: u32,
    out: &mut PvcfMacroRegionData,
) -> Result<()> {
    if line_spans.is_empty() {
        return Ok(());
    }
    let parsed: Vec<MergedSiteRecord> = if line_spans.len() == 1 {
        let (s, e) = line_spans[0];
        vec![parse_pvcf_line(&raw_bytes[s..e], expected_samples)?]
    } else {
        line_spans
            .par_iter()
            .map(|&(s, e)| parse_pvcf_line(&raw_bytes[s..e], expected_samples))
            .collect::<Result<Vec<_>>>()?
    };
    for rec in parsed {
        if rec.site.pos > effective_end {
            break;
        }
        if rec.site.end_pos() < region.start {
            continue;
        }
        out.push_record(region, rec);
    }
    raw_bytes.clear();
    line_spans.clear();
    Ok(())
}

fn read_pvcf_bgzf_chunks(
    pvcf: &BasePvcfDataset,
    region: &MacroRegion,
    chunks: &[Chunk],
    effective_end: u32,
    out: &mut PvcfMacroRegionData,
) -> Result<()> {
    let pread = PreadFileReader::from_borrowed_or_open(&pvcf.file, &pvcf.path, PVCF_READ_BUF_BYTES)?;
    let mut reader = FastBgzfReader::new(pread);
    let mut line_buf: Vec<u8> = Vec::with_capacity(4096);
    let mut raw_bytes: Vec<u8> = Vec::new();
    let mut line_spans: Vec<(usize, usize)> = Vec::new();
    let expected_samples = pvcf.sample_names.len();
    let contig_bytes = region.contig_name.as_bytes();

    visit_pvcf_chunks(
        chunks,
        &mut reader,
        |r, pos| {
            r.seek(pos)?;
            Ok(())
        },
        |r| r.virtual_position(),
        |r, chunk_end| {
            while r.virtual_position() < chunk_end {
                line_buf.clear();
                let n = r.read_until(b'\n', &mut line_buf)?;
                if n == 0 {
                    break;
                }
                if line_buf.first() == Some(&b'#') {
                    continue;
                }
                let line_slice = line_buf.strip_suffix(b"\n").unwrap_or(&line_buf);
                let line_slice = line_slice.strip_suffix(b"\r").unwrap_or(line_slice);
                if line_slice.is_empty() {
                    continue;
                }
                let Some(tab_idx) = line_slice.iter().position(|&b| b == b'\t') else {
                    continue;
                };
                if &line_slice[..tab_idx] != contig_bytes {
                    continue;
                }
                // Fast-check POS and REF span to stop past effective_end and skip
                // pre-region bin-prefix records without copying or decoding sample columns.
                let after_chrom = &line_slice[tab_idx + 1..];
                if let Some(pos_tab) = after_chrom.iter().position(|&b| b == b'\t')
                    && let Some(pos) = parse_u32_fast(&after_chrom[..pos_tab])
                {
                    if pos > effective_end {
                        break;
                    }
                    let after_pos = &after_chrom[pos_tab + 1..];
                    if let Some(id_tab) = after_pos.iter().position(|&b| b == b'\t') {
                        let after_id = &after_pos[id_tab + 1..];
                        if let Some(ref_tab) = after_id.iter().position(|&b| b == b'\t')
                            && ref_tab > 0
                            && pos.saturating_add((ref_tab - 1) as u32) < region.start
                        {
                            continue;
                        }
                    }
                }

                let start = raw_bytes.len();
                raw_bytes.extend_from_slice(line_slice);
                line_spans.push((start, raw_bytes.len()));

                if raw_bytes.len() >= PVCF_BGZF_PARSE_BATCH_BYTES
                    || line_spans.len() >= PVCF_BGZF_PARSE_BATCH_LINES
                {
                    flush_pvcf_bgzf_batch(
                        &mut raw_bytes,
                        &mut line_spans,
                        expected_samples,
                        region,
                        effective_end,
                        out,
                    )?;
                }
            }
            flush_pvcf_bgzf_batch(
                &mut raw_bytes,
                &mut line_spans,
                expected_samples,
                region,
                effective_end,
                out,
            )
        },
    )
}

/// Decodes buffered BCF `batch` records in parallel using `header` for `expected_samples`,
/// appends records overlapping `region` into `out` in input order, and clears `batch`.
fn flush_pvcf_bcf_batch(
    batch: &mut Vec<bcf::Record>,
    header: &noodles::vcf::Header,
    expected_samples: usize,
    region: &MacroRegion,
    out: &mut PvcfMacroRegionData,
) -> Result<()> {
    if batch.is_empty() {
        return Ok(());
    }
    let parsed: Vec<MergedSiteRecord> = if batch.len() == 1 {
        let rec_buf = RecordBuf::try_from_variant_record(header, &batch[0])?;
        vec![bcf_record_buf_to_merged(&rec_buf, expected_samples)?]
    } else {
        batch
            .par_iter()
            .map(|raw_rec| {
                let rec_buf = RecordBuf::try_from_variant_record(header, raw_rec)?;
                bcf_record_buf_to_merged(&rec_buf, expected_samples)
            })
            .collect::<Result<Vec<_>>>()?
    };
    for merged in parsed {
        if merged.site.end_pos() < region.start {
            continue;
        }
        out.push_record(region, merged);
    }
    batch.clear();
    Ok(())
}

fn read_pvcf_bcf_chunks(
    pvcf: &BasePvcfDataset,
    region: &MacroRegion,
    chunks: &[Chunk],
    effective_end: u32,
    out: &mut PvcfMacroRegionData,
) -> Result<()> {
    let header = pvcf.bcf_header.as_deref().ok_or_else(|| {
        anyhow!(
            "missing cached BCF header for --pvcf {}",
            pvcf.path.display()
        )
    })?;
    let pread = PreadFileReader::from_borrowed_or_open(&pvcf.file, &pvcf.path, PVCF_READ_BUF_BYTES)?;
    let mut reader = bcf::io::Reader::new(pread);
    let expected_samples = pvcf.sample_names.len();
    let mut raw_rec = bcf::Record::default();
    let mut batch: Vec<bcf::Record> = Vec::new();
    let mut batch_bytes = 0usize;

    visit_pvcf_chunks(
        chunks,
        &mut reader,
        |r, pos| {
            r.get_mut().seek(pos)?;
            Ok(())
        },
        |r| r.get_ref().virtual_position(),
        |r, chunk_end| {
            while r.get_ref().virtual_position() < chunk_end {
                let bytes_read = r.read_record(&mut raw_rec)?;
                if bytes_read == 0 {
                    break;
                }
                let chrom = raw_rec.reference_sequence_name(header.string_maps())?;
                if chrom != region.contig_name {
                    continue;
                }
                let Some(start_res) = raw_rec.variant_start() else {
                    continue;
                };
                let pos = usize::from(start_res?) as u32;
                if pos > effective_end {
                    break;
                }
                let ref_len = raw_rec.reference_bases().len();
                if ref_len > 0 && pos.saturating_add((ref_len - 1) as u32) < region.start {
                    continue;
                }

                batch.push(std::mem::take(&mut raw_rec));
                batch_bytes += bytes_read;
                if batch.len() >= PVCF_BCF_PARSE_BATCH_RECORDS
                    || batch_bytes >= PVCF_BCF_PARSE_BATCH_BYTES
                {
                    flush_pvcf_bcf_batch(&mut batch, header, expected_samples, region, out)?;
                    batch_bytes = 0;
                }
            }
            flush_pvcf_bcf_batch(&mut batch, header, expected_samples, region, out)?;
            batch_bytes = 0;
            Ok(())
        },
    )
}

#[inline]
fn insert_site_filter_token(out: &mut SiteFilter, token: &[u8]) {
    match token {
        b"PASS" | b"." | b"" => {}
        b"RefCall" => out.insert(SiteFilter::REF_CALL),
        b"LowQual" => out.insert(SiteFilter::LOW_QUAL),
        b"LowDP" => out.insert(SiteFilter::LOW_DP),
        b"LowCallRate" => out.insert(SiteFilter::LOW_CALL_RATE),
        b"Homopolymer" => out.insert(SiteFilter::HOMOPOLYMER),
        _ => {}
    }
}

#[inline]
fn parse_pvcf_site_filter(filter_col: &[u8]) -> SiteFilter {
    if filter_col.is_empty() || filter_col == b"." || filter_col == b"PASS" {
        return SiteFilter::PASS;
    }
    let mut out = SiteFilter::PASS;
    for token in filter_col.split(|&b| b == b';') {
        insert_site_filter_token(&mut out, token);
    }
    out
}

#[inline]
fn parse_sample_ft(v: &[u8]) -> Option<FilterStatus> {
    if v.is_empty() || v == b"." {
        None
    } else {
        Some(parse_filter_status(v))
    }
}

#[inline]
fn parse_rnc_bytes(v: &[u8]) -> [NoCallReason; 2] {
    if v.is_empty() || v == b"." {
        [NoCallReason::None; 2]
    } else if v.len() == 1 {
        [NoCallReason::from_byte(v[0]), NoCallReason::None]
    } else {
        [NoCallReason::from_byte(v[0]), NoCallReason::from_byte(v[1])]
    }
}

fn parse_laa_slice(v: &[u8], out: &mut SmallVec<[u16; 2]>) {
    out.clear();
    if v.is_empty() || v == b"." {
        return;
    }
    for tok in v.split(|&b| b == b',') {
        if let Some(val) = parse_u16_clamped(tok) {
            out.push(val);
        }
    }
}

fn parse_pvcf_sample_col(format_col: &[u8], sample_col: &[u8]) -> SampleGenotypeCall {
    let mut gt = [GenotypeAllele::MISSING, GenotypeAllele::MISSING];
    let mut phased = false;
    let mut gq: Option<u8> = None;
    let mut dp: Option<u16> = None;
    let mut min_dp: Option<u16> = None;
    let mut laa: SmallVec<[u16; 2]> = SmallVec::new();
    let mut ad: SmallVec<[u16; 3]> = SmallVec::new();
    let mut vaf: SmallVec<[f32; 2]> = SmallVec::new();
    let mut pl: SmallVec<[u16; 6]> = SmallVec::new();
    let mut ft: Option<FilterStatus> = None;
    let mut ps: Option<u32> = None;
    let mut rnc = [NoCallReason::None; 2];

    for (k, v) in format_col
        .split(|&b| b == b':')
        .zip(sample_col.split(|&b| b == b':'))
    {
        match k {
            b"GT" => {
                (gt, phased, _) = parse_gt(v);
            }
            b"GQ" => gq = parse_u8_clamped(v),
            b"DP" => dp = parse_u16_clamped(v),
            b"MIN_DP" => min_dp = parse_u16_clamped(v),
            b"LAA" => parse_laa_slice(v, &mut laa),
            b"AD" | b"LAD" => parse_ad_slice(v, &mut ad),
            b"VAF" | b"LVAF" => parse_vaf_slice(v, &mut vaf),
            b"PL" | b"LPL" => parse_pl_slice(v, &mut pl),
            b"FT" => ft = parse_sample_ft(v),
            b"PS" => ps = parse_u32_fast(v),
            b"RNC" => rnc = parse_rnc_bytes(v),
            _ => {}
        }
    }

    SampleGenotypeCall {
        gt,
        phased,
        ft,
        gq,
        dp,
        min_dp,
        laa,
        ad,
        vaf,
        pl,
        ps,
        rnc,
    }
}

/// Parses a single VCF data line from an existing population VCF (`--pVCF`) into `MergedSiteRecord`.
pub fn parse_pvcf_line(line: &[u8], expected_num_samples: usize) -> Result<MergedSiteRecord> {
    let line = line.strip_suffix(b"\r").unwrap_or(line);
    let mut cols = line.splitn(10, |&b| b == b'\t');
    let _chrom = cols
        .next()
        .ok_or_else(|| anyhow!("missing CHROM in --pvcf"))?;
    let pos_b = cols
        .next()
        .ok_or_else(|| anyhow!("missing POS in --pvcf"))?;
    let _id = cols.next().ok_or_else(|| anyhow!("missing ID in --pvcf"))?;
    let ref_b = cols
        .next()
        .ok_or_else(|| anyhow!("missing REF in --pvcf"))?;
    let alt_b = cols
        .next()
        .ok_or_else(|| anyhow!("missing ALT in --pvcf"))?;
    let qual_b = cols
        .next()
        .ok_or_else(|| anyhow!("missing QUAL in --pvcf"))?;
    let filter_b = cols
        .next()
        .ok_or_else(|| anyhow!("missing FILTER in --pvcf"))?;
    let info_b = cols
        .next()
        .ok_or_else(|| anyhow!("missing INFO in --pvcf"))?;
    let format_b = cols
        .next()
        .ok_or_else(|| anyhow!("missing FORMAT in --pvcf"))?;
    let samples_rest = cols
        .next()
        .ok_or_else(|| anyhow!("missing sample columns in --pvcf"))?;

    let pos = parse_u32_fast(pos_b).ok_or_else(|| anyhow!("invalid POS in --pvcf"))?;
    let ref_allele = AlleleBytes::from_slice(ref_b);
    let mut alt_alleles: SmallVec<[AlleleBytes; 2]> = SmallVec::new();
    if alt_b != b"." && !alt_b.is_empty() {
        for alt in alt_b.split(|&b| b == b',') {
            alt_alleles.push(AlleleBytes::from_slice(alt));
        }
    }
    let k = alt_alleles.len();
    let qual = parse_f32_fast(qual_b).unwrap_or(0.0);
    let filter = parse_pvcf_site_filter(filter_b);

    let mut info_dp_opt: Option<u32> = None;
    let mut info_ns_opt: Option<u32> = None;
    let mut info_an_opt: Option<u32> = None;
    let mut info_ac: SmallVec<[u32; 2]> = SmallVec::new();
    let mut info_af: SmallVec<[f32; 2]> = SmallVec::new();
    let mut info_aq: SmallVec<[u32; 2]> = SmallVec::new();
    let mut uncalled_alts: SmallVec<[AlleleBytes; 1]> = SmallVec::new();

    if info_b != b"." && !info_b.is_empty() {
        for item in info_b.split(|&b| b == b';') {
            if let Some(v) = item.strip_prefix(b"DP=") {
                info_dp_opt = parse_u32_fast(v);
            } else if let Some(v) = item.strip_prefix(b"NS=") {
                info_ns_opt = parse_u32_fast(v);
            } else if let Some(v) = item.strip_prefix(b"AN=") {
                info_an_opt = parse_u32_fast(v);
            } else if let Some(v) = item.strip_prefix(b"AC=") {
                for tok in v.split(|&b| b == b',') {
                    info_ac.push(parse_u32_fast(tok).unwrap_or(0));
                }
            } else if let Some(v) = item.strip_prefix(b"AF=") {
                for tok in v.split(|&b| b == b',') {
                    info_af.push(parse_f32_fast(tok).unwrap_or(0.0));
                }
            } else if let Some(v) = item.strip_prefix(b"AQ=") {
                for tok in v.split(|&b| b == b',') {
                    info_aq.push(parse_u32_fast(tok).unwrap_or(0));
                }
            } else if let Some(v) = item.strip_prefix(b"UNCALLED=") {
                push_uncalled_tokens(&mut uncalled_alts, v);
            }
        }
    }

    let local_alleles = format_b
        .split(|&b| b == b':')
        .any(|tok| matches!(tok, b"LAA" | b"LAD" | b"LVAF" | b"LPL"));
    let mut samples = Vec::with_capacity(expected_num_samples);
    for sample_col in samples_rest.split(|&b| b == b'\t') {
        samples.push(parse_pvcf_sample_col(format_b, sample_col));
    }
    if samples.len() != expected_num_samples {
        bail!(
            "--pvcf record at pos {} has {} sample columns, expected {}",
            pos,
            samples.len(),
            expected_num_samples
        );
    }

    finalize_parsed_merged_record(
        UnifiedSite {
            pos,
            ref_allele,
            alt_alleles,
            uncalled_alts,
            qual,
        },
        filter,
        info_dp_opt,
        info_ns_opt,
        info_an_opt,
        info_ac,
        info_af,
        info_aq,
        samples,
        k,
        local_alleles,
    )
}

fn push_uncalled_tokens(out: &mut SmallVec<[AlleleBytes; 1]>, raw: &[u8]) {
    for tok in raw.split(|&b| b == b',') {
        if !tok.is_empty() && tok != b"." {
            out.push(AlleleBytes::from_slice(tok));
        }
    }
}

fn bcf_record_buf_to_merged(
    rec_buf: &RecordBuf,
    expected_num_samples: usize,
) -> Result<MergedSiteRecord> {
    use noodles::vcf::variant::record_buf::Samples as BcfSamples;

    fn info_u32(info: &noodles::vcf::variant::record_buf::Info, key: &str) -> Option<u32> {
        match info.get(key).and_then(|v| v) {
            Some(InfoValue::Integer(v)) => Some((*v).max(0) as u32),
            _ => None,
        }
    }

    fn info_u32_vec(
        info: &noodles::vcf::variant::record_buf::Info,
        key: &str,
    ) -> SmallVec<[u32; 2]> {
        let mut out = SmallVec::new();
        match info.get(key).and_then(|v| v) {
            Some(InfoValue::Integer(v)) => out.push((*v).max(0) as u32),
            Some(InfoValue::Array(InfoArray::Integer(vals))) => {
                out.extend(vals.iter().map(|v| v.unwrap_or(0).max(0) as u32));
            }
            _ => {}
        }
        out
    }

    fn sample_nonneg_u32(
        sample: &noodles::vcf::variant::record_buf::samples::Sample<'_>,
        key: &str,
        cap: u32,
    ) -> Option<u32> {
        match sample.get(key).and_then(|v| v) {
            Some(SampleValue::Integer(v)) if *v >= 0 => Some((*v as u32).min(cap)),
            _ => None,
        }
    }

    fn sample_u16_vec<const N: usize>(
        sample: &noodles::vcf::variant::record_buf::samples::Sample<'_>,
        key: &str,
    ) -> SmallVec<[u16; N]> {
        let mut out = SmallVec::new();
        match sample.get(key).and_then(|v| v) {
            Some(SampleValue::Integer(v)) if *v >= 0 => out.push((*v).min(u16::MAX as i32) as u16),
            Some(SampleValue::Array(SampleArray::Integer(vals))) => {
                for v in vals.iter().take_while(|x| x.is_some()).flatten() {
                    out.push((*v).max(0).min(u16::MAX as i32) as u16);
                }
            }
            _ => {}
        }
        out
    }

    fn sample_str<T>(
        sample: &noodles::vcf::variant::record_buf::samples::Sample<'_>,
        key: &str,
        f: impl FnOnce(&[u8]) -> T,
    ) -> Option<T> {
        match sample.get(key).and_then(|v| v) {
            Some(SampleValue::String(s)) => Some(f(s.as_bytes())),
            Some(SampleValue::Array(SampleArray::String(vals))) => vals
                .first()
                .and_then(|o| o.as_ref())
                .map(|s| f(s.as_bytes())),
            _ => None,
        }
    }

    let pos = rec_buf
        .variant_start()
        .map(|p| usize::from(p) as u32)
        .ok_or_else(|| anyhow!("BCF record missing POS"))?;
    let ref_allele = AlleleBytes::from_slice(rec_buf.reference_bases().as_bytes());
    let mut alt_alleles: SmallVec<[AlleleBytes; 2]> = SmallVec::new();
    for alt in rec_buf.alternate_bases().as_ref() {
        alt_alleles.push(AlleleBytes::from_slice(alt.as_bytes()));
    }
    let k = alt_alleles.len();
    let qual = rec_buf.quality_score().unwrap_or(0.0);

    let mut filter = SiteFilter::PASS;
    for f_name in rec_buf.filters().as_ref() {
        insert_site_filter_token(&mut filter, f_name.as_str().as_bytes());
    }

    let info = rec_buf.info();
    let info_dp_opt = info_u32(info, "DP");
    let info_ns_opt = info_u32(info, "NS");
    let info_an_opt = info_u32(info, "AN");
    let info_ac = info_u32_vec(info, "AC");
    let info_aq = info_u32_vec(info, "AQ");

    let mut info_af: SmallVec<[f32; 2]> = SmallVec::new();
    match info.get("AF").and_then(|v| v) {
        Some(InfoValue::Float(v)) => info_af.push(*v),
        Some(InfoValue::Array(InfoArray::Float(vals))) => {
            info_af.extend(vals.iter().map(|v| v.unwrap_or(0.0)));
        }
        _ => {}
    }

    let mut uncalled_alts: SmallVec<[AlleleBytes; 1]> = SmallVec::new();
    match info.get("UNCALLED").and_then(|v| v) {
        Some(InfoValue::String(s)) => push_uncalled_tokens(&mut uncalled_alts, s.as_bytes()),
        Some(InfoValue::Array(InfoArray::String(vals))) => {
            for item in vals.iter().flatten() {
                push_uncalled_tokens(&mut uncalled_alts, item.as_bytes());
            }
        }
        _ => {}
    }

    let bcf_samples: &BcfSamples = rec_buf.samples();
    let local_alleles = bcf_samples
        .keys()
        .as_ref()
        .iter()
        .any(|key| matches!(key.as_ref(), "LAA" | "LAD" | "LVAF" | "LPL"));
    let mut samples = Vec::with_capacity(expected_num_samples);
    for sample in bcf_samples.values() {
        let mut gt = [GenotypeAllele::MISSING, GenotypeAllele::MISSING];
        let mut phased = false;
        if let Some(Some(SampleValue::Genotype(g))) = sample.get("GT") {
            let alleles = g.as_ref();
            let to_allele = |idx: usize| {
                alleles[idx]
                    .position()
                    .filter(|&p| p < GenotypeAllele::NONE.0 as usize)
                    .map_or(GenotypeAllele::MISSING, |p| GenotypeAllele::allele(p as u16))
            };
            if alleles.len() == 1 {
                gt = [to_allele(0), GenotypeAllele::NONE];
            } else if alleles.len() >= 2 {
                gt = [to_allele(0), to_allele(1)];
                phased = alleles[1].phasing() == Phasing::Phased;
            }
        }

        let gq = sample_nonneg_u32(&sample, "GQ", u8::MAX as u32).map(|v| v as u8);
        let dp = sample_nonneg_u32(&sample, "DP", u16::MAX as u32).map(|v| v as u16);
        let min_dp = sample_nonneg_u32(&sample, "MIN_DP", u16::MAX as u32).map(|v| v as u16);
        let ps = sample_nonneg_u32(&sample, "PS", u32::MAX);
        let laa = if local_alleles {
            sample_u16_vec(&sample, "LAA")
        } else {
            SmallVec::new()
        };
        let ad = sample_u16_vec(&sample, if local_alleles { "LAD" } else { "AD" });
        let pl = sample_u16_vec(&sample, if local_alleles { "LPL" } else { "PL" });

        let mut vaf: SmallVec<[f32; 2]> = SmallVec::new();
        let vaf_key = if local_alleles { "LVAF" } else { "VAF" };
        match sample.get(vaf_key).and_then(|v| v) {
            Some(SampleValue::Float(v)) => vaf.push(*v),
            Some(SampleValue::Array(SampleArray::Float(vals))) => {
                vaf.extend(vals.iter().take_while(|x| x.is_some()).flatten().copied());
            }
            _ => {}
        }

        let ft = sample_str(&sample, "FT", parse_sample_ft).flatten();
        let rnc = sample_str(&sample, "RNC", parse_rnc_bytes).unwrap_or([NoCallReason::None; 2]);

        samples.push(SampleGenotypeCall {
            gt,
            phased,
            ft,
            gq,
            dp,
            min_dp,
            laa,
            ad,
            vaf,
            pl,
            ps,
            rnc,
        });
    }

    if samples.len() != expected_num_samples {
        bail!(
            "--pvcf BCF record at pos {} has {} samples, expected {}",
            pos,
            samples.len(),
            expected_num_samples
        );
    }

    finalize_parsed_merged_record(
        UnifiedSite {
            pos,
            ref_allele,
            alt_alleles,
            uncalled_alts,
            qual,
        },
        filter,
        info_dp_opt,
        info_ns_opt,
        info_an_opt,
        info_ac,
        info_af,
        info_aq,
        samples,
        k,
        local_alleles,
    )
}

#[inline]
fn accumulate_gt_counts(
    gt: [GenotypeAllele; 2],
    ns: &mut u32,
    an: &mut u32,
    ac: &mut [u32],
) {
    let mut has_called = false;
    for g in gt {
        if let Some(idx) = g.index() {
            has_called = true;
            *an += 1;
            if idx >= 1 && (idx - 1) < ac.len() {
                ac[idx - 1] += 1;
            }
        }
    }
    if has_called {
        *ns += 1;
    }
}

#[allow(clippy::too_many_arguments)]
fn finalize_parsed_merged_record(
    site: UnifiedSite,
    filter: SiteFilter,
    info_dp_opt: Option<u32>,
    info_ns_opt: Option<u32>,
    info_an_opt: Option<u32>,
    mut info_ac: SmallVec<[u32; 2]>,
    mut info_af: SmallVec<[f32; 2]>,
    mut info_aq: SmallVec<[u32; 2]>,
    samples: Vec<SampleGenotypeCall>,
    k: usize,
    local_alleles: bool,
) -> Result<MergedSiteRecord> {
    let need_derived_counts = info_dp_opt.is_none()
        || info_ns_opt.is_none()
        || info_an_opt.is_none()
        || info_ac.len() != k;
    let mut derived_dp = 0u32;
    let mut derived_ns = 0u32;
    let mut derived_an = 0u32;
    let mut derived_ac = smallvec::smallvec![0u32; k];
    if need_derived_counts {
        for call in &samples {
            if let Some(dp) = call.dp {
                derived_dp = derived_dp.saturating_add(dp as u32);
            }
            accumulate_gt_counts(call.gt, &mut derived_ns, &mut derived_an, &mut derived_ac);
        }
    }

    if info_ac.len() != k {
        info_ac = derived_ac;
    }
    if info_af.len() != k {
        info_af.resize(k, 0.0);
    }
    if info_aq.len() != k {
        info_aq = smallvec::smallvec![0u32; k];
        for call in &samples {
            let s_aq = compute_sample_allele_aq(call, k, local_alleles);
            for (slot, &val) in info_aq.iter_mut().zip(s_aq.iter()) {
                *slot = (*slot).max(val);
            }
        }
    }

    Ok(MergedSiteRecord {
        site,
        filter,
        info_ns: info_ns_opt.unwrap_or(derived_ns),
        info_an: info_an_opt.unwrap_or(derived_an),
        info_ac,
        info_af,
        info_aq,
        info_dp: info_dp_opt.unwrap_or(derived_dp),
        rich_info: RichInfoFields::default(),
        samples: SampleColumns::from_calls_with_mode(k, samples, local_alleles),
    })
}

#[inline]
fn interval_fully_covered(sorted_disjoint: &[TargetInterval], start: u32, end: u32) -> bool {
    if start > end {
        return true;
    }
    let idx = sorted_disjoint.partition_point(|iv| iv.end < start);
    idx < sorted_disjoint.len()
        && sorted_disjoint[idx].start <= start
        && sorted_disjoint[idx].end >= end
}

/// Classifies sites within `[win_start, win_end]` into:
/// - `window_dirty`: intervals within `[win_start, win_end]` that require full $N+M$
///   re-unification and re-genotyping (brand-new variant sites, allele/REF expansions at existing
///   sites, `AC=0` sites touched by qualifying variants, new spanning `*` deletions, and any
///   overlapping `base_records` closure).
/// - `macro_dirty`: intervals (not clamped to `win_start`) used to query the $N$ existing gVCFs
///   so upstream spanning records overlapping a dirty window site are fetched cleanly.
#[allow(clippy::too_many_arguments)]
pub fn classify_window_dirty_intervals(
    base_records: &[MergedSiteRecord],
    spanning_records: &[MergedSiteRecord],
    new_sample_buffers: &[PackedWindowBuffer],
    win_start: u32,
    win_end: u32,
    win_targets: Option<&[TargetInterval]>,
    new_ploidy_context: Option<&ContigPloidyContext>,
    spanning_deletions: bool,
) -> (Vec<TargetInterval>, Vec<TargetInterval>) {
    if let Some(targets) = win_targets
        && targets.is_empty()
    {
        return (Vec::new(), Vec::new());
    }

    let mut window_dirty: Vec<TargetInterval> = Vec::new();
    let mut macro_dirty: Vec<TargetInterval> = Vec::new();
    let mut push_dirty = |start: u32, end_full: u32| {
        let iv_w = TargetInterval::new(start, end_full.min(win_end));
        if win_targets.is_none_or(|t| overlaps_sorted_intervals(t, iv_w.start, iv_w.end)) {
            window_dirty.push(iv_w);
            macro_dirty.push(TargetInterval::new(start, end_full));
        }
    };

    for (m_idx, sample_buf) in new_sample_buffers.iter().enumerate() {
        for var in &sample_buf.variants {
            let var_end = var.end_pos();
            if var_end < win_start || var.pos > win_end {
                continue;
            }

            if var.pos >= win_start {
                let eff_ploidy = resolve_effective_ploidy(
                    new_ploidy_context,
                    m_idx,
                    var.pos,
                    var_end,
                    var.is_haploid(),
                );
                if eff_ploidy == EffectivePloidy::Zero {
                    continue;
                }

                match base_records.binary_search_by_key(&var.pos, |r| r.site.pos) {
                    Err(_) => {
                        if is_qualifying_variant(var) {
                            push_dirty(var.pos, var_end);
                        }
                    }
                    Ok(b_idx) => {
                        let base = &base_records[b_idx];
                        let qualifying = is_qualifying_variant(var);
                        let base_all_ac_zero = base.info_ac.iter().all(|&ac| ac == 0);
                        let ref_extended =
                            qualifying && var.ref_allele.len() > base.site.ref_allele.len();
                        let novel_called_alt = (0..var.alt_alleles.len()).any(|alt_idx| {
                            is_local_allele_called(var, alt_idx + 1, eff_ploidy)
                                && !base.site.alt_alleles.iter().any(|c_alt| {
                                    allele_matches_padded(
                                        &var.ref_allele,
                                        &var.alt_alleles[alt_idx],
                                        &base.site.ref_allele,
                                        c_alt,
                                    )
                                })
                        });

                        if (base_all_ac_zero && qualifying) || ref_extended || novel_called_alt {
                            push_dirty(base.site.pos, base.site.end_pos().max(var_end));
                        }
                    }
                }
            }

            if spanning_deletions && is_qualifying_variant(var) && var_end > var.pos {
                let first_idx = base_records.partition_point(|r| r.site.pos <= var.pos);
                for base in &base_records[first_idx..] {
                    if base.site.pos > var_end {
                        break;
                    }
                    let eff_ploidy_at_site = resolve_effective_ploidy(
                        new_ploidy_context,
                        m_idx,
                        base.site.pos,
                        base.site.end_pos(),
                        var.is_haploid(),
                    );
                    if has_called_spanning_deletion(var, base.site.pos, eff_ploidy_at_site)
                        && !base.site.alt_alleles.iter().any(|a| a.as_slice() == b"*")
                    {
                        push_dirty(base.site.pos, base.site.end_pos());
                    }
                }
            }
        }
    }

    if window_dirty.is_empty() {
        return (Vec::new(), Vec::new());
    }

    TargetRegions::coalesce_in_place(&mut window_dirty);
    TargetRegions::coalesce_in_place(&mut macro_dirty);

    // Closure expansion over overlapping existing records (including upstream spanning deletions)
    // so clean sites and dirty sites partition `base_records` without duplicates or omissions.
    loop {
        let mut changed = false;
        for rec in spanning_records.iter().chain(base_records.iter()) {
            let r_start = rec.site.pos;
            let r_end = rec.site.end_pos();
            let r_start_w = r_start.max(win_start);
            let r_end_w = r_end.min(win_end);
            if r_start_w <= r_end_w && overlaps_sorted_intervals(&window_dirty, r_start_w, r_end_w)
            {
                if !interval_fully_covered(&window_dirty, r_start_w, r_end_w) {
                    window_dirty.push(TargetInterval::new(r_start_w, r_end_w));
                    changed = true;
                }
                if !interval_fully_covered(&macro_dirty, r_start, r_end) {
                    macro_dirty.push(TargetInterval::new(r_start, r_end));
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
        TargetRegions::coalesce_in_place(&mut window_dirty);
        TargetRegions::coalesce_in_place(&mut macro_dirty);
    }

    (window_dirty, macro_dirty)
}

/// Incrementally updates all **clean** existing cohort sites in `[win_start, win_end]` with
/// `new_sample_buffers` in $O(M)$ time per site without touching the $N$ existing gVCFs.
#[allow(clippy::too_many_arguments)]
pub fn update_clean_sites_with_new_samples<A: FormatAggregator>(
    base_records: &[MergedSiteRecord],
    window_dirty: &[TargetInterval],
    new_sample_buffers: &[PackedWindowBuffer],
    win_end: u32,
    win_targets: Option<&[TargetInterval]>,
    existing_ploidy_context: Option<&ContigPloidyContext>,
    new_ploidy_context: Option<&ContigPloidyContext>,
    filter_config: &FilterConfig,
    aggregator: &A,
) -> Vec<MergedSiteRecord> {
    if let Some(targets) = win_targets
        && targets.is_empty()
    {
        return Vec::new();
    }

    let mut clean_records: Vec<MergedSiteRecord> = base_records
        .iter()
        .filter(|rec| {
            let pos = rec.site.pos;
            let end = rec.site.end_pos();
            !overlaps_sorted_intervals(window_dirty, pos, end)
                && win_targets.is_none_or(|t| overlaps_sorted_intervals(t, pos, end))
        })
        .cloned()
        .collect();

    if clean_records.is_empty() {
        return clean_records;
    }

    let num_new = new_sample_buffers.len();
    let mut site_evidence: Vec<(bool, bool, u32)> = Vec::with_capacity(clean_records.len());
    let need_rich = filter_config.extra_info.needs_sample_loop();
    let mut rich_accums: Vec<RichInfoAccum> = if need_rich {
        vec![RichInfoAccum::default(); clean_records.len()]
    } else {
        Vec::new()
    };
    let mask_existing = filter_config.min_sample_dp > 0 || filter_config.min_sample_gq > 0;

    for (site_idx, merged) in clean_records.iter_mut().enumerate() {
        let site_pos = merged.site.pos;
        let site_end = merged.site.end_pos();
        let mut evidence = (false, false, 0u32);
        let num_existing = merged.samples.num_samples;
        let k = merged.site.alt_alleles.len();
        if need_rich {
            rich_accums[site_idx].reset(k);
        }
        let mut masked_any_existing = false;
        let cross_mode = merged.samples.local_alleles != filter_config.local_alleles;
        let mut rebuilt_cols = if cross_mode {
            let mut cols = SampleColumns::with_capacity_with_mode(
                num_existing + num_new,
                k,
                filter_config.local_alleles,
            );
            cols.set_rnc_enabled(filter_config.emit_rnc);
            Some(cols)
        } else {
            merged.samples.set_rnc_enabled(filter_config.emit_rnc);
            merged.samples.reserve(num_new);
            None
        };

        for s_idx in 0..num_existing {
            let mut call = merged.samples.get(s_idx);
            let eff_ploidy = resolve_effective_ploidy(
                existing_ploidy_context,
                s_idx,
                site_pos,
                site_end,
                call.is_haploid(),
            );
            if eff_ploidy != EffectivePloidy::Zero {
                evidence.2 += 1;
            }
            let mut sample_masked = false;
            if mask_existing {
                let old_gt = call.gt;
                let old_rnc = call.rnc;
                apply_sample_masking(&mut call, eff_ploidy, filter_config);
                if rebuilt_cols.is_none()
                    && (call.gt != old_gt || (filter_config.emit_rnc && call.rnc != old_rnc))
                {
                    merged.samples.gt0[s_idx] = call.gt[0];
                    merged.samples.gt1[s_idx] = call.gt[1];
                    if merged.samples.any_phased {
                        merged.samples.phased[s_idx] = u8::from(call.phased);
                    }
                    if merged.samples.has_ps {
                        merged.samples.ps[s_idx] = call.ps.map(|v| v as i32).unwrap_or(-1);
                    }
                    if merged.samples.rnc_enabled && call.rnc != [NoCallReason::None; 2] {
                        if !merged.samples.has_rnc {
                            merged.samples.rnc.resize(merged.samples.num_samples, 0);
                            merged.samples.has_rnc = true;
                        }
                        merged.samples.rnc[s_idx] =
                            (call.rnc[0] as u8) | ((call.rnc[1] as u8) << 4);
                    }
                }
                if call.gt != old_gt {
                    masked_any_existing = true;
                    sample_masked = true;
                }
            }
            if let Some(cols) = rebuilt_cols.as_mut() {
                if filter_config.local_alleles {
                    localize_dense_call(&mut call);
                } else {
                    expand_local_call_to_dense(&mut call, k, eff_ploidy);
                }
                cols.push_ref(&call);
            }
            if need_rich {
                rich_accums[site_idx].observe_call(&call, filter_config.local_alleles);
            }
            let is_variant_call = !call.ad.is_empty()
                || !call.vaf.is_empty()
                || (call.dp.is_some() && call.min_dp.is_none())
                || call
                    .gt
                    .iter()
                    .any(|g| matches!(g.index(), Some(idx) if idx >= 1));
            if is_variant_call && !sample_masked {
                record_site_evidence(
                    &mut evidence,
                    call.ft.unwrap_or(FilterStatus::Pass),
                    eff_ploidy,
                );
            }
        }
        if let Some(cols) = rebuilt_cols {
            merged.samples = cols;
        }
        if masked_any_existing {
            merged.info_ns = 0;
            merged.info_an = 0;
            merged.info_ac.fill(0);
            merged.samples.has_ps = merged.samples.ps.iter().any(|&p| p >= 0);
            for s_idx in 0..num_existing {
                let c = merged.samples.get(s_idx);
                accumulate_gt_counts(
                    c.gt,
                    &mut merged.info_ns,
                    &mut merged.info_an,
                    &mut merged.info_ac,
                );
            }
        }
        if !masked_any_existing
            && !merged.filter.contains(SiteFilter::REF_CALL)
            && !merged.filter.contains(SiteFilter::LOW_QUAL)
        {
            evidence.0 = true;
        }
        site_evidence.push(evidence);
    }

    for (m_idx, sample_buf) in new_sample_buffers.iter().enumerate() {
        let variants = &sample_buf.variants;
        let ref_blocks = &sample_buf.ref_blocks;
        let mut var_cursor = 0usize;
        let mut var_overlap_cursor = 0usize;
        let mut ref_cursor = 0usize;

        for (site_idx, merged) in clean_records.iter_mut().enumerate() {
            let site_pos = merged.site.pos;
            let site_end = merged.site.end_pos();

            advance_sample_cursors(
                variants,
                ref_blocks,
                &mut var_cursor,
                &mut var_overlap_cursor,
                &mut ref_cursor,
                site_pos,
            );

            if var_cursor < variants.len() && variants[var_cursor].pos == site_pos {
                let var = &variants[var_cursor];
                let eff_ploidy = resolve_effective_ploidy(
                    new_ploidy_context,
                    m_idx,
                    site_pos,
                    site_end,
                    var.is_haploid(),
                );
                if eff_ploidy != EffectivePloidy::Zero {
                    if is_qualifying_variant(var) {
                        merged.site.qual = merged.site.qual.max(var.qual.max(0.0));
                    }
                    for (alt_idx, alt) in var.alt_alleles.iter().enumerate() {
                        if is_local_allele_called(var, alt_idx + 1, eff_ploidy)
                            || alt.as_slice() == var.ref_allele.as_slice()
                            || merged.site.alt_alleles.iter().any(|c_alt| {
                                allele_matches_padded(
                                    &var.ref_allele,
                                    alt,
                                    &merged.site.ref_allele,
                                    c_alt,
                                )
                            })
                        {
                            continue;
                        }
                        let formatted =
                            format_uncalled_alt(&var.ref_allele, alt, &merged.site.ref_allele);
                        if !merged.site.uncalled_alts.contains(&formatted) {
                            merged.site.uncalled_alts.push(formatted);
                        }
                    }
                }
            }

            genotype_sample_with_cursors(
                merged,
                &mut site_evidence[site_idx],
                rich_accums.get_mut(site_idx),
                sample_buf,
                m_idx,
                var_cursor,
                var_overlap_cursor,
                ref_cursor,
                win_end,
                new_ploidy_context,
                filter_config,
                aggregator,
            );
        }
    }

    for (site_idx, merged) in clean_records.iter_mut().enumerate() {
        finalize_merged_site(
            merged,
            site_evidence[site_idx],
            rich_accums.get(site_idx),
            filter_config,
        );
    }

    clean_records
}

/// Reconstructs a synthetic `PackedWindowBuffer` for an existing sample `sample_idx` (whose
/// original gVCF was omitted — Strategy 3 Fast Mode) from `spanning_records` and `base_records`
/// inside `[win_start, win_end]`.
pub fn synthesize_existing_sample_window_buffer(
    base_records: &[MergedSiteRecord],
    spanning_records: &[MergedSiteRecord],
    sample_idx: usize,
    win_start: u32,
    win_end: u32,
) -> PackedWindowBuffer {
    let mut buf = PackedWindowBuffer::new();

    for rec in spanning_records.iter().chain(base_records.iter()) {
        if sample_idx >= rec.samples.len() {
            continue;
        }
        let mut call = rec.samples.get(sample_idx);

        let is_uninformative_missing = call.gt[0].is_missing()
            && (call.is_haploid() || call.gt[1].is_missing())
            && call.dp.is_none()
            && call.min_dp.is_none()
            && call.gq.is_none()
            && call.ad.is_empty()
            && call.vaf.is_empty();
        if is_uninformative_missing {
            continue;
        }

        let star_idx = rec
            .site
            .alt_alleles
            .iter()
            .position(|a| a.as_slice() == b"*")
            .map(|i| i + 1);
        let has_called_alt = call
            .gt
            .iter()
            .any(|g| matches!(g.index(), Some(idx) if idx >= 1));
        let has_called_non_star_alt = call
            .gt
            .iter()
            .any(|g| matches!(g.index(), Some(idx) if idx >= 1 && Some(idx) != star_idx));
        let has_called_star = star_idx.is_some_and(|si| {
            call.gt.iter().any(|g| g.index() == Some(si))
        });

        // Omit redundant downstream `*`-only records (`0/*`, `*/*`, `*`) when an upstream
        // deletion already present in `buf.variants` spans `rec.site.pos`, preventing double
        // `*` injection during dirty-interval re-genotyping.
        if has_called_star && !has_called_non_star_alt {
            let covered_by_upstream_del = buf.variants.iter().any(|v| {
                v.pos < rec.site.pos
                    && v.end_pos() >= rec.site.pos
                    && has_called_spanning_deletion(
                        v,
                        rec.site.pos,
                        if v.is_haploid() {
                            EffectivePloidy::Haploid
                        } else {
                            EffectivePloidy::Diploid
                        },
                    )
            });
            if covered_by_upstream_del {
                continue;
            }
        }

        let is_ref_block_call =
            call.laa.is_empty() && call.ad.is_empty() && call.vaf.is_empty() && !has_called_alt;

        if is_ref_block_call {
            let mut flags = 0u8;
            if call.gt[0].is_missing() || (!call.is_haploid() && call.gt[1].is_missing()) {
                flags |= REF_FLAG_MISSING_GT;
            }
            if call.is_haploid() {
                flags |= REF_FLAG_HAPLOID;
            }
            if call.phased && !call.is_haploid() {
                flags |= REF_FLAG_PHASED;
            }
            if call.gq.is_some() {
                flags |= REF_FLAG_HAS_GQ;
            }

            let is_missing_gt = flags & REF_FLAG_MISSING_GT != 0;
            let (pl_00, pl_01, pl_11) = if call.pl.is_empty() && !is_missing_gt {
                let gq_u16 = u16::from(call.gq.unwrap_or(0));
                if call.is_haploid() {
                    (0, gq_u16, gq_u16)
                } else {
                    (0, gq_u16, gq_u16.saturating_mul(10).min(990))
                }
            } else {
                let p00 = call.pl.first().copied().unwrap_or(0);
                let p01 = call.pl.get(1).copied().unwrap_or(0);
                let p11 = call
                    .pl
                    .get(2)
                    .copied()
                    .unwrap_or(if call.is_haploid() { p01 } else { 0 });
                (p00, p01, p11)
            };

            let block = RefBlock::new_with_pl00(
                rec.site.pos,
                rec.site.end_pos(),
                call.dp.or(call.min_dp).unwrap_or(0),
                call.min_dp.or(call.dp).unwrap_or(0),
                pl_00,
                pl_01,
                pl_11,
                call.gq.unwrap_or(0),
                flags,
                call.ft.unwrap_or(FilterStatus::Pass),
                call.ps,
            );
            if let Some(clamped) = block.clamp(win_start, win_end) {
                buf.ref_blocks.push(clamped);
            }
        } else {
            let k = rec.site.alt_alleles.len();
            if rec.samples.local_alleles {
                let eff_ploidy = if call.is_haploid() {
                    EffectivePloidy::Haploid
                } else {
                    EffectivePloidy::Diploid
                };
                expand_local_call_to_dense(&mut call, k, eff_ploidy);
            }
            let mut pl = call.pl.clone();
            let gq_u16 = u16::from(call.gq.unwrap_or(0));
            let fallback_high = call.pl.iter().copied().max().unwrap_or(990).max(990);

            if call.is_haploid() {
                if pl.len() == 1 + k {
                    let proxy_idx = (1..=k).find(|&u| {
                        call.gt[0].index() != Some(u) && call.ad.get(u).copied().unwrap_or(0) == 0
                    });
                    let non_ref_pl = if let Some(u) = proxy_idx {
                        pl[u]
                    } else if call.gt[0].index() == Some(0) {
                        gq_u16
                    } else {
                        fallback_high
                    };
                    pl.push(non_ref_pl);
                }
            } else {
                let expected_diploid = ((k + 1) * (k + 2)) / 2;
                if pl.len() == expected_diploid {
                    let proxy_idx = (1..=k).find(|&u| {
                        call.gt[0].index() != Some(u)
                            && call.gt[1].index() != Some(u)
                            && call.ad.get(u).copied().unwrap_or(0) == 0
                    });
                    if let Some(u) = proxy_idx {
                        for j in 0..=k {
                            pl.push(pl[diploid_pl_index(j, u)]);
                        }
                        pl.push(pl[diploid_pl_index(u, u)]);
                    } else {
                        let is_hom_ref =
                            call.gt[0].index() == Some(0) && call.gt[1].index() == Some(0);
                        pl.push(if is_hom_ref { gq_u16 } else { fallback_high });
                        for _ in 1..=k {
                            pl.push(fallback_high);
                        }
                        pl.push(fallback_high);
                    }
                }
            }

            buf.variants.push(VariantRecord {
                pos: rec.site.pos,
                qual: if has_called_alt { rec.site.qual } else { 0.0 },
                filter: call.ft.unwrap_or(FilterStatus::Pass),
                ref_allele: rec.site.ref_allele.clone(),
                alt_alleles: rec.site.alt_alleles.iter().cloned().collect(),
                gt: call.gt,
                phased: call.phased,
                gq: call.gq.unwrap_or(0),
                dp: call.dp.unwrap_or(0),
                min_dp: call.min_dp,
                ad: call.ad.clone(),
                vaf: call.vaf.clone(),
                pl,
                ps: call.ps,
            });
        }
    }

    buf
}

/// Preserves `INFO/UNCALLED` alleles from `base_records` (sorted by `pos`) onto dirty
/// re-genotyped `recs` in `--pVCF` Strategy 3 mode when original existing gVCFs were omitted.
pub fn preserve_base_pvcf_uncalled_alts(
    recs: &mut [MergedSiteRecord],
    base_records: &[MergedSiteRecord],
) {
    for rec in recs.iter_mut() {
        if rec.info_ac.iter().all(|&ac| ac == 0) {
            continue;
        }
        let Ok(b_idx) = base_records.binary_search_by_key(&rec.site.pos, |r| r.site.pos) else {
            continue;
        };
        let base = &base_records[b_idx];
        if base.site.uncalled_alts.is_empty() {
            continue;
        }
        for u_alt in &base.site.uncalled_alts {
            let (u_ref, u_seq) = match u_alt.iter().position(|&b| b == b'>') {
                Some(sep) => (&u_alt[..sep], &u_alt[sep + 1..]),
                None => (base.site.ref_allele.as_slice(), u_alt.as_slice()),
            };
            if u_seq == b"*"
                || u_seq == u_ref
                || rec.site.alt_alleles.iter().any(|c_alt| {
                    allele_matches_padded(u_ref, u_seq, &rec.site.ref_allele, c_alt)
                })
            {
                continue;
            }
            let formatted = format_uncalled_alt(u_ref, u_seq, &rec.site.ref_allele);
            if !rec.site.uncalled_alts.contains(&formatted) {
                rec.site.uncalled_alts.push(formatted);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyper::{DefaultDeepVariantAggregator, VariantIdMode};
    use crate::index::write_indexed_gvcf_from_str;
    use crate::writer::{
        BcfStringMap, CohortVcfWriter, DEFAULT_BGZF_COMPRESSION_LEVEL, HeaderMetadata,
        OutputIndexFormat, encode_indexed_window_records_for_format_with_options,
    };
    use smallvec::smallvec;
    use tempfile::tempdir;

    #[test]
    fn test_parse_pvcf_line_roundtrip_and_bcf_load() -> Result<()> {
        let dir = tempdir()?;
        let vcf_path = dir.path().join("base.vcf.gz");
        let bcf_path = dir.path().join("base.bcf");

        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(100_000),
        }];
        let samples = vec!["S1".to_string(), "S2".to_string()];

        let rec = MergedSiteRecord {
            site: UnifiedSite {
                pos: 1000,
                ref_allele: smallvec![b'A'],
                alt_alleles: smallvec![smallvec![b'G']],
                uncalled_alts: smallvec![smallvec![b'T']],
                qual: 55.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 4,
            info_ac: smallvec![1],
            info_af: smallvec![0.25],
            info_aq: smallvec![500],
            info_dp: 58,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls(
                1,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        phased: true,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(48),
                        dp: Some(30),
                        min_dp: None,
                        laa: smallvec![],
                        ad: smallvec![15, 15],
                        vaf: smallvec![0.5],
                        pl: smallvec![500, 0, 480],
                        ps: Some(900),
                        rnc: [NoCallReason::None; 2],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        phased: false,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(45),
                        dp: Some(28),
                        min_dp: Some(24),
                        laa: smallvec![],
                        ad: smallvec![],
                        vaf: smallvec![],
                        pl: smallvec![0, 45, 450],
                        ps: None,
                        rnc: [NoCallReason::None; 2],
                    },
                ],
            ),
        };

        for (path, fmt) in [
            (&vcf_path, OutputFormat::VcfBgzf),
            (&bcf_path, OutputFormat::Bcf),
        ] {
            let mut writer = CohortVcfWriter::create_with_metadata(
                path,
                &contigs,
                &samples,
                OutputIndexFormat::Tbi,
                DEFAULT_BGZF_COMPRESSION_LEVEL,
                &HeaderMetadata::default(),
            )?;
            let chunk = encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                std::slice::from_ref(&rec),
                fmt,
                DEFAULT_BGZF_COMPRESSION_LEVEL,
                BcfStringMap::default(),
                VariantIdMode::None,
                0,
            )?;
            writer.write_encoded_window("chr1", &chunk)?;
            writer.finish_with_index()?;
        }

        let region = MacroRegion {
            contig_id: 0,
            contig_name: "chr1".to_string(),
            start: 1,
            end: 100_000,
            window_size: 100_000,
            target_intervals: None,
        };

        for path in [&vcf_path, &bcf_path] {
            let ds = BasePvcfDataset::load(path)?;
            assert_eq!(ds.sample_names, samples);
            let data = read_pvcf_macro_region(&ds, &region)?;
            assert_eq!(data.window_records.len(), 1);
            assert_eq!(data.window_records[0].len(), 1);
            assert_eq!(data.window_records[0][0], rec);
        }

        Ok(())
    }

    #[test]
    fn test_classify_and_update_clean_sites_with_new_sample() -> Result<()> {
        let dir = tempdir()?;
        let s3_path = dir.path().join("S3.g.vcf.gz");
        let s3_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr1\t1\t.\tN\t<*>\t0\t.\tEND=1999\tGT:DP:GQ:MIN_DP:PL\t0/0:32:50:28:0,50,500
chr1\t2000\t.\tC\tT,<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:52:34:17,17,0:0.5,0:650,0,620,700,680,990
chr1\t2001\t.\tN\t<*>\t0\t.\tEND=4499\tGT:DP:GQ:MIN_DP:PL\t0/0:30:45:25:0,45,450
chr1\t4500\t.\tG\tA,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:60:30:0,30,0:1,0:700,90,0,750,110,990
";
        write_indexed_gvcf_from_str(&s3_path, s3_vcf)?;

        let base_records = vec![
            MergedSiteRecord {
                site: UnifiedSite {
                    pos: 1000,
                    ref_allele: smallvec![b'A'],
                    alt_alleles: smallvec![smallvec![b'G']],
                    uncalled_alts: smallvec![],
                    qual: 50.0,
                },
                filter: SiteFilter::PASS,
                info_ns: 2,
                info_an: 4,
                info_ac: smallvec![1],
                info_af: smallvec![0.25],
                info_aq: smallvec![500],
                info_dp: 50,
                rich_info: RichInfoFields::default(),
                samples: SampleColumns::from_calls(
                    1,
                    vec![
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                            phased: false,
                            ft: Some(FilterStatus::Pass),
                            gq: Some(45),
                            dp: Some(25),
                            min_dp: None,
                            laa: smallvec![],
                            ad: smallvec![13, 12],
                            vaf: smallvec![0.48],
                            pl: smallvec![500, 0, 480],
                            ps: None,
                            rnc: [NoCallReason::None; 2],
                        },
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                            phased: false,
                            ft: Some(FilterStatus::Pass),
                            gq: Some(45),
                            dp: Some(25),
                            min_dp: Some(20),
                            laa: smallvec![],
                            ad: smallvec![],
                            vaf: smallvec![],
                            pl: smallvec![0, 45, 450],
                            ps: None,
                            rnc: [NoCallReason::None; 2],
                        },
                    ],
                ),
            },
            MergedSiteRecord {
                site: UnifiedSite {
                    pos: 2000,
                    ref_allele: smallvec![b'C'],
                    alt_alleles: smallvec![smallvec![b'T']],
                    uncalled_alts: smallvec![],
                    qual: 45.0,
                },
                filter: SiteFilter::PASS,
                info_ns: 2,
                info_an: 4,
                info_ac: smallvec![1],
                info_af: smallvec![0.25],
                info_aq: smallvec![450],
                info_dp: 52,
                rich_info: RichInfoFields::default(),
                samples: SampleColumns::from_calls(
                    1,
                    vec![
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                            phased: false,
                            ft: Some(FilterStatus::Pass),
                            gq: Some(42),
                            dp: Some(26),
                            min_dp: None,
                            laa: smallvec![],
                            ad: smallvec![13, 13],
                            vaf: smallvec![0.5],
                            pl: smallvec![450, 0, 420],
                            ps: None,
                            rnc: [NoCallReason::None; 2],
                        },
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                            phased: false,
                            ft: Some(FilterStatus::Pass),
                            gq: Some(48),
                            dp: Some(26),
                            min_dp: Some(22),
                            laa: smallvec![],
                            ad: smallvec![],
                            vaf: smallvec![],
                            pl: smallvec![0, 48, 480],
                            ps: None,
                            rnc: [NoCallReason::None; 2],
                        },
                    ],
                ),
            },
        ];

        let meta = crate::index::load_cohort_metadata(&[s3_path])?;
        let region = MacroRegion {
            contig_id: 0,
            contig_name: "chr1".to_string(),
            start: 1,
            end: 10_000,
            window_size: 10_000,
            target_intervals: None,
        };
        let wins = crate::index::read_sample_macro_region(&meta.samples[0], &region)?;
        let s3_buf = wins.into_iter().next().unwrap().1;

        let (win_dirty, macro_dirty) = classify_window_dirty_intervals(
            &base_records,
            &[],
            std::slice::from_ref(&s3_buf),
            1,
            10_000,
            None,
            None,
            true,
        );
        assert_eq!(win_dirty, vec![TargetInterval::new(4500, 4500)]);
        assert_eq!(macro_dirty, vec![TargetInterval::new(4500, 4500)]);

        let clean = update_clean_sites_with_new_samples(
            &base_records,
            &win_dirty,
            &[s3_buf],
            10_000,
            None,
            None,
            None,
            &FilterConfig::default(),
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(clean.len(), 2);
        // Site 1000: S3 was RefBlock -> NS=3, AN=6, AC=1, DP=82
        assert_eq!(clean[0].info_ns, 3);
        assert_eq!(clean[0].info_an, 6);
        assert_eq!(clean[0].info_ac.as_slice(), &[1]);
        assert_eq!(clean[0].info_dp, 82);
        // Site 2000: S3 was 0/1 C->T (QUAL 65, AQ 650) -> NS=3, AN=6, AC=2, QUAL=65, AQ=650
        assert_eq!(clean[1].site.qual, 65.0);
        assert_eq!(clean[1].info_ns, 3);
        assert_eq!(clean[1].info_an, 6);
        assert_eq!(clean[1].info_ac.as_slice(), &[2]);
        assert_eq!(clean[1].info_aq.as_slice(), &[650]);
        assert_eq!(clean[1].info_dp, 86);

        Ok(())
    }

    #[test]
    fn test_pvcf_provenance_rnc_masking_and_rich_info_roundtrip() -> Result<()> {
        use crate::genotyper::{ExtraInfoFlags, NoCallReason, RichInfoFields};

        let dir = tempdir()?;
        let vcf_path = dir.path().join("base_rich.vcf.gz");
        let bcf_path = dir.path().join("base_rich.bcf");
        let s3_path = dir.path().join("S3.g.vcf.gz");

        let s3_vcf = "\
##fileformat=VCFv4.2
##DeepVariant_version=1.10.0
##contig=<ID=chr1,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr1\t1\t.\tN\t<*>\t0\t.\tEND=5000\tGT:DP:GQ:MIN_DP:PL\t0/0:32:50:28:0,50,500
";
        write_indexed_gvcf_from_str(&s3_path, s3_vcf)?;

        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(100_000),
        }];
        let samples = vec!["S1".to_string(), "S2".to_string()];
        let metadata = HeaderMetadata {
            extra_header_lines: vec![
                "##GLobster_version=0.8.0".to_string(),
                "##DeepVariant_version=1.9.0".to_string(),
            ],
            extra_info: ExtraInfoFlags::ALL,
            emit_rnc: true,
            local_alleles: false,
        };

        let mut base_cols = SampleColumns::with_capacity(2, 1);
        base_cols.set_rnc_enabled(true);
        base_cols.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            ft: Some(FilterStatus::Pass),
            gq: Some(48),
            dp: Some(30),
            min_dp: None,
            laa: smallvec![],
            ad: smallvec![15, 15],
            vaf: smallvec![0.5],
            pl: smallvec![500, 0, 480],
            ps: None,
            rnc: [NoCallReason::None; 2],
        });
        base_cols.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            phased: false,
            ft: Some(FilterStatus::LowQual),
            gq: Some(15),
            dp: Some(10),
            min_dp: Some(10),
            laa: smallvec![],
            ad: smallvec![],
            vaf: smallvec![],
            pl: smallvec![0, 0, 0],
            ps: None,
            rnc: [NoCallReason::InputUncalled, NoCallReason::InputUncalled],
        });

        let rec = MergedSiteRecord {
            site: UnifiedSite {
                pos: 1000,
                ref_allele: smallvec![b'A'],
                alt_alleles: smallvec![smallvec![b'G']],
                uncalled_alts: smallvec![],
                qual: 55.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: smallvec![1],
            info_af: smallvec![0.5],
            info_aq: smallvec![500],
            info_dp: 40,
            rich_info: RichInfoFields {
                flags: ExtraInfoFlags::ALL,
                maf: Some(0.5),
                f_missing: Some(0.5),
                ac_hom: smallvec![0],
                ac_het: smallvec![1],
                ac_hemi: smallvec![0],
                hwe: smallvec![1.0],
                exc_het: smallvec![1.0],
                ab: smallvec![Some(0.5)],
                pass_ac: smallvec![1],
                hp: Some(0),
            },
            samples: base_cols,
        };

        let dict = BcfStringMap::new(ExtraInfoFlags::ALL, true);
        let region = MacroRegion {
            contig_id: 0,
            contig_name: "chr1".to_string(),
            start: 1,
            end: 100_000,
            window_size: 100_000,
            target_intervals: None,
        };

        let mut s3_meta = crate::index::load_cohort_metadata(&[s3_path])?;
        let s3_sample = s3_meta.samples.remove(0);
        let s3_wins = crate::index::read_sample_macro_region(&s3_sample, &region)?;
        let s3_buf = s3_wins.into_iter().next().unwrap().1;

        let update_cfg = FilterConfig {
            min_sample_dp: 20, // Masks S2 (DP=10, already ./. with II? stays ./.) & keeps S1 (DP=30) & S3 (DP=32)
            emit_rnc: true,
            extra_info: ExtraInfoFlags::ALL,
            ..FilterConfig::default()
        };

        for (path, fmt) in [
            (&vcf_path, OutputFormat::VcfBgzf),
            (&bcf_path, OutputFormat::Bcf),
        ] {
            let mut writer = CohortVcfWriter::create_with_metadata(
                path,
                &contigs,
                &samples,
                OutputIndexFormat::Csi,
                4,
                &metadata,
            )?;
            let chunk = encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                std::slice::from_ref(&rec),
                fmt,
                4,
                dict,
                VariantIdMode::None,
                0,
            )?;
            writer.write_encoded_window("chr1", &chunk)?;
            writer.finish()?;

            let ds = BasePvcfDataset::load(path)?;
            assert_eq!(ds.sample_provenance.len(), 2);
            assert_eq!(ds.sample_provenance[0].get("DeepVariant_version"), Some("1.9.0"));
            assert_eq!(ds.sample_provenance[1].get("DeepVariant_version"), Some("1.9.0"));

            let loaded = read_pvcf_macro_region(&ds, &region)?;
            assert_eq!(loaded.window_records[0].len(), 1);
            assert_eq!(
                loaded.window_records[0][0].samples.rnc_pair(1),
                [NoCallReason::InputUncalled, NoCallReason::InputUncalled]
            );

            let clean = update_clean_sites_with_new_samples(
                &loaded.window_records[0],
                &[],
                std::slice::from_ref(&s3_buf),
                100_000,
                None,
                None,
                None,
                &update_cfg,
                &DefaultDeepVariantAggregator,
            );
            assert_eq!(clean.len(), 1);
            assert_eq!(clean[0].info_ns, 2);
            assert_eq!(clean[0].info_an, 4);
            assert_eq!(clean[0].info_ac.as_slice(), &[1]);
            assert!((clean[0].rich_info.maf.unwrap() - 0.25).abs() < 1e-6);
            assert!((clean[0].rich_info.f_missing.unwrap() - 0.3333).abs() < 1e-4);
            assert_eq!(clean[0].rich_info.ac_het.as_slice(), &[1]);
            assert_eq!(clean[0].rich_info.pass_ac.as_slice(), &[1]);
            assert_eq!(clean[0].rich_info.hwe.as_slice(), &[1.0]);
            assert_eq!(clean[0].rich_info.exc_het.as_slice(), &[1.0]);
            assert!(clean[0].samples.has_rnc);
        }

        Ok(())
    }

    #[test]
    fn test_pvcf_strategy3_spanning_deletion_parity_wgs_locus() -> Result<()> {
        use crate::{MergeConfig, PloidyConfig, run_merge_pipeline};
        use noodles::bgzf;
        use std::io::Read as _;

        let dir = tempdir()?;
        let hg003_path = dir.path().join("HG003.g.vcf.gz");
        let hg004_path = dir.path().join("HG004.g.vcf.gz");
        let hg002_path = dir.path().join("HG002.g.vcf.gz");

        let ref32 = "ACGTACGTACGTACGTACGTACGTACGTACGT"; // 38882300..=38882331 (ends with T at 38882331)
        let ref25 = "TTTACGTACGTACGTACGTACGTAC"; // 38882331..=38882355 (pos 38882331=T, 38882333=T)

        let hg003_vcf = format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=50000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG003
chr1\t38882000\t.\tN\t<*>\t0\t.\tEND=38882299\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38882300\t.\t{ref32}\tA,<*>\t65.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:55:30:15,15,0:0.5,0:600,0,580,650,620,990
chr1\t38882301\t.\tN\t<*>\t0\t.\tEND=38882332\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:45:20:25:0,45,450
chr1\t38882333\t.\tT\tA,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:50:28:14,14,0:0.5,0:500,0,480,550,520,990
chr1\t38882334\t.\tN\t<*>\t0\t.\tEND=38882400\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
"
        );
        let hg004_vcf = format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=50000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG004
chr1\t38882000\t.\tN\t<*>\t0\t.\tEND=38882330\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38882331\t.\t{ref25}\tT,<*>\t70.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:58:32:16,16,0:0.5,0:650,0,620,700,680,990
chr1\t38882332\t.\tN\t<*>\t0\t.\tEND=38882400\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
"
        );
        let hg002_vcf = format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=50000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002
chr1\t38882000\t.\tN\t<*>\t0\t.\tEND=38882299\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
chr1\t38882300\t.\t{ref32}\tA,<*>\t90.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:65:34:0,34,0:1,0:900,102,0,920,120,990
chr1\t38882301\t.\tN\t<*>\t0\t.\tEND=38882332\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:45:20:25:0,45,450
chr1\t38882333\t.\tT\tA,<*>\t88.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:62:32:0,32,0:1,0:880,96,0,900,110,990
chr1\t38882334\t.\tN\t<*>\t0\t.\tEND=38882400\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:30:0,50,500
"
        );

        write_indexed_gvcf_from_str(&hg003_path, &hg003_vcf)?;
        write_indexed_gvcf_from_str(&hg004_path, &hg004_vcf)?;
        write_indexed_gvcf_from_str(&hg002_path, &hg002_vcf)?;

        // 1. Batch 3-sample merge
        let batch_out = dir.path().join("batch.vcf.gz");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![hg003_path.clone(), hg004_path.clone(), hg002_path.clone()],
            output_vcf: batch_out.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 100_000_000,
            window_size: 100_000,
            memory_budget_bytes: None,
            verbose: false,
            io_config: crate::IoConfig::default(),
        })?;

        // 2. Parents 2-sample merge -> Strategy 3 incremental 2+1 merge (only HG002 gVCF passed)
        let parents_out = dir.path().join("parents.vcf.gz");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![hg003_path, hg004_path],
            output_vcf: parents_out.clone(),
            base_pvcf: None,
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 100_000_000,
            window_size: 100_000,
            memory_budget_bytes: None,
            verbose: false,
            io_config: crate::IoConfig::default(),
        })?;

        let inc_out = dir.path().join("inc_s3.vcf.gz");
        run_merge_pipeline(&MergeConfig {
            input_gvcfs: vec![hg002_path],
            output_vcf: inc_out.clone(),
            base_pvcf: Some(parents_out),
            index_format: OutputIndexFormat::Tbi,
            target_regions: None,
            ploidy_config: PloidyConfig::new(),
            filter_config: FilterConfig::default(),
            macro_region_size: 100_000_000,
            window_size: 100_000,
            memory_budget_bytes: None,
            verbose: false,
            io_config: crate::IoConfig::default(),
        })?;

        type SiteSummary = (String, String, String, Vec<String>);
        let extract_site_summary = |path: &Path| -> Result<Vec<SiteSummary>> {
            let mut text = String::new();
            bgzf::io::Reader::new(File::open(path)?).read_to_string(&mut text)?;
            Ok(text
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| {
                    let f: Vec<&str> = l.split('\t').collect();
                    let gts = f[9..]
                        .iter()
                        .map(|s| s.split(':').next().unwrap().to_string())
                        .collect();
                    (f[1].to_string(), f[3].to_string(), f[4].to_string(), gts)
                })
                .collect())
        };

        let batch_sites = extract_site_summary(&batch_out)?;
        let inc_sites = extract_site_summary(&inc_out)?;
        assert_eq!(batch_sites.len(), 3);
        assert_eq!(inc_sites, batch_sites, "Strategy 3 must match 3-sample batch merge");
        assert_eq!(
            batch_sites[0],
            (
                "38882300".to_string(),
                ref32.to_string(),
                "A".to_string(),
                vec!["0/1".to_string(), "0/0".to_string(), "1/1".to_string()]
            )
        );
        assert_eq!(
            batch_sites[1],
            (
                "38882331".to_string(),
                ref25.to_string(),
                "T,*".to_string(),
                vec!["0/2".to_string(), "0/1".to_string(), "2/2".to_string()]
            )
        );
        assert_eq!(
            batch_sites[2],
            (
                "38882333".to_string(),
                "T".to_string(),
                "A,*".to_string(),
                vec!["0/1".to_string(), "0/2".to_string(), "1/1".to_string()]
            )
        );

        Ok(())
    }

    #[test]
    fn test_pvcf_strategy3_minor_fixes_uncalled_qual_and_clean_masking() {
        // 1. preserve_base_pvcf_uncalled_alts keeps surviving UNCALLED alleles and drops promoted ALTs
        let base_rec = MergedSiteRecord {
            site: UnifiedSite {
                pos: 100,
                ref_allele: smallvec![b'A'],
                alt_alleles: smallvec![smallvec![b'T']],
                uncalled_alts: smallvec![smallvec![b'G'], smallvec![b'C']],
                qual: 50.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: smallvec![1],
            info_af: smallvec![0.5],
            info_aq: smallvec![400],
            info_dp: 20,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls(
                1,
                vec![SampleGenotypeCall {
                    gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                    phased: false,
                    ft: Some(FilterStatus::Pass),
                    gq: Some(40),
                    dp: Some(20),
                    min_dp: None,
                    laa: smallvec![],
                    ad: smallvec![10, 10],
                    vaf: smallvec![0.5],
                    pl: smallvec![400, 0, 420],
                    ps: None,
                    rnc: [NoCallReason::None; 2],
                }],
            ),
        };
        let mut dirty_rec = base_rec.clone();
        dirty_rec.site.alt_alleles.push(smallvec![b'G']); // G promoted to ALT
        dirty_rec.site.uncalled_alts.clear();
        dirty_rec.info_ac.push(1);
        preserve_base_pvcf_uncalled_alts(std::slice::from_mut(&mut dirty_rec), &[base_rec]);
        assert_eq!(dirty_rec.site.uncalled_alts.len(), 1);
        assert_eq!(dirty_rec.site.uncalled_alts[0].as_slice(), b"C");

        // 2. synthesize_existing_sample_window_buffer sets qual=0.0 on 0/0 records carrying AD/VAF
        let site_with_00_ad = MergedSiteRecord {
            site: UnifiedSite {
                pos: 200,
                ref_allele: smallvec![b'C'],
                alt_alleles: smallvec![smallvec![b'A']],
                uncalled_alts: smallvec![],
                qual: 80.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: smallvec![0],
            info_af: smallvec![0.0],
            info_aq: smallvec![0],
            info_dp: 25,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls(
                1,
                vec![SampleGenotypeCall {
                    gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                    phased: false,
                    ft: Some(FilterStatus::Pass),
                    gq: Some(35),
                    dp: Some(25),
                    min_dp: None,
                    laa: smallvec![],
                    ad: smallvec![25, 0],
                    vaf: smallvec![0.0],
                    pl: smallvec![0, 35, 350],
                    ps: None,
                    rnc: [NoCallReason::None; 2],
                }],
            ),
        };
        let synth = synthesize_existing_sample_window_buffer(&[site_with_00_ad], &[], 0, 1, 1000);
        assert_eq!(synth.variants.len(), 1);
        assert_eq!(synth.variants[0].qual, 0.0);

        // 3. Clean-site masking of the only PASS carrier leaves LowQual carrier -> FILTER=LowQual
        let clean_base = MergedSiteRecord {
            site: UnifiedSite {
                pos: 300,
                ref_allele: smallvec![b'G'],
                alt_alleles: smallvec![smallvec![b'T']],
                uncalled_alts: smallvec![],
                qual: 45.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 4,
            info_ac: smallvec![2],
            info_af: smallvec![0.5],
            info_aq: smallvec![300],
            info_dp: 35,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls(
                2,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        phased: false,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(30),
                        dp: Some(5), // Masked by min_sample_dp = 20
                        min_dp: None,
                        laa: smallvec![],
                        ad: smallvec![2, 3],
                        vaf: smallvec![0.6],
                        pl: smallvec![100, 0, 90],
                        ps: None,
                        rnc: [NoCallReason::None; 2],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        phased: false,
                        ft: Some(FilterStatus::LowQual),
                        gq: Some(35),
                        dp: Some(30), // Unmasked, LowQual
                        min_dp: None,
                        laa: smallvec![],
                        ad: smallvec![15, 15],
                        vaf: smallvec![0.5],
                        pl: smallvec![300, 0, 280],
                        ps: None,
                        rnc: [NoCallReason::None; 2],
                    },
                ],
            ),
        };
        let mut s2_new = PackedWindowBuffer::new();
        s2_new
            .ref_blocks
            .push(RefBlock::new(1, 500, 30, 50, 500, 50, 0));
        let mask_cfg = FilterConfig {
            min_sample_dp: 20,
            ..FilterConfig::default()
        };
        let updated = update_clean_sites_with_new_samples(
            &[clean_base],
            &[],
            &[s2_new],
            1000,
            None,
            None,
            None,
            &mask_cfg,
            &DefaultDeepVariantAggregator,
        );
        assert_eq!(updated.len(), 1);
        assert_eq!(updated[0].filter, SiteFilter::LOW_QUAL);
        assert_eq!(updated[0].info_ns, 2);
        assert_eq!(updated[0].info_ac.as_slice(), &[1]);
    }

    #[test]
    fn test_pvcf_local_alleles_roundtrip_and_cross_mode_updates() -> Result<()> {
        use crate::genotyper::{DefaultDeepVariantAggregator, ExtraInfoFlags, VariantIdMode};
        use crate::writer::{
            BcfStringMap, CohortVcfWriter, DEFAULT_BGZF_COMPRESSION_LEVEL, HeaderMetadata,
            OutputIndexFormat, encode_indexed_window_records_for_format_with_options,
        };

        let dir = tempdir()?;
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(100_000),
        }];
        let samples = vec!["S1".to_string(), "S2".to_string()];

        // Build a base record in local_alleles mode:
        // S1: 0/1 (allele 2 out of 2), LAA=[2], LAD=[15,15], LVAF=[0.5], LPL=[400,0,420]
        // S2: 0/0 RefBlock, LAA=[], LAD=[], LVAF=[], LPL=[], MIN_DP=20
        let local_rec = MergedSiteRecord {
            site: UnifiedSite {
                pos: 1000,
                ref_allele: smallvec![b'A'],
                alt_alleles: smallvec![smallvec![b'C'], smallvec![b'G']],
                uncalled_alts: smallvec![],
                qual: 70.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 4,
            info_ac: smallvec![0, 1],
            info_af: smallvec![0.0, 0.25],
            info_aq: smallvec![0, 400],
            info_dp: 55,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls_with_mode(
                2,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(2)],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(45),
                        dp: Some(30),
                        laa: smallvec![2],
                        ad: smallvec![15, 15],
                        vaf: smallvec![0.5],
                        pl: smallvec![400, 0, 420],
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(40),
                        dp: Some(25),
                        min_dp: Some(20),
                        ..SampleGenotypeCall::default()
                    },
                ],
                true,
            ),
        };

        let meta = HeaderMetadata {
            local_alleles: true,
            extra_info: ExtraInfoFlags::ALL,
            ..HeaderMetadata::default()
        };
        let dict = BcfStringMap::new_with_local_alleles(ExtraInfoFlags::ALL, false, true);
        let vcf_path = dir.path().join("base_local.vcf.gz");
        let bcf_path = dir.path().join("base_local.bcf");
        for (path, fmt) in [(&vcf_path, OutputFormat::VcfBgzf), (&bcf_path, OutputFormat::Bcf)] {
            let mut writer = CohortVcfWriter::create_with_metadata(
                path,
                &contigs,
                &samples,
                OutputIndexFormat::Tbi,
                DEFAULT_BGZF_COMPRESSION_LEVEL,
                &meta,
            )?;
            let chunk = encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                std::slice::from_ref(&local_rec),
                fmt,
                DEFAULT_BGZF_COMPRESSION_LEVEL,
                dict,
                VariantIdMode::None,
                0,
            )?;
            writer.write_encoded_window("chr1", &chunk)?;
            writer.finish_with_index()?;
        }

        let region = MacroRegion {
            contig_id: 0,
            contig_name: "chr1".to_string(),
            start: 1,
            end: 100_000,
            window_size: 100_000,
            target_intervals: None,
        };
        for path in [&vcf_path, &bcf_path] {
            let ds = BasePvcfDataset::load(path)?;
            let data = read_pvcf_macro_region(&ds, &region)?;
            assert_eq!(data.window_records[0][0], local_rec);
        }

        // New sample S3 is 0/0 RefBlock at pos 1000
        let mut s3_buf = PackedWindowBuffer::new();
        s3_buf
            .ref_blocks
            .push(RefBlock::new(1, 2000, 30, 50, 500, 50, 0));

        // 1. Local -> Local clean update preserves local_alleles + updates INFO/AQ and AB
        let local_cfg = FilterConfig {
            local_alleles: true,
            extra_info: ExtraInfoFlags::ALL,
            ..FilterConfig::default()
        };
        let upd_local = update_clean_sites_with_new_samples(
            std::slice::from_ref(&local_rec),
            &[],
            std::slice::from_ref(&s3_buf),
            10_000,
            None,
            None,
            None,
            &local_cfg,
            &DefaultDeepVariantAggregator,
        );
        assert!(upd_local[0].samples.local_alleles);
        assert_eq!(upd_local[0].samples.len(), 3);
        assert_eq!(upd_local[0].samples.get(0).laa.as_slice(), &[2]);
        assert!(upd_local[0].samples.get(2).laa.is_empty());
        assert!(upd_local[0].samples.get(2).pl.is_empty());
        assert_eq!(upd_local[0].info_aq.as_slice(), &[0, 400]);
        assert_eq!(upd_local[0].rich_info.ab.as_slice(), &[None, Some(0.5)]);

        // 2. Local -> Dense cross-mode update expands existing calls to dense AD/VAF/PL
        let dense_cfg = FilterConfig {
            local_alleles: false,
            extra_info: ExtraInfoFlags::ALL,
            ..FilterConfig::default()
        };
        let upd_to_dense = update_clean_sites_with_new_samples(
            std::slice::from_ref(&local_rec),
            &[],
            std::slice::from_ref(&s3_buf),
            10_000,
            None,
            None,
            None,
            &dense_cfg,
            &DefaultDeepVariantAggregator,
        );
        assert!(!upd_to_dense[0].samples.local_alleles);
        assert_eq!(upd_to_dense[0].samples.get(0).ad.as_slice(), &[15, 0, 15]);
        assert_eq!(
            upd_to_dense[0].samples.get(0).vaf.as_slice(),
            &[0.0, 0.5]
        );
        assert_eq!(
            upd_to_dense[0].samples.get(0).pl.as_slice(),
            &[400, 990, 990, 0, 990, 420]
        );
        assert_eq!(upd_to_dense[0].samples.get(1).pl.as_slice(), &[0, 40, 400, 40, 400, 400]);
        assert_eq!(upd_to_dense[0].info_aq.as_slice(), &[0, 400]);
        assert_eq!(upd_to_dense[0].rich_info.ab.as_slice(), &[None, Some(0.5)]);

        // 3. Dense -> Local cross-mode update localizes existing calls
        let dense_rec = MergedSiteRecord {
            samples: SampleColumns::from_calls_with_mode(
                2,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(2)],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(45),
                        dp: Some(30),
                        ad: smallvec![15, 0, 15],
                        vaf: smallvec![0.0, 0.5],
                        pl: smallvec![400, 990, 990, 0, 990, 420],
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(40),
                        dp: Some(25),
                        min_dp: Some(20),
                        pl: smallvec![0, 40, 400, 40, 400, 400],
                        ..SampleGenotypeCall::default()
                    },
                ],
                false,
            ),
            ..local_rec.clone()
        };
        let upd_to_local = update_clean_sites_with_new_samples(
            &[dense_rec],
            &[],
            &[s3_buf],
            10_000,
            None,
            None,
            None,
            &local_cfg,
            &DefaultDeepVariantAggregator,
        );
        assert!(upd_to_local[0].samples.local_alleles);
        assert_eq!(upd_to_local[0].samples.get(0).laa.as_slice(), &[2]);
        assert_eq!(upd_to_local[0].samples.get(0).ad.as_slice(), &[15, 15]);
        assert_eq!(upd_to_local[0].samples.get(0).pl.as_slice(), &[400, 0, 420]);
        assert!(upd_to_local[0].samples.get(1).pl.is_empty());

        // 4. Strategy 3 synthesis on local_alleles record reconstructs VariantRecord (S1) & RefBlock (S2)
        let synth_s1 = synthesize_existing_sample_window_buffer(
            std::slice::from_ref(&local_rec),
            &[],
            0,
            1,
            5000,
        );
        assert_eq!(synth_s1.variants.len(), 1);
        assert_eq!(synth_s1.variants[0].ad.as_slice(), &[15, 0, 15]);
        let synth_s2 =
            synthesize_existing_sample_window_buffer(&[local_rec], &[], 1, 1, 5000);
        assert_eq!(synth_s2.ref_blocks.len(), 1);
        assert_eq!(synth_s2.ref_blocks[0].pl_01, 40);
        assert_eq!(synth_s2.ref_blocks[0].pl_11, 400);

        Ok(())
    }

    #[test]
    fn test_pvcf_haploid_ref_local_to_dense_pl() {
        use crate::PloidyConfig;
        use crate::genotyper::ExtraInfoFlags;

        let local_rec = MergedSiteRecord {
            site: UnifiedSite {
                pos: 1000,
                ref_allele: smallvec![b'A'],
                alt_alleles: smallvec![smallvec![b'C'], smallvec![b'G']],
                uncalled_alts: smallvec![],
                qual: 60.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 2,
            info_ac: smallvec![1, 0],
            info_af: smallvec![0.5, 0.0],
            info_aq: smallvec![400, 0],
            info_dp: 50,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls_with_mode(
                2,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(1), GenotypeAllele::NONE],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(45),
                        dp: Some(25),
                        laa: smallvec![1],
                        ad: smallvec![0, 25],
                        vaf: smallvec![1.0],
                        pl: smallvec![400, 0],
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::NONE],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(40),
                        dp: Some(25),
                        min_dp: Some(20),
                        ..SampleGenotypeCall::default()
                    },
                ],
                true,
            ),
        };

        let mut s3_buf = PackedWindowBuffer::new();
        let mut s3_rb = RefBlock::new(1, 2000, 25, 35, 350, 35, 20);
        s3_rb.flags |= crate::schema::REF_FLAG_HAPLOID;
        s3_buf.ref_blocks.push(s3_rb);

        let sample_names = vec!["S1".to_string(), "S2".to_string(), "S3".to_string()];
        let mut hap_cfg = PloidyConfig::new();
        hap_cfg.add_haploid_contigs_str("chrM");
        let ctx_m = ContigPloidyContext::new("chrM", &sample_names, &hap_cfg);

        let dense_cfg = FilterConfig {
            local_alleles: false,
            extra_info: ExtraInfoFlags::ALL,
            ..FilterConfig::default()
        };
        let upd_to_dense = update_clean_sites_with_new_samples(
            std::slice::from_ref(&local_rec),
            &[],
            std::slice::from_ref(&s3_buf),
            10_000,
            None,
            None,
            Some(&ctx_m),
            &dense_cfg,
            &DefaultDeepVariantAggregator,
        );
        assert!(!upd_to_dense[0].samples.local_alleles);
        assert_eq!(upd_to_dense[0].samples.get(1).pl.as_slice(), &[0, 40, 40]);
    }

    #[test]
    fn test_flush_pvcf_bgzf_batch_parallel_order_bounds_and_errors() -> Result<()> {
        let region = MacroRegion {
            contig_id: 0,
            contig_name: "chr1".to_string(),
            start: 1_001,
            end: 2_000,
            window_size: 1_000,
            target_intervals: None,
        };
        let mut out = PvcfMacroRegionData::new(1);
        let lines = [
            // Completely before region.start -> skipped.
            "chr1\t500\t.\tA\tG\t50.0\tPASS\tAC=1;AN=2;AF=0.5;NS=1;DP=20;AQ=500\tGT:GQ:DP\t0/1:45:20",
            // Upstream deletion spanning into region.start (998..=1001) -> spanning_records[0] only.
            "chr1\t998\t.\tACGT\tA\t60.0\tPASS\tAC=1;AN=2;AF=0.5;NS=1;DP=20;AQ=600\tGT:GQ:DP\t0/1:45:20",
            // Two in-region records -> preserved in exact sorted order.
            "chr1\t1050\t.\tC\tT\t55.0\tPASS\tAC=1;AN=2;AF=0.5;NS=1;DP=20;AQ=550\tGT:GQ:DP\t0/1:45:20",
            "chr1\t1500\t.\tG\tA\t55.0\tPASS\tAC=1;AN=2;AF=0.5;NS=1;DP=20;AQ=550\tGT:GQ:DP\t0/1:45:20",
            // Past effective_end (1600) -> stopped before insertion.
            "chr1\t1700\t.\tT\tC\t55.0\tPASS\tAC=1;AN=2;AF=0.5;NS=1;DP=20;AQ=550\tGT:GQ:DP\t0/1:45:20",
        ];

        let mut raw_bytes = Vec::new();
        let mut spans = Vec::new();
        for line in &lines {
            let s = raw_bytes.len();
            raw_bytes.extend_from_slice(line.as_bytes());
            spans.push((s, raw_bytes.len()));
        }

        flush_pvcf_bgzf_batch(&mut raw_bytes, &mut spans, 1, &region, 1_600, &mut out)?;
        assert!(raw_bytes.is_empty());
        assert!(spans.is_empty());
        assert_eq!(out.spanning_records[0].len(), 1);
        assert_eq!(out.spanning_records[0][0].site.pos, 998);
        let in_pos: Vec<u32> = out.window_records[0].iter().map(|r| r.site.pos).collect();
        assert_eq!(in_pos, vec![1_050, 1_500]);

        // Malformed line inside a multi-line batch propagates Err cleanly.
        let mut bad_bytes = Vec::new();
        let mut bad_spans = Vec::new();
        for line in [lines[2], "chr1\tNOT_A_POS\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"] {
            let s = bad_bytes.len();
            bad_bytes.extend_from_slice(line.as_bytes());
            bad_spans.push((s, bad_bytes.len()));
        }
        assert!(
            flush_pvcf_bgzf_batch(&mut bad_bytes, &mut bad_spans, 1, &region, 2_000, &mut out)
                .is_err()
        );
        Ok(())
    }

    #[test]
    fn test_read_pvcf_bgzf_multi_batch_and_prefix_skip() -> Result<()> {
        use std::fmt::Write as _;

        let dir = tempdir()?;
        let vcf_path = dir.path().join("multi_batch.vcf.gz");

        // Emit > PVCF_BGZF_PARSE_BATCH_LINES (4096) in-region records plus pre-region
        // prefix SNPs, an upstream spanning deletion crossing region.start (10_001),
        // and trailing records past region.end to verify multi-batch BGZF reuse & prefix skip.
        let mut txt = String::with_capacity(512 * 1024);
        txt.push_str("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=200000>\n");
        txt.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n");
        for i in 0..20u32 {
            let pos = 1_000 + i * 100;
            let _ = writeln!(
                txt,
                "chr1\t{pos}\t.\tA\tG\t50\tPASS\tAC=1;AN=2;AF=0.5;NS=1;DP=20;AQ=500\tGT:GQ:DP\t0/1:45:20"
            );
        }
        txt.push_str(
            "chr1\t9998\t.\tACGTAC\tA\t60\tPASS\tAC=1;AN=2;AF=0.5;NS=1;DP=20;AQ=600\tGT:GQ:DP\t0/1:45:20\n",
        );
        let in_region_count = PVCF_BGZF_PARSE_BATCH_LINES + 150;
        for i in 0..in_region_count {
            let pos = 10_001 + (i as u32) * 10;
            let _ = writeln!(
                txt,
                "chr1\t{pos}\t.\tC\tT\t55\tPASS\tAC=1;AN=2;AF=0.5;NS=1;DP=20;AQ=550\tGT:GQ:DP\t0/1:45:20"
            );
        }
        txt.push_str(
            "chr1\t150000\t.\tG\tA\t55\tPASS\tAC=1;AN=2;AF=0.5;NS=1;DP=20;AQ=550\tGT:GQ:DP\t0/1:45:20\n",
        );

        crate::index::write_indexed_gvcf_from_str(&vcf_path, &txt)?;

        assert_eq!(BasePvcfDataset::sample_count(&vcf_path)?, 1);
        let ds = BasePvcfDataset::load(&vcf_path)?;
        let region = MacroRegion {
            contig_id: 0,
            contig_name: "chr1".to_string(),
            start: 10_001,
            end: 110_000,
            window_size: 100_000,
            target_intervals: None,
        };
        let data = read_pvcf_macro_region(&ds, &region)?;
        assert_eq!(data.spanning_records[0].len(), 1);
        assert_eq!(data.spanning_records[0][0].site.pos, 9_998);
        assert_eq!(data.window_records[0].len(), in_region_count);
        assert_eq!(data.window_records[0][0].site.pos, 10_001);
        assert_eq!(
            data.window_records[0].last().unwrap().site.pos,
            10_001 + ((in_region_count - 1) as u32) * 10
        );
        Ok(())
    }
}
