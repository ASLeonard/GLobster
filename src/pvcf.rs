use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, Read};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Context, Result, anyhow, bail};
use noodles::bcf;
use noodles::bgzf::VirtualPosition;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
#[cfg(test)]
use noodles::vcf::variant::RecordBuf;
#[cfg(test)]
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
#[cfg(test)]
use noodles::vcf::variant::record_buf::info::field::{
    Value as InfoValue, value::Array as InfoArray,
};
#[cfg(test)]
use noodles::vcf::variant::record_buf::samples::sample::value::{
    Array as SampleArray, Value as SampleValue,
};
use rayon::prelude::*;

use crate::compact_slice;
use crate::genotyper::{
    BCF_U16_EOV, BCF_U16_MISSING, FilterConfig, FormatAggregator, MergedSiteRecord, NoCallReason,
    RichInfoAccum, RichInfoFields, SOA_FT_MISSING, SampleColumns, SampleGenotypeCall, SiteFilter,
    advance_sample_cursors, apply_sample_masking, update_sample_allele_aq,
    expand_local_call_to_dense, finalize_merged_site, genotype_sample_with_cursors,
    localize_dense_call, record_site_evidence, resolve_effective_ploidy,
};
use crate::index::{
    ContigInfo, FastBgzfReader, LoadedIndex, MacroRegion, PreadFileReader, SampleCallerProvenance,
    TargetInterval, TargetRegions, coalesce_chunks, coalesce_intervals_for_tabix,
    expand_target_intervals_to_windows, overlaps_sorted_intervals, parse_caller_provenance_line,
    parse_contig_header_line,
};
use crate::parser::{
    parse_ad_slice, parse_f32_fast, parse_filter_status, parse_gt, parse_pl_slice,
    parse_u8_clamped, parse_u16_clamped, parse_u32_fast, parse_vaf_slice,
};
use crate::pl::{allele_deletes_pos, allele_matches_padded, diploid_pl_index};
use crate::ploidy::{ContigPloidyContext, EffectivePloidy};
use crate::schema::{
    AlleleBytes, CompactSlice, CompactVec, FilterStatus, GenotypeAllele, PackedWindowBuffer,
    REF_FLAG_EXACT_SITE_ONLY, REF_FLAG_HAPLOID, REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT,
    REF_FLAG_PHASED, RefBlock, VariantRecord,
};
use crate::unifier::{
    UnifiedSite, format_uncalled_alt, has_called_spanning_deletion, is_local_allele_called,
    is_qualifying_variant,
};
use crate::writer::OutputFormat;

#[derive(Debug, Clone)]
struct BcfDecodeMaps {
    contig_id_by_name: HashMap<String, i32>,
    filter_by_id: Vec<SiteFilter>,
    info_dp: Option<i32>,
    info_ns: Option<i32>,
    info_an: Option<i32>,
    info_ac: Option<i32>,
    info_af: Option<i32>,
    info_aq: Option<i32>,
    info_uncalled: Option<i32>,
    fmt_gt: Option<i32>,
    fmt_gq: Option<i32>,
    fmt_dp: Option<i32>,
    fmt_min_dp: Option<i32>,
    fmt_ad: Option<i32>,
    fmt_vaf: Option<i32>,
    fmt_pl: Option<i32>,
    fmt_laa: Option<i32>,
    fmt_lad: Option<i32>,
    fmt_lvaf: Option<i32>,
    fmt_lpl: Option<i32>,
    fmt_ft: Option<i32>,
    fmt_ps: Option<i32>,
    fmt_rnc: Option<i32>,
}

impl BcfDecodeMaps {
    fn from_header(header: &noodles::vcf::Header) -> Self {
        let sm = header.string_maps();
        let contigs = sm.contigs();
        let mut contig_id_by_name = HashMap::new();
        let mut c_idx = 0usize;
        while let Some(name) = contigs.get_index(c_idx) {
            contig_id_by_name.insert(name.to_string(), c_idx as i32);
            c_idx += 1;
        }
        // Fallback if sparse entries exist beyond first None: check header.contigs()
        for name in header.contigs().keys() {
            if let Some(id) = contigs.get_index_of(name) {
                contig_id_by_name.insert(name.clone(), id as i32);
            }
        }

        let strings = sm.strings();
        let mut filter_by_id = Vec::new();
        let mut s_idx = 0usize;
        while let Some(tok) = strings.get_index(s_idx) {
            let mut f = SiteFilter::PASS;
            insert_site_filter_token(&mut f, tok.as_bytes());
            filter_by_id.push(f);
            s_idx += 1;
        }
        // Fallback if sparse IDX= entries exist beyond the first gap: check header.filters().
        for name in header.filters().keys() {
            if let Some(id) = strings.get_index_of(name) {
                if id >= filter_by_id.len() {
                    filter_by_id.resize(id + 1, SiteFilter::PASS);
                }
                insert_site_filter_token(&mut filter_by_id[id], name.as_bytes());
            }
        }
        let get_str_id = |k: &str| strings.get_index_of(k).map(|i| i as i32);
        Self {
            contig_id_by_name,
            filter_by_id,
            info_dp: get_str_id("DP"),
            info_ns: get_str_id("NS"),
            info_an: get_str_id("AN"),
            info_ac: get_str_id("AC"),
            info_af: get_str_id("AF"),
            info_aq: get_str_id("AQ"),
            info_uncalled: get_str_id("UNCALLED"),
            fmt_gt: get_str_id("GT"),
            fmt_gq: get_str_id("GQ"),
            fmt_dp: get_str_id("DP"),
            fmt_min_dp: get_str_id("MIN_DP"),
            fmt_ad: get_str_id("AD"),
            fmt_vaf: get_str_id("VAF"),
            fmt_pl: get_str_id("PL"),
            fmt_laa: get_str_id("LAA"),
            fmt_lad: get_str_id("LAD"),
            fmt_lvaf: get_str_id("LVAF"),
            fmt_lpl: get_str_id("LPL"),
            fmt_ft: get_str_id("FT"),
            fmt_ps: get_str_id("PS"),
            fmt_rnc: get_str_id("RNC"),
        }
    }
}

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
    bcf_maps: Option<Arc<BcfDecodeMaps>>,
    #[cfg(test)]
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
            bcf_maps: meta.bcf_header.as_ref().map(|h| Arc::new(BcfDecodeMaps::from_header(h))),
            #[cfg(test)]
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
        let ws = region.window_size;
        let is_pow2 = ws.is_power_of_two();
        let shift = ws.trailing_zeros();

        let own_w = if pos >= region.start {
            let off = pos - region.start;
            Some(if is_pow2 { off >> shift } else { off / ws } as usize)
        } else {
            None
        };
        let first_span_w = match own_w {
            None => 0,
            Some(w) => w + 1,
        };
        let end_off = end_pos.min(region.end) - region.start;
        let last_span_w = (if is_pow2 {
            end_off >> shift
        } else {
            end_off / ws
        }) as usize;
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

        if let Some(w) = own_w
            && w < num_windows
        {
            self.window_records[w].push(rec);
        }
    }
}

fn query_pvcf_region_chunks(
    pvcf: &BasePvcfDataset,
    region: &MacroRegion,
    target_intervals: Option<&[TargetInterval]>,
) -> Result<Vec<Chunk>> {
    match target_intervals {
        None => pvcf
            .index
            .query_chunks(&region.contig_name, region.start, region.end),
        Some(intervals) => {
            if intervals.is_empty() {
                return Ok(Vec::new());
            }
            let (query_intervals, _) = coalesce_intervals_for_tabix(intervals);
            let mut all_chunks = Vec::new();
            for qiv in query_intervals {
                let sub = pvcf
                    .index
                    .query_chunks(&region.contig_name, qiv.start, qiv.end)?;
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

    let expanded_targets = region.target_intervals.as_deref().map(|ivs| {
        expand_target_intervals_to_windows(ivs, region.start, region.end, region.window_size)
    });
    if expanded_targets.as_ref().is_some_and(Vec::is_empty) {
        return Ok(data);
    }

    let chunks = query_pvcf_region_chunks(pvcf, region, expanded_targets.as_deref())?;
    if chunks.is_empty() {
        return Ok(data);
    }

    let effective_end = expanded_targets
        .as_deref()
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
const PVCF_BCF_PARSE_BATCH_BYTES: usize = 16 * 1024 * 1024;
const PVCF_BCF_PARSE_BATCH_RECORDS: usize = 4096;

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

const BCF_FLOAT_MISSING_BITS: u32 = 0x7F80_0001;
const BCF_FLOAT_EOV_BITS: u32 = 0x7F80_0002;

#[inline(always)]
fn bcf_u8(buf: &[u8], pos: &mut usize) -> Result<u8> {
    if *pos >= buf.len() {
        bail!("unexpected EOF reading BCF byte");
    }
    let v = buf[*pos];
    *pos += 1;
    Ok(v)
}

#[inline(always)]
fn bcf_i16(buf: &[u8], pos: &mut usize) -> Result<i16> {
    if *pos + 2 > buf.len() {
        bail!("unexpected EOF reading BCF i16");
    }
    let v = i16::from_le_bytes(buf[*pos..*pos + 2].try_into().unwrap());
    *pos += 2;
    Ok(v)
}

#[inline(always)]
fn bcf_i32(buf: &[u8], pos: &mut usize) -> Result<i32> {
    if *pos + 4 > buf.len() {
        bail!("unexpected EOF reading BCF i32");
    }
    let v = i32::from_le_bytes(buf[*pos..*pos + 4].try_into().unwrap());
    *pos += 4;
    Ok(v)
}

#[inline(always)]
fn bcf_u32(buf: &[u8], pos: &mut usize) -> Result<u32> {
    if *pos + 4 > buf.len() {
        bail!("unexpected EOF reading BCF u32");
    }
    let v = u32::from_le_bytes(buf[*pos..*pos + 4].try_into().unwrap());
    *pos += 4;
    Ok(v)
}

#[inline(always)]
fn bcf_slice<'a>(buf: &'a [u8], pos: &mut usize, len: usize) -> Result<&'a [u8]> {
    if *pos + len > buf.len() {
        bail!("unexpected EOF reading {len} BCF bytes");
    }
    let s = &buf[*pos..*pos + len];
    *pos += len;
    Ok(s)
}

#[inline(always)]
fn bcf_elem_size(ty: u8) -> Result<usize> {
    match ty {
        0 => Ok(0),
        1 | 7 => Ok(1),
        2 => Ok(2),
        3 | 5 => Ok(4),
        other => bail!("unsupported BCF typed value type {other}"),
    }
}

#[inline(always)]
fn read_bcf_scalar_int(buf: &[u8], pos: &mut usize) -> Result<Option<i32>> {
    let b = bcf_u8(buf, pos)?;
    let ty = b & 0x0f;
    let count = b >> 4;
    if ty == 0 || count == 0 {
        return Ok(None);
    }
    if count != 1 {
        bail!("expected scalar BCF integer, got count={count} ty={ty}");
    }
    match ty {
        1 => {
            let v = bcf_u8(buf, pos)? as i8;
            Ok(if v == i8::MIN || v == i8::MIN + 1 {
                None
            } else {
                Some(i32::from(v))
            })
        }
        2 => {
            let v = bcf_i16(buf, pos)?;
            Ok(if v == i16::MIN || v == i16::MIN + 1 {
                None
            } else {
                Some(i32::from(v))
            })
        }
        3 => {
            let v = bcf_i32(buf, pos)?;
            Ok(if v == i32::MIN || v == i32::MIN + 1 {
                None
            } else {
                Some(v)
            })
        }
        other => bail!("expected BCF integer type (1..=3), got {other}"),
    }
}

#[inline(always)]
fn read_bcf_typed_header(buf: &[u8], pos: &mut usize) -> Result<(u8, usize)> {
    let b = bcf_u8(buf, pos)?;
    let ty = b & 0x0f;
    let raw_len = (b >> 4) as usize;
    let len = if raw_len == 15 {
        read_bcf_scalar_int(buf, pos)?
            .filter(|&v| v >= 0)
            .ok_or_else(|| anyhow!("invalid BCF extended length"))? as usize
    } else {
        raw_len
    };
    Ok((ty, len))
}

#[inline(always)]
fn bcf_int_at(bytes: &[u8], ty: u8, idx: usize) -> Option<i32> {
    match ty {
        1 => {
            let v = bytes[idx] as i8;
            if v == i8::MIN || v == i8::MIN + 1 {
                None
            } else {
                Some(i32::from(v))
            }
        }
        2 => {
            let off = idx * 2;
            let v = i16::from_le_bytes(bytes[off..off + 2].try_into().unwrap());
            if v == i16::MIN || v == i16::MIN + 1 {
                None
            } else {
                Some(i32::from(v))
            }
        }
        3 => {
            let off = idx * 4;
            let v = i32::from_le_bytes(bytes[off..off + 4].try_into().unwrap());
            if v == i32::MIN || v == i32::MIN + 1 {
                None
            } else {
                Some(v)
            }
        }
        _ => None,
    }
}

#[inline(always)]
fn bcf_gt_is_eov(bytes: &[u8], ty: u8, idx: usize) -> bool {
    match ty {
        1 => bytes[idx] == 0x81,
        2 => {
            let off = idx * 2;
            i16::from_le_bytes(bytes[off..off + 2].try_into().unwrap()) == i16::MIN + 1
        }
        3 => {
            let off = idx * 4;
            i32::from_le_bytes(bytes[off..off + 4].try_into().unwrap()) == i32::MIN + 1
        }
        _ => true,
    }
}

#[inline(always)]
fn decode_bcf_gt_code(raw: Option<i32>) -> (GenotypeAllele, bool) {
    let Some(v) = raw else {
        return (GenotypeAllele::MISSING, false);
    };
    let u = v as u32;
    let phased = (u & 1) != 0;
    let shifted = u >> 1;
    if shifted == 0 {
        (GenotypeAllele::MISSING, phased)
    } else {
        let idx = shifted - 1;
        if idx < u32::from(GenotypeAllele::NONE.0) {
            (GenotypeAllele::allele(idx as u16), phased)
        } else {
            (GenotypeAllele::MISSING, phased)
        }
    }
}

#[inline(always)]
fn trim_nul(slice: &[u8]) -> &[u8] {
    match memchr::memchr(0, slice) {
        Some(idx) => &slice[..idx],
        None => slice,
    }
}

fn decode_raw_bcf_record(
    shared: &[u8],
    indiv: &[u8],
    maps: &BcfDecodeMaps,
    expected_num_samples: usize,
) -> Result<MergedSiteRecord> {
    if shared.len() < 24 {
        bail!("corrupt BCF record: shared section < 24 bytes");
    }
    let mut pos_cur = 4usize; // skip chrom_id (already checked)
    let pos_0based = bcf_i32(shared, &mut pos_cur)?;
    let pos = u32::try_from(pos_0based)
        .map_err(|_| anyhow!("negative BCF POS {pos_0based}"))?
        .saturating_add(1);
    let _rlen = bcf_i32(shared, &mut pos_cur)?;
    let qual_bits = bcf_u32(shared, &mut pos_cur)?;
    let qual = if qual_bits == BCF_FLOAT_MISSING_BITS || qual_bits == BCF_FLOAT_EOV_BITS {
        0.0
    } else {
        f32::from_bits(qual_bits)
    };
    let n_info = u16::from_le_bytes(bcf_slice(shared, &mut pos_cur, 2)?.try_into().unwrap()) as usize;
    let n_allele = u16::from_le_bytes(bcf_slice(shared, &mut pos_cur, 2)?.try_into().unwrap()) as usize;
    let n_fmt_sample = bcf_u32(shared, &mut pos_cur)?;
    let n_fmt = (n_fmt_sample >> 24) as usize;
    let n_sample = (n_fmt_sample & 0x00ff_ffff) as usize;
    if n_sample != expected_num_samples {
        bail!(
            "--pvcf BCF record at pos {} has {} samples, expected {}",
            pos,
            n_sample,
            expected_num_samples
        );
    }
    if n_allele == 0 {
        bail!("corrupt BCF record at pos {pos}: n_allele == 0");
    }

    // ID
    let (id_ty, id_len) = read_bcf_typed_header(shared, &mut pos_cur)?;
    let _ = bcf_slice(shared, &mut pos_cur, id_len * bcf_elem_size(id_ty)?)?;

    // REF
    let (ref_ty, ref_len) = read_bcf_typed_header(shared, &mut pos_cur)?;
    let ref_bytes = bcf_slice(shared, &mut pos_cur, ref_len * bcf_elem_size(ref_ty)?)?;
    let ref_allele = AlleleBytes::from_bytes(ref_bytes);

    // ALTs
    let k = n_allele - 1;
    let mut alt_alleles_b: CompactVec<AlleleBytes, 2> = CompactVec::new();
    for _ in 0..k {
        let (a_ty, a_len) = read_bcf_typed_header(shared, &mut pos_cur)?;
        let a_bytes = bcf_slice(shared, &mut pos_cur, a_len * bcf_elem_size(a_ty)?)?;
        alt_alleles_b.push(AlleleBytes::from_bytes(a_bytes));
    }
    let alt_alleles = alt_alleles_b.into_compact();

    // FILTER
    let (flt_ty, flt_len) = read_bcf_typed_header(shared, &mut pos_cur)?;
    let flt_bytes = bcf_slice(shared, &mut pos_cur, flt_len * bcf_elem_size(flt_ty)?)?;
    let mut filter = SiteFilter::PASS;
    if flt_ty != 0 && flt_len > 0 {
        for i in 0..flt_len {
            if let Some(fid) = bcf_int_at(flt_bytes, flt_ty, i)
                && fid >= 0
                && let Some(&f) = maps.filter_by_id.get(fid as usize)
            {
                filter.insert(f);
            }
        }
    }

    // INFO
    let mut info_dp_opt: Option<u32> = None;
    let mut info_ns_opt: Option<u32> = None;
    let mut info_an_opt: Option<u32> = None;
    let mut info_ac_b: CompactVec<u32, 5> = CompactVec::new();
    let mut info_af_b: CompactVec<f32, 5> = CompactVec::new();
    let mut info_aq_b: CompactVec<u32, 5> = CompactVec::new();
    let mut uncalled_alts_b: CompactVec<AlleleBytes, 1> = CompactVec::new();

    for _ in 0..n_info {
        let key_id = read_bcf_scalar_int(shared, &mut pos_cur)?;
        let (v_ty, v_len) = read_bcf_typed_header(shared, &mut pos_cur)?;
        let v_bytes = bcf_slice(shared, &mut pos_cur, v_len * bcf_elem_size(v_ty)?)?;
        let Some(kid) = key_id else {
            continue;
        };
        if Some(kid) == maps.info_dp {
            if v_len >= 1 && let Some(v) = bcf_int_at(v_bytes, v_ty, 0) {
                info_dp_opt = Some(v.max(0) as u32);
            }
        } else if Some(kid) == maps.info_ns {
            if v_len >= 1 && let Some(v) = bcf_int_at(v_bytes, v_ty, 0) {
                info_ns_opt = Some(v.max(0) as u32);
            }
        } else if Some(kid) == maps.info_an {
            if v_len >= 1 && let Some(v) = bcf_int_at(v_bytes, v_ty, 0) {
                info_an_opt = Some(v.max(0) as u32);
            }
        } else if Some(kid) == maps.info_ac {
            for i in 0..v_len {
                info_ac_b.push(bcf_int_at(v_bytes, v_ty, i).unwrap_or(0).max(0) as u32);
            }
        } else if Some(kid) == maps.info_aq {
            for i in 0..v_len {
                info_aq_b.push(bcf_int_at(v_bytes, v_ty, i).unwrap_or(0).max(0) as u32);
            }
        } else if Some(kid) == maps.info_af && v_ty == 5 {
            for i in 0..v_len {
                let off = i * 4;
                let bits = u32::from_le_bytes(v_bytes[off..off + 4].try_into().unwrap());
                if bits == BCF_FLOAT_MISSING_BITS || bits == BCF_FLOAT_EOV_BITS {
                    info_af_b.push(0.0);
                } else {
                    info_af_b.push(f32::from_bits(bits));
                }
            }
        } else if Some(kid) == maps.info_uncalled && v_ty == 7 {
            push_uncalled_tokens(&mut uncalled_alts_b, trim_nul(v_bytes));
        }
    }
    let mut info_ac = info_ac_b.into_compact();
    let mut info_af = info_af_b.into_compact();
    let mut info_aq = info_aq_b.into_compact();
    let uncalled_alts = uncalled_alts_b.into_compact();

    // FORMAT metadata scan (n_fmt hops over indiv)
    struct FmtCol<'a> {
        ty: u8,
        count: usize,
        data: &'a [u8],
    }
    let mut f_gt: Option<FmtCol<'_>> = None;
    let mut f_gq: Option<FmtCol<'_>> = None;
    let mut f_dp: Option<FmtCol<'_>> = None;
    let mut f_min_dp: Option<FmtCol<'_>> = None;
    let mut f_ad: Option<FmtCol<'_>> = None;
    let mut f_lad: Option<FmtCol<'_>> = None;
    let mut f_vaf: Option<FmtCol<'_>> = None;
    let mut f_lvaf: Option<FmtCol<'_>> = None;
    let mut f_pl: Option<FmtCol<'_>> = None;
    let mut f_lpl: Option<FmtCol<'_>> = None;
    let mut f_laa: Option<FmtCol<'_>> = None;
    let mut f_ft: Option<FmtCol<'_>> = None;
    let mut f_ps: Option<FmtCol<'_>> = None;
    let mut f_rnc: Option<FmtCol<'_>> = None;
    let mut local_alleles = false;

    let mut ind_cur = 0usize;
    for _ in 0..n_fmt {
        let key_id = read_bcf_scalar_int(indiv, &mut ind_cur)?;
        let (ty, count) = read_bcf_typed_header(indiv, &mut ind_cur)?;
        let esz = bcf_elem_size(ty)?;
        let data_len = n_sample
            .checked_mul(count)
            .and_then(|n| n.checked_mul(esz))
            .ok_or_else(|| anyhow!("BCF FORMAT byte size overflow"))?;
        let data = bcf_slice(indiv, &mut ind_cur, data_len)?;
        let Some(kid) = key_id else {
            continue;
        };
        let col = FmtCol { ty, count, data };
        if Some(kid) == maps.fmt_gt {
            f_gt = Some(col);
        } else if Some(kid) == maps.fmt_gq {
            f_gq = Some(col);
        } else if Some(kid) == maps.fmt_dp {
            f_dp = Some(col);
        } else if Some(kid) == maps.fmt_min_dp {
            f_min_dp = Some(col);
        } else if Some(kid) == maps.fmt_ad {
            f_ad = Some(col);
        } else if Some(kid) == maps.fmt_lad {
            local_alleles = true;
            f_lad = Some(col);
        } else if Some(kid) == maps.fmt_vaf {
            f_vaf = Some(col);
        } else if Some(kid) == maps.fmt_lvaf {
            local_alleles = true;
            f_lvaf = Some(col);
        } else if Some(kid) == maps.fmt_pl {
            f_pl = Some(col);
        } else if Some(kid) == maps.fmt_lpl {
            local_alleles = true;
            f_lpl = Some(col);
        } else if Some(kid) == maps.fmt_laa {
            local_alleles = true;
            f_laa = Some(col);
        } else if Some(kid) == maps.fmt_ft {
            f_ft = Some(col);
        } else if Some(kid) == maps.fmt_ps {
            f_ps = Some(col);
        } else if Some(kid) == maps.fmt_rnc {
            f_rnc = Some(col);
        }
    }

    let eff_ad = if local_alleles { f_lad } else { f_ad };
    let eff_vaf = if local_alleles { f_lvaf } else { f_vaf };
    let eff_pl = if local_alleles { f_lpl } else { f_pl };
    let eff_laa = if local_alleles { f_laa } else { None };

    let mut cols = SampleColumns::with_capacity_with_mode(n_sample, k, local_alleles);
    cols.num_samples = n_sample;
    cols.gt0.resize(n_sample, GenotypeAllele::MISSING);
    cols.gt1.resize(n_sample, GenotypeAllele::MISSING);
    cols.ft.resize(n_sample, SOA_FT_MISSING);
    cols.gq.resize(n_sample, i16::MIN);
    cols.dp.resize(n_sample, i32::MIN);
    cols.min_dp.resize(n_sample, i32::MIN);
    cols.ad_len.resize(n_sample, 0);
    cols.vaf_len.resize(n_sample, 0);
    cols.pl_len.resize(n_sample, 0);
    if local_alleles {
        cols.laa_len.resize(n_sample, 0);
        cols.laa_stride = cols
            .laa_stride
            .max(eff_laa.as_ref().map_or(0, |c| c.count));
        cols.laa_data
            .resize(n_sample * cols.laa_stride, BCF_U16_EOV);
        if eff_laa.is_none() && cols.laa_stride > 0 {
            for s in 0..n_sample {
                cols.laa_data[s * cols.laa_stride] = BCF_U16_MISSING;
            }
        }
    }
    cols.ad_stride = cols.ad_stride.max(eff_ad.as_ref().map_or(0, |c| c.count));
    cols.ad_data.resize(n_sample * cols.ad_stride, BCF_U16_EOV);
    if eff_ad.is_none() && cols.ad_stride > 0 {
        for s in 0..n_sample {
            cols.ad_data[s * cols.ad_stride] = BCF_U16_MISSING;
        }
    }
    cols.vaf_stride = cols
        .vaf_stride
        .max(eff_vaf.as_ref().map_or(0, |c| c.count));
    cols.vaf_data.resize(n_sample * cols.vaf_stride, 0.0);
    cols.pl_stride = cols.pl_stride.max(eff_pl.as_ref().map_or(0, |c| c.count));
    cols.pl_data.resize(n_sample * cols.pl_stride, BCF_U16_EOV);
    if eff_pl.is_none() && cols.pl_stride > 0 {
        for s in 0..n_sample {
            cols.pl_data[s * cols.pl_stride] = BCF_U16_MISSING;
        }
    }

    // 1. GT
    if let Some(gt) = f_gt
        && gt.ty != 0
        && gt.count > 0
    {
        for i in 0..n_sample {
            let base = i * gt.count;
            let (a0, _) = decode_bcf_gt_code(bcf_int_at(gt.data, gt.ty, base));
            if gt.count == 1 || bcf_gt_is_eov(gt.data, gt.ty, base + 1) {
                cols.gt0[i] = a0;
                cols.gt1[i] = GenotypeAllele::NONE;
                cols.any_haploid = true;
            } else {
                let (a1, phased) = decode_bcf_gt_code(bcf_int_at(gt.data, gt.ty, base + 1));
                cols.gt0[i] = a0;
                cols.gt1[i] = a1;
                cols.max_ploidy = 2;
                if phased {
                    if !cols.any_phased {
                        cols.any_phased = true;
                        cols.phased.resize(n_sample, 0);
                    }
                    cols.phased[i] = 1;
                }
            }
        }
    }

    // 2. GQ
    if let Some(gq) = f_gq
        && gq.ty != 0
        && gq.count > 0
    {
        for i in 0..n_sample {
            if let Some(v) = bcf_int_at(gq.data, gq.ty, i * gq.count)
                && v >= 0
            {
                let gq_i = i16::from(v.min(i32::from(u8::MAX)) as u8);
                cols.gq[i] = gq_i;
                cols.max_gq = cols.max_gq.max(gq_i);
            }
        }
    }

    // 3. DP
    if let Some(dp) = f_dp
        && dp.ty != 0
        && dp.count > 0
    {
        for i in 0..n_sample {
            if let Some(v) = bcf_int_at(dp.data, dp.ty, i * dp.count)
                && v >= 0
            {
                let dp_i = v.min(i32::from(u16::MAX));
                cols.dp[i] = dp_i;
                cols.max_dp = cols.max_dp.max(dp_i);
            }
        }
    }

    // 4. MIN_DP
    if let Some(mdp) = f_min_dp
        && mdp.ty != 0
        && mdp.count > 0
    {
        for i in 0..n_sample {
            if let Some(v) = bcf_int_at(mdp.data, mdp.ty, i * mdp.count)
                && v >= 0
            {
                let mdp_i = v.min(i32::from(u16::MAX));
                cols.min_dp[i] = mdp_i;
                cols.max_min_dp = cols.max_min_dp.max(mdp_i);
            }
        }
    }

    // 5. PS
    if let Some(ps) = f_ps
        && ps.ty != 0
        && ps.count > 0
    {
        for i in 0..n_sample {
            if let Some(v) = bcf_int_at(ps.data, ps.ty, i * ps.count)
                && v >= 0
            {
                if !cols.has_ps {
                    cols.has_ps = true;
                    cols.ps.resize(n_sample, i32::MIN);
                }
                cols.ps[i] = v;
                cols.max_ps = cols.max_ps.max(v);
            }
        }
    }

    // 6. FT
    if let Some(ft) = f_ft
        && ft.ty == 7
        && ft.count > 0
    {
        for i in 0..n_sample {
            let s = trim_nul(&ft.data[i * ft.count..(i + 1) * ft.count]);
            if let Some(status) = parse_sample_ft(s) {
                cols.ft[i] = status as u8;
                cols.max_ft_len = cols.max_ft_len.max(status.as_bytes().len());
            }
        }
    }

    // 7. RNC
    if let Some(rnc) = f_rnc
        && rnc.ty == 7
        && rnc.count > 0
    {
        for i in 0..n_sample {
            let s = trim_nul(&rnc.data[i * rnc.count..(i + 1) * rnc.count]);
            let pair = parse_rnc_bytes(s);
            let r1 = if cols.gt1[i].is_none() {
                NoCallReason::None
            } else {
                pair[1]
            };
            let packed = (pair[0] as u8) | ((r1 as u8) << 4);
            if packed != 0 {
                if !cols.has_rnc {
                    cols.has_rnc = true;
                    cols.rnc.resize(n_sample, 0);
                }
                cols.rnc[i] = packed;
            }
        }
    }

    // 8. LAA (when local_alleles)
    if local_alleles
        && let Some(laa) = eff_laa
        && laa.ty != 0
        && laa.count > 0
    {
        let stride = cols.laa_stride;
        for i in 0..n_sample {
            let src_base = i * laa.count;
            let dst_base = i * stride;
            let mut len = 0usize;
            for j in 0..laa.count {
                let Some(v) = bcf_int_at(laa.data, laa.ty, src_base + j) else {
                    break;
                };
                if v < 0 {
                    break;
                }
                let u = v.min(i32::from(u16::MAX)) as u16;
                cols.laa_data[dst_base + len] = u;
                cols.max_laa = cols.max_laa.max(u);
                len += 1;
            }
            cols.laa_len[i] = u16::try_from(len).unwrap_or(u16::MAX);
            cols.max_laa_len = cols.max_laa_len.max(len);
            if len == 0 && stride > 0 {
                cols.laa_data[dst_base] = BCF_U16_MISSING;
            }
        }
    }

    // 9. AD / LAD
    if let Some(ad) = eff_ad
        && ad.ty != 0
        && ad.count > 0
    {
        let stride = cols.ad_stride;
        for i in 0..n_sample {
            let src_base = i * ad.count;
            let dst_base = i * stride;
            let mut len = 0usize;
            for j in 0..ad.count {
                let Some(v) = bcf_int_at(ad.data, ad.ty, src_base + j) else {
                    break;
                };
                if v < 0 {
                    break;
                }
                let clamped = v.min(i32::from(i16::MAX)) as u16;
                cols.ad_data[dst_base + len] = clamped;
                cols.max_ad = cols.max_ad.max(clamped as i16);
                len += 1;
            }
            cols.ad_len[i] = u16::try_from(len).unwrap_or(u16::MAX);
            cols.max_ad_len = cols.max_ad_len.max(len);
            if len == 0 && stride > 0 {
                cols.ad_data[dst_base] = BCF_U16_MISSING;
            }
        }
    }

    // 10. VAF / LVAF
    if let Some(vaf) = eff_vaf
        && vaf.ty == 5
        && vaf.count > 0
    {
        let stride = cols.vaf_stride;
        for i in 0..n_sample {
            let src_base = i * vaf.count;
            let dst_base = i * stride;
            let mut len = 0usize;
            for j in 0..vaf.count {
                let off = (src_base + j) * 4;
                let bits = u32::from_le_bytes(vaf.data[off..off + 4].try_into().unwrap());
                if bits == BCF_FLOAT_MISSING_BITS || bits == BCF_FLOAT_EOV_BITS {
                    break;
                }
                cols.vaf_data[dst_base + len] = f32::from_bits(bits);
                len += 1;
            }
            cols.vaf_len[i] = u16::try_from(len).unwrap_or(u16::MAX);
            cols.max_vaf_len = cols.max_vaf_len.max(len);
            if len > 0 {
                cols.any_vaf = true;
            }
        }
    }

    // 11. PL / LPL
    if let Some(pl) = eff_pl
        && pl.ty != 0
        && pl.count > 0
    {
        let stride = cols.pl_stride;
        for i in 0..n_sample {
            let src_base = i * pl.count;
            let dst_base = i * stride;
            let mut len = 0usize;
            for j in 0..pl.count {
                let Some(v) = bcf_int_at(pl.data, pl.ty, src_base + j) else {
                    break;
                };
                if v < 0 {
                    break;
                }
                let clamped = v.min(i32::from(i16::MAX)) as u16;
                cols.pl_data[dst_base + len] = clamped;
                cols.max_pl = cols.max_pl.max(clamped as i16);
                len += 1;
            }
            cols.pl_len[i] = u32::try_from(len).unwrap_or(u32::MAX);
            cols.max_pl_len = cols.max_pl_len.max(len);
            if len == 0 && stride > 0 {
                cols.pl_data[dst_base] = BCF_U16_MISSING;
            }
        }
    }

    // Populate derived INFO fields only if missing from BCF header/INFO
    let need_derived_counts = info_dp_opt.is_none()
        || info_ns_opt.is_none()
        || info_an_opt.is_none()
        || info_ac.len() != k;
    let mut derived_dp = 0u32;
    let mut derived_ns = 0u32;
    let mut derived_an = 0u32;
    let mut derived_ac: CompactSlice<u32, 5> = if need_derived_counts {
        CompactSlice::from_elem(0, k)
    } else {
        CompactSlice::new()
    };
    if need_derived_counts {
        for s_idx in 0..n_sample {
            if cols.dp[s_idx] != i32::MIN {
                derived_dp = derived_dp.saturating_add(cols.dp[s_idx].max(0) as u32);
            }
            accumulate_gt_counts(
                [cols.gt0[s_idx], cols.gt1[s_idx]],
                &mut derived_ns,
                &mut derived_an,
                &mut derived_ac,
            );
        }
    }
    if info_ac.len() != k {
        info_ac = derived_ac;
    }
    if info_af.len() != k {
        info_af.resize(k, 0.0);
    }
    if info_aq.len() != k {
        info_aq.clear();
        info_aq.resize(k, 0);
        let mut call_buf = SampleGenotypeCall::default();
        for s_idx in 0..n_sample {
            cols.read_into(s_idx, &mut call_buf);
            update_sample_allele_aq(&call_buf, k, local_alleles, &mut info_aq);
        }
    }

    Ok(MergedSiteRecord {
        site: UnifiedSite {
            pos,
            ref_allele,
            alt_alleles,
            uncalled_alts,
            qual,
        },
        filter,
        info_ns: info_ns_opt.unwrap_or(derived_ns),
        info_an: info_an_opt.unwrap_or(derived_an),
        info_ac,
        info_af,
        info_aq,
        info_dp: info_dp_opt.unwrap_or(derived_dp),
        rich_info: RichInfoFields::default(),
        samples: cols,
    })
}

fn read_exact_or_eof_bcf<R: Read>(reader: &mut R, buf: &mut [u8]) -> std::io::Result<bool> {
    let mut read = 0usize;
    while read < buf.len() {
        match reader.read(&mut buf[read..]) {
            Ok(0) => {
                if read == 0 {
                    return Ok(false);
                }
                return Err(std::io::Error::new(
                    std::io::ErrorKind::UnexpectedEof,
                    "unexpected EOF reading BCF record header",
                ));
            }
            Ok(n) => read += n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok(true)
}

/// Decodes buffered raw BCF `(shared, indiv)` slices in parallel using `maps` for `expected_samples`.
fn flush_pvcf_bcf_batch(
    raw_slab: &mut Vec<u8>,
    spans: &mut Vec<(usize, usize, usize)>,
    maps: &BcfDecodeMaps,
    expected_samples: usize,
    region: &MacroRegion,
    out: &mut PvcfMacroRegionData,
) -> Result<()> {
    if spans.is_empty() {
        return Ok(());
    }
    let parsed: Vec<MergedSiteRecord> = if spans.len() == 1 {
        let (off, s_len, i_len) = spans[0];
        vec![decode_raw_bcf_record(
            &raw_slab[off..off + s_len],
            &raw_slab[off + s_len..off + s_len + i_len],
            maps,
            expected_samples,
        )?]
    } else {
        spans
            .par_iter()
            .map(|&(off, s_len, i_len)| {
                decode_raw_bcf_record(
                    &raw_slab[off..off + s_len],
                    &raw_slab[off + s_len..off + s_len + i_len],
                    maps,
                    expected_samples,
                )
            })
            .collect::<Result<Vec<_>>>()?
    };
    for merged in parsed {
        if merged.site.end_pos() < region.start {
            continue;
        }
        out.push_record(region, merged);
    }
    raw_slab.clear();
    spans.clear();
    Ok(())
}

fn read_pvcf_bcf_chunks(
    pvcf: &BasePvcfDataset,
    region: &MacroRegion,
    chunks: &[Chunk],
    effective_end: u32,
    out: &mut PvcfMacroRegionData,
) -> Result<()> {
    let maps = pvcf.bcf_maps.as_deref().ok_or_else(|| {
        anyhow!(
            "missing cached BCF decode maps for --pvcf {}",
            pvcf.path.display()
        )
    })?;
    let Some(&target_chrom_id) = maps.contig_id_by_name.get(&region.contig_name) else {
        return Ok(());
    };
    let pread = PreadFileReader::from_borrowed_or_open(&pvcf.file, &pvcf.path, PVCF_READ_BUF_BYTES)?;
    let mut reader = FastBgzfReader::new(pread);
    let expected_samples = pvcf.sample_names.len();
    let mut raw_slab: Vec<u8> = Vec::with_capacity(PVCF_BCF_PARSE_BATCH_BYTES.min(2 * 1024 * 1024));
    let mut spans: Vec<(usize, usize, usize)> = Vec::with_capacity(PVCF_BCF_PARSE_BATCH_RECORDS);
    let mut scratch_shared: Vec<u8> = Vec::with_capacity(4096);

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
                let mut hdr = [0u8; 8];
                if !read_exact_or_eof_bcf(r, &mut hdr)? {
                    break;
                }
                let l_shared = u32::from_le_bytes(hdr[0..4].try_into().unwrap()) as usize;
                let l_indiv = u32::from_le_bytes(hdr[4..8].try_into().unwrap()) as usize;
                if l_shared < 24 {
                    bail!("corrupt BCF record header: l_shared={l_shared} < 24");
                }
                scratch_shared.resize(l_shared, 0);
                r.read_exact(&mut scratch_shared)?;

                let chrom_id = i32::from_le_bytes(scratch_shared[0..4].try_into().unwrap());
                let pos_0 = i32::from_le_bytes(scratch_shared[4..8].try_into().unwrap());
                let rlen = i32::from_le_bytes(scratch_shared[8..12].try_into().unwrap());
                let pos = (pos_0 as u32).saturating_add(1);

                let skip_record = if chrom_id != target_chrom_id {
                    true
                } else if pos > effective_end {
                    // Past target interval on target contig: stop reading this chunk
                    if l_indiv > 0 {
                        std::io::copy(&mut r.take(l_indiv as u64), &mut std::io::sink())?;
                    }
                    break;
                } else {
                    rlen > 0 && pos.saturating_add((rlen - 1) as u32) < region.start
                };

                if skip_record {
                    if l_indiv > 0 {
                        std::io::copy(&mut r.take(l_indiv as u64), &mut std::io::sink())?;
                    }
                    continue;
                }

                let off = raw_slab.len();
                raw_slab.extend_from_slice(&scratch_shared);
                let indiv_off = raw_slab.len();
                raw_slab.resize(indiv_off + l_indiv, 0);
                if l_indiv > 0 {
                    r.read_exact(&mut raw_slab[indiv_off..indiv_off + l_indiv])?;
                }
                spans.push((off, l_shared, l_indiv));

                if spans.len() >= PVCF_BCF_PARSE_BATCH_RECORDS
                    || raw_slab.len() >= PVCF_BCF_PARSE_BATCH_BYTES
                {
                    flush_pvcf_bcf_batch(
                        &mut raw_slab,
                        &mut spans,
                        maps,
                        expected_samples,
                        region,
                        out,
                    )?;
                }
            }
            flush_pvcf_bcf_batch(
                &mut raw_slab,
                &mut spans,
                maps,
                expected_samples,
                region,
                out,
            )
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

fn parse_laa_slice(v: &[u8], out: &mut Vec<u16>) {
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

fn parse_pvcf_sample_col_into(format_col: &[u8], sample_col: &[u8], out: &mut SampleGenotypeCall) {
    out.gt = [GenotypeAllele::MISSING, GenotypeAllele::MISSING];
    out.phased = false;
    out.ft = None;
    out.gq = None;
    out.dp = None;
    out.min_dp = None;
    out.laa.clear();
    out.ad.clear();
    out.vaf.clear();
    out.pl.clear();
    out.ps = None;
    out.rnc = [NoCallReason::None; 2];

    for (k, v) in format_col
        .split(|&b| b == b':')
        .zip(sample_col.split(|&b| b == b':'))
    {
        match k {
            b"GT" => {
                (out.gt, out.phased, _) = parse_gt(v);
            }
            b"GQ" => out.gq = parse_u8_clamped(v),
            b"DP" => out.dp = parse_u16_clamped(v),
            b"MIN_DP" => out.min_dp = parse_u16_clamped(v),
            b"LAA" => parse_laa_slice(v, &mut out.laa),
            b"AD" | b"LAD" => {
                out.ad.clear();
                parse_ad_slice(v, &mut out.ad);
            }
            b"VAF" | b"LVAF" => {
                out.vaf.clear();
                parse_vaf_slice(v, &mut out.vaf);
            }
            b"PL" | b"LPL" => {
                out.pl.clear();
                parse_pl_slice(v, &mut out.pl);
            }
            b"FT" => out.ft = parse_sample_ft(v),
            b"PS" => out.ps = parse_u32_fast(v),
            b"RNC" => out.rnc = parse_rnc_bytes(v),
            _ => {}
        }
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
    let ref_allele = AlleleBytes::from_bytes(ref_b);
    let mut alt_alleles_b: CompactVec<AlleleBytes, 2> = CompactVec::new();
    if alt_b != b"." && !alt_b.is_empty() {
        for alt in alt_b.split(|&b| b == b',') {
            alt_alleles_b.push(AlleleBytes::from_bytes(alt));
        }
    }
    let alt_alleles = alt_alleles_b.into_compact();
    let k = alt_alleles.len();
    let qual = parse_f32_fast(qual_b).unwrap_or(0.0);
    let filter = parse_pvcf_site_filter(filter_b);

    let mut info_dp_opt: Option<u32> = None;
    let mut info_ns_opt: Option<u32> = None;
    let mut info_an_opt: Option<u32> = None;
    let mut info_ac_b: CompactVec<u32, 5> = CompactVec::new();
    let mut info_af_b: CompactVec<f32, 5> = CompactVec::new();
    let mut info_aq_b: CompactVec<u32, 5> = CompactVec::new();
    let mut uncalled_alts_b: CompactVec<AlleleBytes, 1> = CompactVec::new();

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
                    info_ac_b.push(parse_u32_fast(tok).unwrap_or(0));
                }
            } else if let Some(v) = item.strip_prefix(b"AF=") {
                for tok in v.split(|&b| b == b',') {
                    info_af_b.push(parse_f32_fast(tok).unwrap_or(0.0));
                }
            } else if let Some(v) = item.strip_prefix(b"AQ=") {
                for tok in v.split(|&b| b == b',') {
                    info_aq_b.push(parse_u32_fast(tok).unwrap_or(0));
                }
            } else if let Some(v) = item.strip_prefix(b"UNCALLED=") {
                push_uncalled_tokens(&mut uncalled_alts_b, v);
            }
        }
    }
    let mut info_ac = info_ac_b.into_compact();
    let mut info_af = info_af_b.into_compact();
    let mut info_aq = info_aq_b.into_compact();
    let uncalled_alts = uncalled_alts_b.into_compact();

    let local_alleles = format_b
        .split(|&b| b == b':')
        .any(|tok| matches!(tok, b"LAA" | b"LAD" | b"LVAF" | b"LPL"));
    let need_derived_counts = info_dp_opt.is_none()
        || info_ns_opt.is_none()
        || info_an_opt.is_none()
        || info_ac.len() != k;
    let need_derived_aq = info_aq.len() != k;
    let mut derived_dp = 0u32;
    let mut derived_ns = 0u32;
    let mut derived_an = 0u32;
    let mut derived_ac: CompactSlice<u32, 5> = if need_derived_counts {
        CompactSlice::from_elem(0, k)
    } else {
        CompactSlice::new()
    };
    if need_derived_aq {
        info_aq.clear();
        info_aq.resize(k, 0);
    }

    let mut cols = SampleColumns::with_capacity_with_mode(expected_num_samples, k, local_alleles);
    let mut call_buf = SampleGenotypeCall::default();
    let mut sample_count = 0usize;
    for sample_col in samples_rest.split(|&b| b == b'\t') {
        parse_pvcf_sample_col_into(format_b, sample_col, &mut call_buf);
        if need_derived_counts {
            if let Some(dp) = call_buf.dp {
                derived_dp = derived_dp.saturating_add(dp as u32);
            }
            accumulate_gt_counts(call_buf.gt, &mut derived_ns, &mut derived_an, &mut derived_ac);
        }
        if need_derived_aq {
            update_sample_allele_aq(&call_buf, k, local_alleles, &mut info_aq);
        }
        cols.push_ref(&call_buf);
        sample_count += 1;
    }
    if sample_count != expected_num_samples {
        bail!(
            "--pvcf record at pos {} has {} sample columns, expected {}",
            pos,
            sample_count,
            expected_num_samples
        );
    }
    if info_ac.len() != k {
        info_ac = derived_ac;
    }
    if info_af.len() != k {
        info_af.resize(k, 0.0);
    }

    Ok(MergedSiteRecord {
        site: UnifiedSite {
            pos,
            ref_allele,
            alt_alleles,
            uncalled_alts,
            qual,
        },
        filter,
        info_ns: info_ns_opt.unwrap_or(derived_ns),
        info_an: info_an_opt.unwrap_or(derived_an),
        info_ac,
        info_af,
        info_aq,
        info_dp: info_dp_opt.unwrap_or(derived_dp),
        rich_info: RichInfoFields::default(),
        samples: cols,
    })
}

fn push_uncalled_tokens(out: &mut CompactVec<AlleleBytes, 1>, raw: &[u8]) {
    for tok in raw.split(|&b| b == b',') {
        if !tok.is_empty() && tok != b"." {
            out.push(AlleleBytes::from_bytes(tok));
        }
    }
}

#[cfg(test)]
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
    ) -> CompactSlice<u32, 5> {
        let mut out: CompactVec<u32, 5> = CompactVec::new();
        match info.get(key).and_then(|v| v) {
            Some(InfoValue::Integer(v)) => out.push((*v).max(0) as u32),
            Some(InfoValue::Array(InfoArray::Integer(vals))) => {
                for v in vals {
                    out.push(v.unwrap_or(0).max(0) as u32);
                }
            }
            _ => {}
        }
        out.into_compact()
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

    fn sample_u16_vec(
        sample: &noodles::vcf::variant::record_buf::samples::Sample<'_>,
        key: &str,
    ) -> Vec<u16> {
        let mut out = Vec::new();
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
    let mut alt_alleles: CompactSlice<AlleleBytes, 2> = CompactSlice::new();
    for alt in rec_buf.alternate_bases().as_ref() {
        let alt_str = alt
            .as_deref()
            .ok_or_else(|| anyhow!("BCF record contains missing ALT allele"))?;
        alt_alleles.push(AlleleBytes::from_slice(alt_str.as_bytes()));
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

    let mut info_af_b: CompactVec<f32, 5> = CompactVec::new();
    match info.get("AF").and_then(|v| v) {
        Some(InfoValue::Float(v)) => info_af_b.push(*v),
        Some(InfoValue::Array(InfoArray::Float(vals))) => {
            for v in vals {
                info_af_b.push(v.unwrap_or(0.0));
            }
        }
        _ => {}
    }
    let info_af = info_af_b.into_compact();

    let mut uncalled_alts_b: CompactVec<AlleleBytes, 1> = CompactVec::new();
    match info.get("UNCALLED").and_then(|v| v) {
        Some(InfoValue::String(s)) => push_uncalled_tokens(&mut uncalled_alts_b, s.as_bytes()),
        Some(InfoValue::Array(InfoArray::String(vals))) => {
            for item in vals.iter().flatten() {
                push_uncalled_tokens(&mut uncalled_alts_b, item.as_bytes());
            }
        }
        _ => {}
    }
    let uncalled_alts = uncalled_alts_b.into_compact();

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
            Vec::new()
        };
        let ad = sample_u16_vec(&sample, if local_alleles { "LAD" } else { "AD" });
        let pl = sample_u16_vec(&sample, if local_alleles { "LPL" } else { "PL" });

        let mut vaf: Vec<f32> = Vec::new();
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

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn finalize_parsed_merged_record(
    site: UnifiedSite,
    filter: SiteFilter,
    info_dp_opt: Option<u32>,
    info_ns_opt: Option<u32>,
    info_an_opt: Option<u32>,
    mut info_ac: CompactSlice<u32, 5>,
    mut info_af: CompactSlice<f32, 5>,
    mut info_aq: CompactSlice<u32, 5>,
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
    let mut derived_ac: CompactSlice<u32, 5> = if need_derived_counts {
        CompactSlice::from_elem(0, k)
    } else {
        CompactSlice::new()
    };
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
        info_aq.clear();
        info_aq.resize(k, 0);
        for call in &samples {
            update_sample_allele_aq(call, k, local_alleles, &mut info_aq);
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
                            qualifying && var.ref_len() > base.site.ref_allele.len();
                        let novel_called_alt = var.iter_alts().enumerate().any(|(alt_idx, alt)| {
                            is_local_allele_called(var, alt_idx + 1, eff_ploidy)
                                && !base.site.alt_alleles.iter().any(|c_alt| {
                                    allele_matches_padded(
                                        var.ref_bytes(),
                                        alt,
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

        let mut call = SampleGenotypeCall::default();
        for s_idx in 0..num_existing {
            merged.samples.read_into(s_idx, &mut call);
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
                merged.samples.read_into(s_idx, &mut call);
                accumulate_gt_counts(
                    call.gt,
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

            if var_cursor < variants.len() && variants.at(var_cursor).pos == site_pos {
                let var = variants.at(var_cursor);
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
                    for (alt_idx, alt) in var.iter_alts().enumerate() {
                        if is_local_allele_called(var, alt_idx + 1, eff_ploidy)
                            || alt == var.ref_bytes()
                            || merged.site.alt_alleles.iter().any(|c_alt| {
                                allele_matches_padded(
                                    var.ref_bytes(),
                                    alt,
                                    &merged.site.ref_allele,
                                    c_alt,
                                )
                            })
                        {
                            continue;
                        }
                        let formatted =
                            format_uncalled_alt(var.ref_bytes(), alt, &merged.site.ref_allele);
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
    buf.is_pvcf_synthesized = true;
    let mut call = SampleGenotypeCall::default();

    for rec in spanning_records.iter().chain(base_records.iter()) {
        if sample_idx >= rec.samples.len() {
            continue;
        }
        rec.samples.read_into(sample_idx, &mut call);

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

        let is_missing_gt_call =
            call.gt[0].is_missing() || (!call.is_haploid() && call.gt[1].is_missing());

        // Omit redundant downstream `*`-only records (`0/*`, `*/*`, `*`) when they start
        // before `win_start` (cannot emit in `[win_start, win_end]` and cannot act as an
        // upstream deletion) or when the active (latest) upstream deletion in `buf.variants`
        // spans `rec.site.pos` and reproduces this record's phasing/PS. Otherwise keep the
        // record (compacted to 1-bp `ref_allele` below so it cannot spill downstream);
        // `merge_compound_het_spanning_del` guards against double `*` injection via
        // `existing_star_count >= del_hap_count.max(1)`.
        let is_star_only = has_called_star && !has_called_non_star_alt;
        if is_star_only {
            if rec.site.pos < win_start {
                continue;
            }
            let active_upstream_del = buf.variants.iter().rev().find(|&v| {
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
            if let Some(up) = active_upstream_del {
                let up_hap_deletes = |g: GenotypeAllele| -> bool {
                    g.index().is_some_and(|idx| {
                        idx >= 1
                            && (idx - 1) < up.alt_count()
                            && allele_deletes_pos(
                                up.pos,
                                up.ref_bytes(),
                                up.alt_bytes(idx - 1),
                                rec.site.pos,
                            )
                    })
                };
                let up_has_missing =
                    up.gt[0].is_missing() || (!up.is_haploid() && up.gt[1].is_missing());
                let preserves_phase = if is_missing_gt_call || up_has_missing {
                    false
                } else if !call.phased {
                    let up_del_count = usize::from(up_hap_deletes(up.gt[0]))
                        + usize::from(!up.is_haploid() && up_hap_deletes(up.gt[1]));
                    let star_count = call
                        .gt
                        .iter()
                        .filter(|g| g.index() == star_idx)
                        .count();
                    !up.phased()
                        && call.is_haploid() == up.is_haploid()
                        && up_del_count == star_count
                } else {
                    up.phased()
                        && up.ps() == call.ps
                        && !call.is_haploid()
                        && !up.is_haploid()
                        && up_hap_deletes(up.gt[0]) == (call.gt[0].index() == star_idx)
                        && up_hap_deletes(up.gt[1]) == (call.gt[1].index() == star_idx)
                };
                if preserves_phase {
                    continue;
                }
            }
        }

        // A multi-base `./.` record from an earlier window (`pos < win_start`) can never match
        // a site inside `[win_start, win_end]` and must not poison `0/0` sites after clamping.
        if is_missing_gt_call
            && !has_called_alt
            && rec.site.ref_allele.len() > 1
            && rec.site.pos < win_start
        {
            continue;
        }

        let is_ref_block_call =
            call.laa.is_empty() && call.ad.is_empty() && call.vaf.is_empty() && !has_called_alt;

        if is_ref_block_call {
            let mut flags = 0u8;
            if is_missing_gt_call {
                flags |= REF_FLAG_MISSING_GT;
                if rec.site.ref_allele.len() > 1 {
                    // A `./.` call at a multi-base pVCF site only means that site's own span could
                    // not be called; never let partial overlaps poison neighboring `0/0` sites.
                    flags |= REF_FLAG_EXACT_SITE_ONLY;
                }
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

            let (pl_00, pl_01, pl_11) = if call.pl.is_empty() && !is_missing_gt_call {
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

            let (ref_allele, alt_alleles, gt, ad, vaf, pl) = if is_star_only
                && let Some(si) = star_idx
            {
                // Compact kept `*`-only records to 1-bp `ref_allele` + single `*` ALT so
                // `end_pos() == pos` and `variant_to_ref_block` can never fabricate `0|0`
                // calls at downstream sites beyond the upstream deletion's span.
                let mut compact_gt = call.gt;
                for g in &mut compact_gt {
                    if g.index() == Some(si) {
                        *g = GenotypeAllele::allele(1);
                    }
                }
                let compact_ad = if call.ad.len() > si {
                    compact_slice![call.ad[0], call.ad[si]]
                } else {
                    CompactSlice::new()
                };
                let compact_vaf = if call.vaf.len() >= si {
                    compact_slice![call.vaf[si - 1]]
                } else {
                    CompactSlice::new()
                };
                let non_ref = k + 1;
                let compact_pl = if call.is_haploid() && pl.len() > non_ref {
                    compact_slice![pl[0], pl[si], pl[non_ref]]
                } else if !call.is_haploid() && pl.len() > diploid_pl_index(non_ref, non_ref) {
                    compact_slice![
                        pl[diploid_pl_index(0, 0)],
                        pl[diploid_pl_index(0, si)],
                        pl[diploid_pl_index(si, si)],
                        pl[diploid_pl_index(0, non_ref)],
                        pl[diploid_pl_index(si, non_ref)],
                        pl[diploid_pl_index(non_ref, non_ref)],
                    ]
                } else {
                    CompactSlice::new()
                };
                (
                    AlleleBytes::from_slice(&rec.site.ref_allele[..1]),
                    compact_slice![AlleleBytes::from_slice(b"*")],
                    compact_gt,
                    compact_ad,
                    compact_vaf,
                    compact_pl,
                )
            } else {
                (
                    rec.site.ref_allele.clone(),
                    rec.site.alt_alleles.iter().cloned().collect(),
                    call.gt,
                    CompactSlice::from_slice(&call.ad),
                    CompactSlice::from_slice(&call.vaf),
                    CompactSlice::from_vec(pl),
                )
            };
            buf.variants.push(VariantRecord::from_parts(
                rec.site.pos,
                if has_called_alt { rec.site.qual } else { 0.0 },
                call.ft.unwrap_or(FilterStatus::Pass),
                ref_allele,
                alt_alleles,
                ad,
                vaf,
                pl,
                gt,
                call.phased,
                call.gq.unwrap_or(0),
                call.dp.unwrap_or(0),
                call.min_dp,
                call.ps,
            ));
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
    use crate::schema::CompactSlice;
    use super::*;
    use crate::genotyper::{DefaultDeepVariantAggregator, VariantIdMode};
    use crate::index::write_indexed_gvcf_from_str;
    use crate::writer::{
        BcfStringMap, CohortVcfWriter, DEFAULT_BGZF_COMPRESSION_LEVEL, HeaderMetadata,
        OutputIndexFormat, encode_indexed_window_records_for_format_with_options,
    };
    use crate::compact_slice;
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
                ref_allele: compact_slice![b'A'],
                alt_alleles: compact_slice![compact_slice![b'G']],
                uncalled_alts: compact_slice![compact_slice![b'T']],
                qual: 55.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 4,
            info_ac: compact_slice![1],
            info_af: compact_slice![0.25],
            info_aq: compact_slice![500],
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
                        laa: vec![],
                        ad: vec![15, 15],
                        vaf: vec![0.5],
                        pl: vec![500, 0, 480],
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
                        laa: vec![],
                        ad: vec![],
                        vaf: vec![],
                        pl: vec![0, 45, 450],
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
                    ref_allele: compact_slice![b'A'],
                    alt_alleles: compact_slice![compact_slice![b'G']],
                    uncalled_alts: compact_slice![],
                    qual: 50.0,
                },
                filter: SiteFilter::PASS,
                info_ns: 2,
                info_an: 4,
                info_ac: compact_slice![1],
                info_af: compact_slice![0.25],
                info_aq: compact_slice![500],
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
                            laa: vec![],
                            ad: vec![13, 12],
                            vaf: vec![0.48],
                            pl: vec![500, 0, 480],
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
                            laa: vec![],
                            ad: vec![],
                            vaf: vec![],
                            pl: vec![0, 45, 450],
                            ps: None,
                            rnc: [NoCallReason::None; 2],
                        },
                    ],
                ),
            },
            MergedSiteRecord {
                site: UnifiedSite {
                    pos: 2000,
                    ref_allele: compact_slice![b'C'],
                    alt_alleles: compact_slice![compact_slice![b'T']],
                    uncalled_alts: compact_slice![],
                    qual: 45.0,
                },
                filter: SiteFilter::PASS,
                info_ns: 2,
                info_an: 4,
                info_ac: compact_slice![1],
                info_af: compact_slice![0.25],
                info_aq: compact_slice![450],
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
                            laa: vec![],
                            ad: vec![13, 13],
                            vaf: vec![0.5],
                            pl: vec![450, 0, 420],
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
                            laa: vec![],
                            ad: vec![],
                            vaf: vec![],
                            pl: vec![0, 48, 480],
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
            laa: vec![],
            ad: vec![15, 15],
            vaf: vec![0.5],
            pl: vec![500, 0, 480],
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
            laa: vec![],
            ad: vec![],
            vaf: vec![],
            pl: vec![0, 0, 0],
            ps: None,
            rnc: [NoCallReason::InputUncalled, NoCallReason::InputUncalled],
        });

        let rec = MergedSiteRecord {
            site: UnifiedSite {
                pos: 1000,
                ref_allele: compact_slice![b'A'],
                alt_alleles: compact_slice![compact_slice![b'G']],
                uncalled_alts: compact_slice![],
                qual: 55.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: compact_slice![1],
            info_af: compact_slice![0.5],
            info_aq: compact_slice![500],
            info_dp: 40,
            rich_info: RichInfoFields {
                flags: ExtraInfoFlags::ALL,
                maf: Some(0.5),
                f_missing: Some(0.5),
                ac_hom: compact_slice![0],
                ac_het: compact_slice![1],
                ac_hemi: compact_slice![0],
                hwe: compact_slice![1.0],
                exc_het: compact_slice![1.0],
                ab: compact_slice![Some(0.5)],
                pass_ac: compact_slice![1],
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
            ..MergeConfig::default()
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
            ..MergeConfig::default()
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
            ..MergeConfig::default()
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
                ref_allele: compact_slice![b'A'],
                alt_alleles: compact_slice![compact_slice![b'T']],
                uncalled_alts: compact_slice![compact_slice![b'G'], compact_slice![b'C']],
                qual: 50.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: compact_slice![1],
            info_af: compact_slice![0.5],
            info_aq: compact_slice![400],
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
                    laa: vec![],
                    ad: vec![10, 10],
                    vaf: vec![0.5],
                    pl: vec![400, 0, 420],
                    ps: None,
                    rnc: [NoCallReason::None; 2],
                }],
            ),
        };
        let mut dirty_rec = base_rec.clone();
        dirty_rec.site.alt_alleles.push(compact_slice![b'G']); // G promoted to ALT
        dirty_rec.site.uncalled_alts.clear();
        dirty_rec.info_ac.push(1);
        preserve_base_pvcf_uncalled_alts(std::slice::from_mut(&mut dirty_rec), &[base_rec]);
        assert_eq!(dirty_rec.site.uncalled_alts.len(), 1);
        assert_eq!(dirty_rec.site.uncalled_alts[0].as_slice(), b"C");

        // 2. synthesize_existing_sample_window_buffer sets qual=0.0 on 0/0 records carrying AD/VAF
        let site_with_00_ad = MergedSiteRecord {
            site: UnifiedSite {
                pos: 200,
                ref_allele: compact_slice![b'C'],
                alt_alleles: compact_slice![compact_slice![b'A']],
                uncalled_alts: compact_slice![],
                qual: 80.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: compact_slice![0],
            info_af: compact_slice![0.0],
            info_aq: compact_slice![0],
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
                    laa: vec![],
                    ad: vec![25, 0],
                    vaf: vec![0.0],
                    pl: vec![0, 35, 350],
                    ps: None,
                    rnc: [NoCallReason::None; 2],
                }],
            ),
        };
        let synth = synthesize_existing_sample_window_buffer(&[site_with_00_ad], &[], 0, 1, 1000);
        assert_eq!(synth.variants.len(), 1);
        assert_eq!(synth.variants.at(0).qual, 0.0);

        // 3. Clean-site masking of the only PASS carrier leaves LowQual carrier -> FILTER=LowQual
        let clean_base = MergedSiteRecord {
            site: UnifiedSite {
                pos: 300,
                ref_allele: compact_slice![b'G'],
                alt_alleles: compact_slice![compact_slice![b'T']],
                uncalled_alts: compact_slice![],
                qual: 45.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 4,
            info_ac: compact_slice![2],
            info_af: compact_slice![0.5],
            info_aq: compact_slice![300],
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
                        laa: vec![],
                        ad: vec![2, 3],
                        vaf: vec![0.6],
                        pl: vec![100, 0, 90],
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
                        laa: vec![],
                        ad: vec![15, 15],
                        vaf: vec![0.5],
                        pl: vec![300, 0, 280],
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
                ref_allele: compact_slice![b'A'],
                alt_alleles: compact_slice![compact_slice![b'C'], compact_slice![b'G']],
                uncalled_alts: compact_slice![],
                qual: 70.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 4,
            info_ac: compact_slice![0, 1],
            info_af: compact_slice![0.0, 0.25],
            info_aq: compact_slice![0, 400],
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
                        laa: vec![2],
                        ad: vec![15, 15],
                        vaf: vec![0.5],
                        pl: vec![400, 0, 420],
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
                        ad: vec![15, 0, 15],
                        vaf: vec![0.0, 0.5],
                        pl: vec![400, 990, 990, 0, 990, 420],
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(40),
                        dp: Some(25),
                        min_dp: Some(20),
                        pl: vec![0, 40, 400, 40, 400, 400],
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
        assert_eq!(synth_s1.variants.at(0).ad(), &[15, 0, 15]);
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
                ref_allele: compact_slice![b'A'],
                alt_alleles: compact_slice![compact_slice![b'C'], compact_slice![b'G']],
                uncalled_alts: compact_slice![],
                qual: 60.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 2,
            info_ac: compact_slice![1, 0],
            info_af: compact_slice![0.5, 0.0],
            info_aq: compact_slice![400, 0],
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
                        laa: vec![1],
                        ad: vec![0, 25],
                        vaf: vec![1.0],
                        pl: vec![400, 0],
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

    #[test]
    fn test_direct_bcf_decoder_parity_with_record_buf() -> Result<()> {
        use crate::writer::{CohortVcfWriter, HeaderMetadata, OutputIndexFormat};

        let dir = tempdir()?;
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(200_000),
        }];
        let sample_names = vec!["S0".to_string(), "S1".to_string(), "S2".to_string()];

        // Build diverse records: phased/diploid, haploid, spanning deletion, FT, RNC, >62 ALTs
        let many_alts: CompactSlice<AlleleBytes, 2> = (0..66)
            .map(|i| AlleleBytes::from_slice(format!("A{}", "C".repeat((i % 7) + 1) + &"G".repeat(i / 7 + 1)).as_bytes()))
            .collect();
        let rec_dense = MergedSiteRecord {
            site: UnifiedSite {
                pos: 500,
                ref_allele: AlleleBytes::from_slice(b"ACGT"),
                alt_alleles: compact_slice![
                    AlleleBytes::from_slice(b"A"),
                    AlleleBytes::from_slice(b"*"),
                ],
                uncalled_alts: compact_slice![AlleleBytes::from_slice(b"T")],
                qual: 55.3,
            },
            filter: SiteFilter::LOW_QUAL,
            info_ns: 3,
            info_an: 5,
            info_ac: compact_slice![1, 1],
            info_af: compact_slice![0.2, 0.2],
            info_aq: compact_slice![45, 30],
            info_dp: 42,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls_with_mode(
                2,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(0), GenotypeAllele::allele(1)],
                        phased: true,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(45),
                        dp: Some(20),
                        min_dp: None,
                        laa: Vec::new(),
                        ad: vec![10, 10, 0],
                        vaf: vec![0.5, 0.0],
                        pl: vec![45, 0, 50, 99, 99, 99],
                        ps: Some(500),
                        rnc: [NoCallReason::None; 2],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(2), GenotypeAllele::NONE],
                        phased: false,
                        ft: Some(FilterStatus::LowQual),
                        gq: Some(30),
                        dp: Some(12),
                        min_dp: Some(10),
                        laa: Vec::new(),
                        ad: vec![0, 0, 12],
                        vaf: vec![0.0, 1.0],
                        pl: vec![80, 70, 0],
                        ps: None,
                        rnc: [NoCallReason::None; 2],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
                        phased: false,
                        ft: Some(FilterStatus::NoCall),
                        gq: Some(0),
                        dp: Some(10),
                        min_dp: Some(8),
                        laa: Vec::new(),
                        ad: Vec::new(),
                        vaf: Vec::new(),
                        pl: Vec::new(),
                        ps: None,
                        rnc: [NoCallReason::LowDepth, NoCallReason::LowGq],
                    },
                ],
                false,
            ),
        };

        let rec_66_alts = MergedSiteRecord {
            site: UnifiedSite {
                pos: 900,
                ref_allele: AlleleBytes::from_slice(b"A"),
                alt_alleles: many_alts,
                uncalled_alts: CompactSlice::new(),
                qual: 90.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 3,
            info_an: 6,
            info_ac: {
                let mut ac = vec![0; 66];
                ac[64] = 1;
                ac.into()
            },
            info_af: {
                let mut af = vec![0.0; 66];
                af[64] = 1.0 / 6.0;
                af.into()
            },
            info_aq: CompactSlice::from_elem(60, 66),
            info_dp: 60,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls_with_mode(
                66,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(0), GenotypeAllele::allele(65)],
                        phased: false,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(60),
                        dp: Some(20),
                        min_dp: None,
                        laa: vec![65],
                        ad: vec![10, 10],
                        vaf: vec![0.5],
                        pl: vec![60, 0, 80],
                        ps: None,
                        rnc: [NoCallReason::None; 2],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(0), GenotypeAllele::allele(0)],
                        phased: false,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(50),
                        dp: Some(20),
                        min_dp: Some(18),
                        laa: Vec::new(),
                        ad: Vec::new(),
                        vaf: Vec::new(),
                        pl: vec![0, 50, 500],
                        ps: None,
                        rnc: [NoCallReason::None; 2],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
                        phased: false,
                        ft: Some(FilterStatus::NoCall),
                        gq: Some(0),
                        dp: Some(20),
                        min_dp: None,
                        laa: Vec::new(),
                        ad: Vec::new(),
                        vaf: Vec::new(),
                        pl: Vec::new(),
                        ps: None,
                        rnc: [NoCallReason::MissingData, NoCallReason::MissingData],
                    },
                ],
                true,
            ),
        };

        for (tag, rec) in [("dense", rec_dense), ("local_66", rec_66_alts)] {
            let bcf_path = dir.path().join(format!("{tag}.bcf"));
            let meta = HeaderMetadata {
                extra_header_lines: Vec::new(),
                extra_info: Default::default(),
                emit_rnc: true,
                local_alleles: rec.samples.local_alleles,
            };
            let mut w = CohortVcfWriter::create_with_metadata(
                &bcf_path,
                &contigs,
                &sample_names,
                OutputIndexFormat::Csi,
                4,
                &meta,
            )?;
            let dict = crate::writer::BcfStringMap::new_with_local_alleles(
                Default::default(),
                true,
                rec.samples.local_alleles,
            );
            let encoded = crate::writer::encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                std::slice::from_ref(&rec),
                OutputFormat::Bcf,
                4,
                dict,
                crate::genotyper::VariantIdMode::None,
                0,
            )?;
            w.write_encoded_window("chr1", &encoded)?;
            w.finish_with_index()?;

            let ds = BasePvcfDataset::load(&bcf_path)?;
            let region = MacroRegion {
                contig_id: 0,
                contig_name: "chr1".to_string(),
                start: 1,
                end: 100_000,
                window_size: 100_000,
                target_intervals: None,
            };
            let direct = read_pvcf_macro_region(&ds, &region)?;
            assert_eq!(direct.window_records[0].len(), 1);
            let direct_rec = &direct.window_records[0][0];

            // Compare against RecordBuf path
            let f = File::open(&bcf_path)?;
            let mut bcf_reader = bcf::io::Reader::new(f);
            let hdr = ds.bcf_header.as_deref().unwrap();
            let _ = read_bcf_header_vcf45_compat(&mut bcf_reader)?;
            let mut raw = bcf::Record::default();
            assert!(bcf_reader.read_record(&mut raw)? > 0);
            let rb = RecordBuf::try_from_variant_record(hdr, &raw)?;
            let via_buf = bcf_record_buf_to_merged(&rb, 3)?;

            assert_eq!(direct_rec.site, via_buf.site, "{tag} site");
            assert_eq!(direct_rec.filter, via_buf.filter, "{tag} filter");
            assert_eq!(direct_rec.info_ns, via_buf.info_ns, "{tag} ns");
            assert_eq!(direct_rec.info_an, via_buf.info_an, "{tag} an");
            assert_eq!(direct_rec.info_ac, via_buf.info_ac, "{tag} ac");
            assert_eq!(direct_rec.info_af, via_buf.info_af, "{tag} af");
            assert_eq!(direct_rec.info_aq, via_buf.info_aq, "{tag} aq");
            assert_eq!(direct_rec.info_dp, via_buf.info_dp, "{tag} dp");
            for s in 0..3 {
                assert_eq!(direct_rec.samples.get(s), via_buf.samples.get(s), "{tag} sample {s}");
            }
        }
        Ok(())
    }

    #[test]
    fn test_bcf_decode_maps_sparse_filter_idx_fallback() {
        let hdr_text = concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=100000,IDX=0>\n",
            "##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>\n",
            "##FILTER=<ID=LowQual,Description=\"Low quality\",IDX=25>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        let mut parser = noodles::vcf::header::Parser::default();
        let mut string_maps = noodles::vcf::header::StringMaps::default();
        for line in hdr_text.lines() {
            let entry = parser.parse_partial(line.as_bytes()).unwrap();
            string_maps.insert_entry(&entry).unwrap();
        }
        let mut header = parser.finish().unwrap();
        *header.string_maps_mut() = string_maps;
        let maps = BcfDecodeMaps::from_header(&header);
        assert_eq!(maps.filter_by_id.first().copied(), Some(SiteFilter::PASS));
        assert_eq!(
            maps.filter_by_id.get(25).copied(),
            Some(SiteFilter::LOW_QUAL),
            "FILTER beyond IDX gap must not silently decode as PASS"
        );
    }

    #[test]
    fn test_pvcf_multibase_missing_refblock_does_not_poison_neighbor_homref() -> Result<()> {
        use crate::{MergeConfig, PloidyConfig, run_merge_pipeline};
        use noodles::bgzf;
        use std::io::Read as _;

        // Covers three regression cases in Strategy 3 (`--pVCF` without base gVCFs):
        // 1. Downstream poisoning: `1000` (`REF=CT`, `S1=./.`) overlapping `1001` (`REF=T`, `S1=0/0`).
        // 2. Upstream poisoning: `2000` (`REF=TCTTCTTC`, `S1=0/0`) overlapped by `2006` (`REF=TCTTCTTCT`, `S1=./.`).
        // 3. Exact-site preservation: `1000` and `2006` stay `./.` (with DP/FT intact) even when
        //    `S3` makes the interval dirty or expands `REF` at `1000`, and a spanning `./.` from
        //    before `win_start` does not poison a site at `win_start`.
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");
        let s3_path = dir.path().join("S3.g.vcf.gz");

        // S3 adds a longer deletion at 1000 (expanding REF `CT` -> `CTG`), a new ALT at 1001,
        // a new ALT at 2000, and a 3-bp deletion at 3000 spanning a 1-bp `./.` site at 3001.
        let s1_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1000\t.\tC\t<*>\t0\tLowQual\tEND=1000\tGT:GQ:DP:MIN_DP:PL\t./.:0:12:12:0,0,0
chr1\t1001\t.\tT\t<*>\t0\t.\tEND=2009\tGT:GQ:DP:MIN_DP:PL\t0/0:40:25:20:0,40,400
chr1\t2010\t.\tT\t<*>\t0\tLowQual\tEND=2020\tGT:GQ:DP:MIN_DP:PL\t./.:0:8:8:0,0,0
chr1\t2021\t.\tN\t<*>\t0\t.\tEND=3000\tGT:GQ:DP:MIN_DP:PL\t0/0:40:25:25:0,40,400
chr1\t3001\t.\tC\t<*>\t0\tLowQual\tEND=3001\tGT:GQ:DP:MIN_DP:PL\t./.:0:5:5:0,0,0
chr1\t3002\t.\tT\t<*>\t0\t.\tEND=3010\tGT:GQ:DP:MIN_DP:PL\t0/0:40:25:25:0,40,400
";
        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t1000\t.\tCT\tC,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,480,500,520,990
chr1\t1001\t.\tT\tTTA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,480,500,520,990
chr1\t1002\t.\tN\t<*>\t0\t.\tEND=1999\tGT:GQ:DP:MIN_DP:PL\t0/0:45:25:25:0,45,450
chr1\t2000\t.\tTCTTCTTC\tT,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:480,0,500,520,540,990
chr1\t2001\t.\tN\t<*>\t0\t.\tEND=2005\tGT:GQ:DP:MIN_DP:PL\t0/0:45:25:25:0,45,450
chr1\t2006\t.\tTTCTTCTTC\tT,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:480,0,500,520,540,990
chr1\t2007\t.\tN\t<*>\t0\t.\tEND=2999\tGT:GQ:DP:MIN_DP:PL\t0/0:45:25:25:0,45,450
chr1\t3000\t.\tT\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,480,500,520,990
chr1\t3001\t.\tC\tG,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,480,500,520,990
chr1\t3002\t.\tT\tA,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,480,500,520,990
chr1\t3003\t.\tN\t<*>\t0\t.\tEND=3010\tGT:GQ:DP:MIN_DP:PL\t0/0:45:25:25:0,45,450
";
        let s3_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr1\t1000\t.\tCTG\tC,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,480,500,520,990
chr1\t1001\t.\tT\tTTT,<*>\t50.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,480,500,520,990
chr1\t1002\t.\tN\t<*>\t0\t.\tEND=1999\tGT:GQ:DP:MIN_DP:PL\t0/0:45:25:25:0,45,450
chr1\t2000\t.\tTCTTCTTC\tTCTT,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:480,0,500,520,540,990
chr1\t2001\t.\tN\t<*>\t0\t.\tEND=2999\tGT:GQ:DP:MIN_DP:PL\t0/0:45:25:25:0,45,450
chr1\t3000\t.\tTCT\tT,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15,0:0.5,0:480,0,500,520,540,990
chr1\t3001\t.\tN\t<*>\t0\t.\tEND=3010\tGT:GQ:DP:MIN_DP:PL\t0/0:45:25:25:0,45,450
";
        write_indexed_gvcf_from_str(&s1_path, s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;
        write_indexed_gvcf_from_str(&s3_path, s3_vcf)?;

        for local_alleles in [false, true] {
            let tag = if local_alleles { "v45" } else { "v42" };
            let make_cfg = |gvcfs: Vec<std::path::PathBuf>, out: std::path::PathBuf, base: Option<std::path::PathBuf>| {
                MergeConfig {
                    input_gvcfs: gvcfs,
                    output_vcf: out,
                    base_pvcf: base,
                    index_format: OutputIndexFormat::Tbi,
                    target_regions: None,
                    ploidy_config: PloidyConfig::new(),
                    filter_config: FilterConfig {
                        local_alleles,
                        ..FilterConfig::default()
                    },
                    macro_region_size: 100_000_000,
                    window_size: 100_000,
                    memory_budget_bytes: None,
                    verbose: false,
                    io_config: crate::IoConfig::default(),
                    ..MergeConfig::default()
                }
            };

            let batch_out = dir.path().join(format!("batch_{tag}.vcf.gz"));
            let base_out = dir.path().join(format!("base_{tag}.vcf.gz"));
            let inc_out = dir.path().join(format!("inc_{tag}.vcf.gz"));
            run_merge_pipeline(&make_cfg(vec![s1_path.clone(), s2_path.clone(), s3_path.clone()], batch_out.clone(), None))?;
            run_merge_pipeline(&make_cfg(vec![s1_path.clone(), s2_path.clone()], base_out.clone(), None))?;
            run_merge_pipeline(&make_cfg(vec![s3_path.clone()], inc_out.clone(), Some(base_out)))?;

            type S1CallSummary = (String, String, Option<String>, Option<String>);
            let read_s1 = |path: &Path| -> Result<Vec<S1CallSummary>> {
                let mut text = String::new();
                bgzf::io::Reader::new(File::open(path)?).read_to_string(&mut text)?;
                Ok(text
                    .lines()
                    .filter(|l| !l.starts_with('#'))
                    .map(|l| {
                        let f: Vec<&str> = l.split('\t').collect();
                        let fmt_keys: Vec<&str> = f[8].split(':').collect();
                        let vals: Vec<&str> = f[9].split(':').collect();
                        let get_field = |key: &str| {
                            fmt_keys
                                .iter()
                                .position(|&k| k == key)
                                .and_then(|i| vals.get(i))
                                .map(|v| (*v).to_string())
                        };
                        (f[1].to_string(), vals[0].to_string(), get_field("DP"), get_field("FT"))
                    })
                    .collect())
            };

            let batch_s1 = read_s1(&batch_out)?;
            let inc_s1 = read_s1(&inc_out)?;
            assert_eq!(inc_s1, batch_s1, "local_alleles={local_alleles}: incremental S1 must match batch");
            assert_eq!(inc_s1[0], ("1000".into(), "./.".into(), Some("12".into()), Some("LowQual".into())));
            assert_eq!(inc_s1[1].0, "1001");
            assert_eq!(inc_s1[1].1, "0/0");
            assert_eq!(inc_s1[2].0, "2000");
            assert_eq!(inc_s1[2].1, "0/0");
            assert_eq!(inc_s1[3].0, "2006");
            assert_eq!(inc_s1[3].1, "./.");
            // 1-bp `./.` at 3001 retains DP=5 & FT=LowQual when spanned by S3's 3-bp del at 3000.
            assert_eq!(inc_s1[4], ("3000".into(), "./.".into(), Some("5".into()), Some("LowQual".into())));
        }

        // Helper for concise single-sample base-pVCF records in unit checks below.
        let make_site = |pos: u32, ref_b: &[u8], alt_b: &[u8], call: SampleGenotypeCall| {
            let mut samples = SampleColumns::with_capacity(1, 1);
            samples.push_ref(&call);
            MergedSiteRecord {
                site: UnifiedSite {
                    pos,
                    ref_allele: AlleleBytes::from_slice(ref_b),
                    alt_alleles: compact_slice![AlleleBytes::from_slice(alt_b)],
                    uncalled_alts: compact_slice![],
                    qual: 40.0,
                },
                filter: SiteFilter::PASS,
                info_ns: 0,
                info_an: 0,
                info_ac: compact_slice![0],
                info_af: compact_slice![0.0],
                info_aq: compact_slice![0],
                info_dp: u32::from(call.dp.unwrap_or(0)),
                rich_info: RichInfoFields::default(),
                samples,
            }
        };

        // Unit check: a spanning `./.` record starting before `win_start` must be skipped so
        // clamping never turns it into a missing block at `win_start`.
        let span_rec = make_site(
            995,
            b"AAAAAAAAAA", // 995..=1004 crosses win_start=1000
            b"A",
            SampleGenotypeCall {
                gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
                ft: Some(FilterStatus::LowQual),
                gq: Some(0),
                dp: Some(12),
                min_dp: Some(12),
                pl: vec![0, 0, 0],
                ..SampleGenotypeCall::default()
            },
        );
        let buf = synthesize_existing_sample_window_buffer(&[], &[span_rec], 0, 1000, 2000);
        assert!(buf.ref_blocks.is_empty());
        assert!(buf.variants.is_empty());

        // Unit check: multi-base `./.` with AD/LAD (`buf.variants`) also must not poison an
        // overlapping downstream `0/0` site via `variant_to_ref_block`.
        let ad_miss_rec = make_site(
            4000,
            b"CT",
            b"C",
            SampleGenotypeCall {
                gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
                ft: Some(FilterStatus::NoCall),
                gq: Some(0),
                dp: Some(9),
                ad: vec![6, 3],
                vaf: vec![0.33],
                pl: vec![0, 0, 0],
                ..SampleGenotypeCall::default()
            },
        );
        let dn_homref_rec = make_site(
            4001,
            b"T",
            b"G",
            SampleGenotypeCall {
                gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                ft: Some(FilterStatus::Pass),
                gq: Some(27),
                dp: Some(9),
                min_dp: Some(9),
                pl: vec![0, 27, 270],
                ..SampleGenotypeCall::default()
            },
        );
        let synth = synthesize_existing_sample_window_buffer(
            &[ad_miss_rec, dn_homref_rec],
            &[],
            0,
            3900,
            4100,
        );
        let agg = crate::pl::aggregate_ref_blocks_with_variants_scoped(
            &synth.ref_blocks,
            &synth.variants,
            0,
            4001,
            4001,
            synth.is_pvcf_synthesized,
        )
        .expect("downstream 4001 must resolve to 0/0");
        assert!(!agg.is_missing(), "multi-base ./. with AD at 4000 must not poison 0/0 at 4001");
        assert_eq!(agg.gq, 27);

        Ok(())
    }

    #[test]
    fn test_pvcf_preserves_phased_spanning_deletion_ps_under_unphased_compound_het() -> Result<()> {
        use crate::{MergeConfig, PloidyConfig, run_merge_pipeline};
        use noodles::bgzf;
        use std::io::Read as _;

        // Mirrors real PacBio Revio locus (HG02056 chr20:2077587/2077608/2077610):
        // - S1 has an unphased deletion at 1000..=1015 (`0/1`) overlapping a phased deletion
        //   at 1010..=1025 (`1|0`, `PS=900`).
        // - In the base pVCF, 1010 becomes an unphased compound het (`1/*` without PS), while
        //   downstream site 1012 inherits `*|0` with `PS=900` from S1's phased deletion at 1010.
        // - When S3 adds a new ALT at 1012 (making the interval dirty in `--pVCF` Strategy 3),
        //   S1 at 1012 must preserve `*|0` and `PS=900` (and must not double-inject `*/*`).
        let dir = tempdir()?;
        let s1_path = dir.path().join("S1.g.vcf.gz");
        let s2_path = dir.path().join("S2.g.vcf.gz");
        let s3_path = dir.path().join("S3.g.vcf.gz");

        let ref16 = "CATATATATATATATA"; // 1000..=1015
        let ref16_b = "ATATATATATATATAT"; // 1010..=1025
        let s1_vcf = format!(
            "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t900\t.\tN\t<*>\t0\t.\tEND=999\tGT:GQ:DP:MIN_DP:PL\t0/0:50:25:25:0,50,500
chr1\t1000\t.\t{ref16}\tC,<*>\t60.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:24:12,12,0:0.5,0:400,0,420,450,470,990
chr1\t1001\t.\tN\t<*>\t0\t.\tEND=1009\tGT:GQ:DP:MIN_DP:PL\t0/0:45:20:20:0,45,450
chr1\t1010\t.\t{ref16_b}\tA,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t1|0:35:16:8,8,0:0.5,0:350,0,380,400,420,990:900
chr1\t1011\t.\tN\t<*>\t0\t.\tEND=1050\tGT:GQ:DP:MIN_DP:PL\t0/0:45:20:20:0,45,450
"
        );
        let s2_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2
chr1\t900\t.\tN\t<*>\t0\t.\tEND=1011\tGT:GQ:DP:MIN_DP:PL\t0/0:50:25:25:0,50,500
chr1\t1012\t.\tA\tG,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:28:14,14,0:0.5,0:450,0,480,500,520,990
chr1\t1013\t.\tN\t<*>\t0\t.\tEND=1050\tGT:GQ:DP:MIN_DP:PL\t0/0:50:25:25:0,50,500
";
        let s3_vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3
chr1\t900\t.\tN\t<*>\t0\t.\tEND=1011\tGT:GQ:DP:MIN_DP:PL\t0/0:50:25:25:0,50,500
chr1\t1012\t.\tA\tT,<*>\t55.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:28:14,14,0:0.5,0:450,0,480,500,520,990
chr1\t1013\t.\tN\t<*>\t0\t.\tEND=1050\tGT:GQ:DP:MIN_DP:PL\t0/0:50:25:25:0,50,500
";
        write_indexed_gvcf_from_str(&s1_path, &s1_vcf)?;
        write_indexed_gvcf_from_str(&s2_path, s2_vcf)?;
        write_indexed_gvcf_from_str(&s3_path, s3_vcf)?;

        for local_alleles in [false, true] {
            let tag = if local_alleles { "v45" } else { "v42" };
            let make_cfg = |gvcfs: Vec<std::path::PathBuf>, out: std::path::PathBuf, base: Option<std::path::PathBuf>| {
                MergeConfig {
                    input_gvcfs: gvcfs,
                    output_vcf: out,
                    base_pvcf: base,
                    index_format: OutputIndexFormat::Tbi,
                    target_regions: None,
                    ploidy_config: PloidyConfig::new(),
                    filter_config: FilterConfig {
                        local_alleles,
                        ..FilterConfig::default()
                    },
                    macro_region_size: 100_000_000,
                    window_size: 100_000,
                    memory_budget_bytes: None,
                    verbose: false,
                    io_config: crate::IoConfig::default(),
                    ..MergeConfig::default()
                }
            };

            let batch_out = dir.path().join(format!("batch_{tag}.vcf.gz"));
            let base_out = dir.path().join(format!("base_{tag}.vcf.gz"));
            let inc_out = dir.path().join(format!("inc_{tag}.vcf.gz"));
            run_merge_pipeline(&make_cfg(vec![s1_path.clone(), s2_path.clone(), s3_path.clone()], batch_out.clone(), None))?;
            run_merge_pipeline(&make_cfg(vec![s1_path.clone(), s2_path.clone()], base_out.clone(), None))?;
            run_merge_pipeline(&make_cfg(vec![s3_path.clone()], inc_out.clone(), Some(base_out)))?;

            type S1SiteSummary = (String, String, Option<String>, Option<String>, Option<String>);
            let read_s1_site = |path: &Path, target_pos: &str| -> Result<S1SiteSummary> {
                let mut text = String::new();
                bgzf::io::Reader::new(File::open(path)?).read_to_string(&mut text)?;
                for line in text.lines().filter(|l| !l.starts_with('#')) {
                    let f: Vec<&str> = line.split('\t').collect();
                    if f[1] == target_pos {
                        let fmt_keys: Vec<&str> = f[8].split(':').collect();
                        let vals: Vec<&str> = f[9].split(':').collect();
                        let get_field = |key: &str| {
                            fmt_keys
                                .iter()
                                .position(|&k| k == key)
                                .and_then(|i| vals.get(i))
                                .map(|v| (*v).to_string())
                        };
                        return Ok((
                            f[4].to_string(),
                            vals[0].to_string(),
                            get_field("PS"),
                            get_field("GQ"),
                            get_field("DP"),
                        ));
                    }
                }
                anyhow::bail!("site {target_pos} missing in {}", path.display())
            };

            let batch_1012 = read_s1_site(&batch_out, "1012")?;
            let inc_1012 = read_s1_site(&inc_out, "1012")?;
            assert_eq!(inc_1012.0, "G,T,*", "local_alleles={local_alleles}: ALT must be G,T,*");
            assert_eq!(inc_1012.1, "3|0", "local_alleles={local_alleles}: S1 GT must stay phased *|0");
            assert_eq!(inc_1012.2.as_deref(), Some("900"), "local_alleles={local_alleles}: S1 PS must stay 900");
            assert_eq!(inc_1012, batch_1012, "local_alleles={local_alleles}: incremental site 1012 must match batch");
        }

        // Unit check: a kept multi-base `*`-only record is compacted to 1-bp (`end_pos == pos`)
        // so it cannot fabricate `0|0` over downstream gaps, and one starting before `win_start`
        // is skipped.
        let mut star_cols = SampleColumns::with_capacity(1, 2);
        star_cols.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::allele(2), GenotypeAllele::REF],
            phased: true,
            ft: Some(FilterStatus::Pass),
            gq: Some(35),
            dp: Some(16),
            min_dp: None,
            laa: vec![],
            ad: vec![8, 0, 8],
            vaf: vec![0.0, 0.5],
            pl: vec![350, 400, 990, 0, 420, 380],
            ps: Some(900),
            rnc: [NoCallReason::None; 2],
        });
        let mk_star_rec = |pos: u32| MergedSiteRecord {
            site: UnifiedSite {
                pos,
                ref_allele: compact_slice![b'A', b'T', b'G', b'C', b'G'],
                alt_alleles: compact_slice![compact_slice![b'A'], compact_slice![b'*']],
                uncalled_alts: compact_slice![],
                qual: 50.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: compact_slice![0, 1],
            info_af: compact_slice![0.0, 0.5],
            info_aq: compact_slice![0, 350],
            info_dp: 16,
            rich_info: RichInfoFields::default(),
            samples: star_cols.clone(),
        };
        let buf_in = synthesize_existing_sample_window_buffer(&[mk_star_rec(1012)], &[], 0, 1000, 2000);
        assert_eq!(buf_in.variants.len(), 1);
        assert_eq!(buf_in.variants.at(0).end_pos(), 1012, "kept *-only record must be 1-bp");
        assert_eq!(buf_in.variants.at(0).gt, [GenotypeAllele::allele(1), GenotypeAllele::REF]);
        assert_eq!(buf_in.variants.at(0).ps(), Some(900));
        assert_eq!(buf_in.variants.at(0).ad(), &[8, 8]);
        assert_eq!(buf_in.variants.at(0).vaf(), &[0.5]);
        assert_eq!(buf_in.variants.at(0).pl().len(), 6);
        assert_eq!(&buf_in.variants.at(0).pl()[..3], &[350, 0, 380]);
        assert!(
            crate::pl::aggregate_ref_blocks_with_variants(&buf_in.ref_blocks, &buf_in.variants, 1014, 1014).is_none(),
            "compacted *-only record at 1012 must not fabricate 0|0 at downstream gap 1014"
        );
        // Haploid `*`-only compaction remaps GT/AD/VAF/PL to single `*` ALT.
        let mut hap_cols = SampleColumns::with_capacity(1, 2);
        hap_cols.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::allele(2), GenotypeAllele::NONE],
            ft: Some(FilterStatus::Pass),
            gq: Some(35),
            dp: Some(16),
            ad: vec![0, 0, 16],
            vaf: vec![0.0, 1.0],
            pl: vec![350, 400, 0],
            ..SampleGenotypeCall::default()
        });
        let hap_rec = MergedSiteRecord { samples: hap_cols, ..mk_star_rec(1012) };
        let buf_hap = synthesize_existing_sample_window_buffer(&[hap_rec], &[], 0, 1000, 2000);
        assert_eq!(buf_hap.variants.len(), 1);
        assert_eq!(buf_hap.variants.at(0).gt, [GenotypeAllele::allele(1), GenotypeAllele::NONE]);
        assert_eq!(buf_hap.variants.at(0).ad(), &[0, 16]);
        assert_eq!(buf_hap.variants.at(0).vaf(), &[1.0]);
        assert_eq!(buf_hap.variants.at(0).pl().len(), 3);
        assert_eq!(&buf_hap.variants.at(0).pl()[..2], &[350, 0]);

        let buf_pre = synthesize_existing_sample_window_buffer(&[], &[mk_star_rec(998)], 0, 1000, 2000);
        assert!(buf_pre.variants.is_empty(), "*-only record before win_start must be skipped");

        // Partial-missing `*`-only or upstream deletion calls must not be skipped.
        let mk_del_rec = |gt: [GenotypeAllele; 2], phased: bool, ps: Option<u32>| {
            let mut cols = SampleColumns::with_capacity(1, 1);
            cols.push_ref(&SampleGenotypeCall {
                gt,
                phased,
                ps,
                ft: Some(FilterStatus::Pass),
                gq: Some(40),
                dp: Some(20),
                ..SampleGenotypeCall::default()
            });
            MergedSiteRecord {
                site: UnifiedSite {
                    pos: 1010,
                    ref_allele: compact_slice![b'A', b'T', b'G', b'C', b'G'],
                    alt_alleles: compact_slice![compact_slice![b'A']],
                    uncalled_alts: compact_slice![],
                    qual: 50.0,
                },
                filter: SiteFilter::PASS,
                info_ns: 1,
                info_an: 2,
                info_ac: compact_slice![1],
                info_af: compact_slice![0.5],
                info_aq: compact_slice![400],
                info_dp: 20,
                rich_info: RichInfoFields::default(),
                samples: cols,
            }
        };
        let mut pmiss_cols = SampleColumns::with_capacity(1, 2);
        pmiss_cols.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::MISSING, GenotypeAllele::allele(2)],
            phased: true,
            ps: Some(900),
            ft: Some(FilterStatus::Pass),
            gq: Some(35),
            dp: Some(16),
            ..SampleGenotypeCall::default()
        });
        let pmiss_star = MergedSiteRecord { samples: pmiss_cols, ..mk_star_rec(1012) };
        let up_phased = mk_del_rec([GenotypeAllele::REF, GenotypeAllele::allele(1)], true, Some(900));
        let buf_pmiss = synthesize_existing_sample_window_buffer(&[up_phased, pmiss_star], &[], 0, 1000, 2000);
        assert_eq!(buf_pmiss.variants.len(), 2, "phased .|* under 0|1 upstream del must be kept");
        assert_eq!(buf_pmiss.variants.at(1).gt, [GenotypeAllele::MISSING, GenotypeAllele::allele(1)]);

        let mut unphased_cols = SampleColumns::with_capacity(1, 2);
        unphased_cols.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(2)],
            phased: false,
            ft: Some(FilterStatus::Pass),
            gq: Some(35),
            dp: Some(16),
            ..SampleGenotypeCall::default()
        });
        let unphased_star = MergedSiteRecord { samples: unphased_cols, ..mk_star_rec(1012) };
        let up_pmiss = mk_del_rec([GenotypeAllele::MISSING, GenotypeAllele::allele(1)], false, None);
        let buf_up_pmiss = synthesize_existing_sample_window_buffer(&[up_pmiss, unphased_star], &[], 0, 1000, 2000);
        assert_eq!(buf_up_pmiss.variants.len(), 2, "0/* under ./1 upstream del must be kept");

        Ok(())
    }
}
