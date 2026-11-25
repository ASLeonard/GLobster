use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, anyhow, bail};
use noodles::bcf;
use noodles::bgzf;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::vcf::variant::RecordBuf;
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record_buf::info::field::{
    Value as InfoValue, value::Array as InfoArray,
};
use noodles::vcf::variant::record_buf::samples::sample::value::{
    Array as SampleArray, Value as SampleValue,
};
use smallvec::SmallVec;

use crate::genotyper::{
    FilterConfig, FormatAggregator, MergedSiteRecord, NoCallReason, RichInfoAccum, RichInfoFields,
    SampleColumns, SampleGenotypeCall, SiteFilter, advance_sample_cursors, apply_sample_masking,
    compute_sample_allele_aq, finalize_merged_site, genotype_sample_with_cursors,
    record_site_evidence, resolve_effective_ploidy,
};
use crate::index::{
    ContigInfo, LoadedIndex, MacroRegion, SampleCallerProvenance, TargetInterval, TargetRegions,
    coalesce_chunks, overlaps_sorted_intervals, parse_caller_provenance_line,
    parse_contig_header_line,
};
use crate::parser::{
    parse_ad_slice, parse_f32_fast, parse_filter_status, parse_gt, parse_pl_slice,
    parse_u8_clamped, parse_u16_clamped, parse_u32_fast, parse_vaf_slice,
};
use crate::pl::allele_matches_padded;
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

/// Loaded metadata and index for an existing population VCF/BCF (`--pVCF`).
#[derive(Debug, Clone)]
pub struct BasePvcfDataset {
    pub path: PathBuf,
    pub format: OutputFormat,
    pub index: LoadedIndex,
    pub sample_names: Vec<String>,
    pub contigs: Vec<ContigInfo>,
    pub sample_provenance: Vec<SampleCallerProvenance>,
}

impl BasePvcfDataset {
    /// Opens an indexed population VCF/BCF (`.vcf.gz`, `.bgz`, or `.bcf`), loads its
    /// `.tbi`/`.csi` index into memory, and extracts its contigs, sample names, and provenance.
    pub fn load(path: &Path) -> Result<Self> {
        let format = OutputFormat::from_path(path);
        if !format.is_bgzf_compressed() {
            bail!(
                "--pvcf requires a BGZF-compressed and indexed population VCF/BCF (.vcf.gz, .bgz, or .bcf), got {}",
                path.display()
            );
        }

        let index = LoadedIndex::load_for_vcf(path).with_context(|| {
            format!(
                "missing required .tbi or .csi index for --pvcf {}",
                path.display()
            )
        })?;

        let (sample_names, contigs, sample_provenance) = match format {
            OutputFormat::VcfBgzf => inspect_pvcf_bgzf_header(path, &index)?,
            OutputFormat::Bcf => inspect_pvcf_bcf_header(path, &index)?,
            OutputFormat::VcfText => unreachable!(),
        };

        if sample_names.is_empty() {
            bail!(
                "--pvcf {} contains no sample columns in header",
                path.display()
            );
        }

        Ok(Self {
            path: path.to_path_buf(),
            format,
            index,
            sample_names,
            contigs,
            sample_provenance,
        })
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
    sample_profile_ids: std::collections::HashMap<String, String>,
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
            let mut entries = Vec::new();
            for (k, v) in parse_structured_header_fields(inner) {
                match k.as_str() {
                    "ID" => id = Some(v),
                    "Count" => {}
                    "Caller" if v == "unknown" => {}
                    _ => entries.push((k, v)),
                }
            }
            if let Some(pid) = id {
                self.profiles.insert(pid, SampleCallerProvenance { entries });
            }
        } else if let Some(inner) = line
            .strip_prefix("##SAMPLE=<")
            .and_then(|s| s.strip_suffix('>'))
        {
            let mut id: Option<String> = None;
            let mut profile_id: Option<String> = None;
            for (k, v) in parse_structured_header_fields(inner) {
                match k.as_str() {
                    "ID" => id = Some(v),
                    "InputProfile" => profile_id = Some(v),
                    _ => {}
                }
            }
            if let (Some(sid), Some(pid)) = (id, profile_id) {
                self.sample_profile_ids.insert(sid, pid);
            }
        }
    }

    fn into_sample_provenance(self, sample_names: &[String]) -> Vec<SampleCallerProvenance> {
        if !self.profiles.is_empty() || !self.sample_profile_ids.is_empty() {
            sample_names
                .iter()
                .map(|name| {
                    self.sample_profile_ids
                        .get(name)
                        .and_then(|pid| self.profiles.get(pid))
                        .cloned()
                        .unwrap_or_default()
                })
                .collect()
        } else {
            let shared = SampleCallerProvenance {
                entries: self.top_level_entries,
            };
            vec![shared; sample_names.len()]
        }
    }
}

fn inspect_pvcf_bgzf_header(
    path: &Path,
    index: &LoadedIndex,
) -> Result<(Vec<String>, Vec<ContigInfo>, Vec<SampleCallerProvenance>)> {
    let file =
        File::open(path).with_context(|| format!("failed to open --pvcf {}", path.display()))?;
    let mut reader = bgzf::io::Reader::new(BufReader::new(file));
    let mut line_buf = String::new();
    let mut raw_contigs: Vec<(String, Option<u32>)> = Vec::new();
    let mut seen_contigs = std::collections::HashSet::new();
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

    for idx_contig in index.reference_sequence_names() {
        if seen_contigs.insert(idx_contig.clone()) {
            raw_contigs.push((idx_contig, None));
        }
    }

    let contigs = raw_contigs
        .into_iter()
        .enumerate()
        .map(|(i, (name, length))| ContigInfo {
            id: i as u16,
            name,
            length,
        })
        .collect();

    let samples = sample_names
        .ok_or_else(|| anyhow!("missing #CHROM header line in --pvcf {}", path.display()))?;
    let sample_provenance = prov_collector.into_sample_provenance(&samples);
    Ok((samples, contigs, sample_provenance))
}

fn inspect_pvcf_bcf_header(
    path: &Path,
    index: &LoadedIndex,
) -> Result<(Vec<String>, Vec<ContigInfo>, Vec<SampleCallerProvenance>)> {
    let file =
        File::open(path).with_context(|| format!("failed to open --pvcf {}", path.display()))?;
    let mut reader = bcf::io::Reader::new(file);
    let header = reader
        .read_header()
        .with_context(|| format!("failed to read BCF header from --pvcf {}", path.display()))?;

    let sample_names: Vec<String> = header.sample_names().iter().cloned().collect();
    let mut header_bytes = Vec::new();
    {
        let mut hdr_writer = noodles::vcf::io::Writer::new(&mut header_bytes);
        hdr_writer.write_header(&header).with_context(|| {
            format!("failed to serialize BCF header from --pvcf {}", path.display())
        })?;
    }
    let mut prov_collector = PvcfHeaderProvenanceCollector::default();
    for line in String::from_utf8_lossy(&header_bytes).lines() {
        prov_collector.feed_line(line);
    }
    let sample_provenance = prov_collector.into_sample_provenance(&sample_names);

    let mut raw_contigs: Vec<(String, Option<u32>)> = Vec::new();
    let mut seen_contigs = std::collections::HashSet::new();

    for (name, contig_map) in header.contigs() {
        let len = contig_map.length().and_then(|l| u32::try_from(l).ok());
        if seen_contigs.insert(name.clone()) {
            raw_contigs.push((name.clone(), len));
        }
    }
    for idx_contig in index.reference_sequence_names() {
        if seen_contigs.insert(idx_contig.clone()) {
            raw_contigs.push((idx_contig, None));
        }
    }

    let contigs = raw_contigs
        .into_iter()
        .enumerate()
        .map(|(i, (name, length))| ContigInfo {
            id: i as u16,
            name,
            length,
        })
        .collect();

    Ok((sample_names, contigs, sample_provenance))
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
            for w_idx in first_span_w..=last_span_w.min(num_windows - 1) {
                self.spanning_records[w_idx].push(rec.clone());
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
        OutputFormat::VcfText => {
            bail!("uncompressed VCF is not supported as --pvcf");
        }
    }

    Ok(data)
}

fn read_pvcf_bgzf_chunks(
    pvcf: &BasePvcfDataset,
    region: &MacroRegion,
    chunks: &[Chunk],
    effective_end: u32,
    out: &mut PvcfMacroRegionData,
) -> Result<()> {
    let file = File::open(&pvcf.path)
        .with_context(|| format!("failed to open --pvcf {}", pvcf.path.display()))?;
    let mut reader = bgzf::io::Reader::new(BufReader::new(file));
    let mut line_buf: Vec<u8> = Vec::with_capacity(4096);
    let mut highest_vpos: Option<bgzf::VirtualPosition> = None;
    let expected_samples = pvcf.sample_names.len();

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

            let rec = parse_pvcf_line(line_slice, expected_samples)?;
            if rec.site.pos > effective_end {
                break;
            }
            if rec.site.end_pos() < region.start {
                continue;
            }
            out.push_record(region, rec);
        }

        highest_vpos = Some(reader.virtual_position());
    }

    Ok(())
}

fn read_pvcf_bcf_chunks(
    pvcf: &BasePvcfDataset,
    region: &MacroRegion,
    chunks: &[Chunk],
    effective_end: u32,
    out: &mut PvcfMacroRegionData,
) -> Result<()> {
    let file = File::open(&pvcf.path)
        .with_context(|| format!("failed to open --pvcf {}", pvcf.path.display()))?;
    let mut reader = bcf::io::Reader::new(file);
    let header = reader.read_header().with_context(|| {
        format!(
            "failed reading BCF header from --pvcf {}",
            pvcf.path.display()
        )
    })?;
    let expected_samples = pvcf.sample_names.len();
    let mut raw_rec = bcf::Record::default();
    let mut highest_vpos: Option<bgzf::VirtualPosition> = None;

    for chunk in chunks {
        if let Some(prev_vpos) = highest_vpos {
            if prev_vpos >= chunk.end() {
                continue;
            }
            if chunk.start() > prev_vpos {
                reader.get_mut().seek(chunk.start())?;
            }
        } else {
            reader.get_mut().seek(chunk.start())?;
        }

        while reader.get_ref().virtual_position() < chunk.end() {
            let bytes_read = reader.read_record(&mut raw_rec)?;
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

            let rec_buf = RecordBuf::try_from_variant_record(&header, &raw_rec)?;
            let merged = bcf_record_buf_to_merged(&rec_buf, expected_samples)?;
            if merged.site.end_pos() < region.start {
                continue;
            }
            out.push_record(region, merged);
        }

        highest_vpos = Some(reader.get_ref().virtual_position());
    }

    Ok(())
}

#[inline]
fn parse_pvcf_site_filter(filter_col: &[u8]) -> SiteFilter {
    if filter_col.is_empty() || filter_col == b"." || filter_col == b"PASS" {
        return SiteFilter::PASS;
    }
    let mut out = SiteFilter::PASS;
    for token in filter_col.split(|&b| b == b';') {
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

fn parse_pvcf_sample_col(format_col: &[u8], sample_col: &[u8]) -> SampleGenotypeCall {
    let mut gt = [GenotypeAllele::MISSING, GenotypeAllele::MISSING];
    let mut phased = false;
    let mut gq: Option<u8> = None;
    let mut dp: Option<u16> = None;
    let mut min_dp: Option<u16> = None;
    let mut ad: SmallVec<[u16; 3]> = SmallVec::new();
    let mut vaf: SmallVec<[f32; 2]> = SmallVec::new();
    let mut pl: SmallVec<[u16; 6]> = SmallVec::new();
    let mut ft: Option<FilterStatus> = None;
    let mut ps: Option<u32> = None;
    let mut rnc = [NoCallReason::None; 2];

    if format_col == b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT"
        || format_col == b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS"
        || format_col == b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:RNC"
        || format_col == b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS:RNC"
    {
        let mut s_iter = sample_col.split(|&b| b == b':');
        if let Some(gt_b) = s_iter.next() {
            (gt, phased, _) = parse_gt(gt_b);
        }
        gq = s_iter.next().and_then(parse_u8_clamped);
        dp = s_iter.next().and_then(parse_u16_clamped);
        min_dp = s_iter.next().and_then(parse_u16_clamped);
        if let Some(ad_b) = s_iter.next() {
            parse_ad_slice(ad_b, &mut ad);
        }
        if let Some(vaf_b) = s_iter.next() {
            parse_vaf_slice(vaf_b, &mut vaf);
        }
        if let Some(pl_b) = s_iter.next() {
            parse_pl_slice(pl_b, &mut pl);
        }
        ft = s_iter.next().and_then(parse_sample_ft);
        if format_col == b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS" {
            ps = s_iter.next().and_then(parse_u32_fast);
        } else if format_col == b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:RNC" {
            if let Some(rnc_b) = s_iter.next() {
                rnc = parse_rnc_bytes(rnc_b);
            }
        } else if format_col == b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS:RNC" {
            ps = s_iter.next().and_then(parse_u32_fast);
            if let Some(rnc_b) = s_iter.next() {
                rnc = parse_rnc_bytes(rnc_b);
            }
        }
    } else {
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
                b"AD" => parse_ad_slice(v, &mut ad),
                b"VAF" => parse_vaf_slice(v, &mut vaf),
                b"PL" => parse_pl_slice(v, &mut pl),
                b"FT" => ft = parse_sample_ft(v),
                b"PS" => ps = parse_u32_fast(v),
                b"RNC" => rnc = parse_rnc_bytes(v),
                _ => {}
            }
        }
    }

    SampleGenotypeCall {
        gt,
        phased,
        ft,
        gq,
        dp,
        min_dp,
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
                for tok in v.split(|&b| b == b',') {
                    if !tok.is_empty() && tok != b"." {
                        uncalled_alts.push(AlleleBytes::from_slice(tok));
                    }
                }
            }
        }
    }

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
    )
}

fn bcf_record_buf_to_merged(
    rec_buf: &RecordBuf,
    expected_num_samples: usize,
) -> Result<MergedSiteRecord> {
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
        match f_name.as_str() {
            "PASS" => {}
            "RefCall" => filter.insert(SiteFilter::REF_CALL),
            "LowQual" => filter.insert(SiteFilter::LOW_QUAL),
            "LowDP" => filter.insert(SiteFilter::LOW_DP),
            "LowCallRate" => filter.insert(SiteFilter::LOW_CALL_RATE),
            "Homopolymer" => filter.insert(SiteFilter::HOMOPOLYMER),
            _ => {}
        }
    }

    let info = rec_buf.info();
    let info_dp_opt = match info.get("DP").and_then(|v| v) {
        Some(InfoValue::Integer(v)) => Some((*v).max(0) as u32),
        _ => None,
    };
    let info_ns_opt = match info.get("NS").and_then(|v| v) {
        Some(InfoValue::Integer(v)) => Some((*v).max(0) as u32),
        _ => None,
    };
    let info_an_opt = match info.get("AN").and_then(|v| v) {
        Some(InfoValue::Integer(v)) => Some((*v).max(0) as u32),
        _ => None,
    };

    let mut info_ac: SmallVec<[u32; 2]> = SmallVec::new();
    match info.get("AC").and_then(|v| v) {
        Some(InfoValue::Integer(v)) => info_ac.push((*v).max(0) as u32),
        Some(InfoValue::Array(InfoArray::Integer(vals))) => {
            for v in vals {
                info_ac.push(v.unwrap_or(0).max(0) as u32);
            }
        }
        _ => {}
    }

    let mut info_af: SmallVec<[f32; 2]> = SmallVec::new();
    match info.get("AF").and_then(|v| v) {
        Some(InfoValue::Float(v)) => info_af.push(*v),
        Some(InfoValue::Array(InfoArray::Float(vals))) => {
            for v in vals {
                info_af.push(v.unwrap_or(0.0));
            }
        }
        _ => {}
    }

    let mut info_aq: SmallVec<[u32; 2]> = SmallVec::new();
    match info.get("AQ").and_then(|v| v) {
        Some(InfoValue::Integer(v)) => info_aq.push((*v).max(0) as u32),
        Some(InfoValue::Array(InfoArray::Integer(vals))) => {
            for v in vals {
                info_aq.push(v.unwrap_or(0).max(0) as u32);
            }
        }
        _ => {}
    }

    let mut uncalled_alts: SmallVec<[AlleleBytes; 1]> = SmallVec::new();
    match info.get("UNCALLED").and_then(|v| v) {
        Some(InfoValue::String(s)) => {
            for tok in s.split(',') {
                if !tok.is_empty() && tok != "." {
                    uncalled_alts.push(AlleleBytes::from_slice(tok.as_bytes()));
                }
            }
        }
        Some(InfoValue::Array(InfoArray::String(vals))) => {
            for item in vals.iter().flatten() {
                for tok in item.split(',') {
                    if !tok.is_empty() && tok != "." {
                        uncalled_alts.push(AlleleBytes::from_slice(tok.as_bytes()));
                    }
                }
            }
        }
        _ => {}
    }

    let bcf_samples = rec_buf.samples();
    let mut samples = Vec::with_capacity(expected_num_samples);
    for sample in bcf_samples.values() {
        let mut gt = [GenotypeAllele::MISSING, GenotypeAllele::MISSING];
        let mut phased = false;
        if let Some(Some(SampleValue::Genotype(g))) = sample.get("GT") {
            let alleles = g.as_ref();
            if alleles.len() == 1 {
                gt = [
                    alleles[0]
                        .position()
                        .map_or(GenotypeAllele::MISSING, |p| GenotypeAllele::allele(p as u8)),
                    GenotypeAllele::NONE,
                ];
            } else if alleles.len() >= 2 {
                gt = [
                    alleles[0]
                        .position()
                        .map_or(GenotypeAllele::MISSING, |p| GenotypeAllele::allele(p as u8)),
                    alleles[1]
                        .position()
                        .map_or(GenotypeAllele::MISSING, |p| GenotypeAllele::allele(p as u8)),
                ];
                phased = alleles[1].phasing() == Phasing::Phased;
            }
        }

        let gq = match sample.get("GQ").and_then(|v| v) {
            Some(SampleValue::Integer(v)) if *v >= 0 => Some((*v).min(u8::MAX as i32) as u8),
            _ => None,
        };
        let dp = match sample.get("DP").and_then(|v| v) {
            Some(SampleValue::Integer(v)) if *v >= 0 => Some((*v).min(u16::MAX as i32) as u16),
            _ => None,
        };
        let min_dp = match sample.get("MIN_DP").and_then(|v| v) {
            Some(SampleValue::Integer(v)) if *v >= 0 => Some((*v).min(u16::MAX as i32) as u16),
            _ => None,
        };
        let ps = match sample.get("PS").and_then(|v| v) {
            Some(SampleValue::Integer(v)) if *v >= 0 => Some(*v as u32),
            _ => None,
        };

        let mut ad: SmallVec<[u16; 3]> = SmallVec::new();
        match sample.get("AD").and_then(|v| v) {
            Some(SampleValue::Integer(v)) if *v >= 0 => ad.push((*v).min(u16::MAX as i32) as u16),
            Some(SampleValue::Array(SampleArray::Integer(vals))) => {
                for v in vals.iter().take_while(|x| x.is_some()).flatten() {
                    ad.push((*v).max(0).min(u16::MAX as i32) as u16);
                }
            }
            _ => {}
        }

        let mut vaf: SmallVec<[f32; 2]> = SmallVec::new();
        match sample.get("VAF").and_then(|v| v) {
            Some(SampleValue::Float(v)) => vaf.push(*v),
            Some(SampleValue::Array(SampleArray::Float(vals))) => {
                for v in vals.iter().take_while(|x| x.is_some()).flatten() {
                    vaf.push(*v);
                }
            }
            _ => {}
        }

        let mut pl: SmallVec<[u16; 6]> = SmallVec::new();
        match sample.get("PL").and_then(|v| v) {
            Some(SampleValue::Integer(v)) if *v >= 0 => pl.push((*v).min(u16::MAX as i32) as u16),
            Some(SampleValue::Array(SampleArray::Integer(vals))) => {
                for v in vals.iter().take_while(|x| x.is_some()).flatten() {
                    pl.push((*v).max(0).min(u16::MAX as i32) as u16);
                }
            }
            _ => {}
        }

        let ft = match sample.get("FT").and_then(|v| v) {
            Some(SampleValue::String(s)) => parse_sample_ft(s.as_bytes()),
            Some(SampleValue::Array(SampleArray::String(vals))) => vals
                .first()
                .and_then(|o| o.as_ref())
                .and_then(|s| parse_sample_ft(s.as_bytes())),
            _ => None,
        };

        let rnc = match sample.get("RNC").and_then(|v| v) {
            Some(SampleValue::String(s)) => parse_rnc_bytes(s.as_bytes()),
            Some(SampleValue::Array(SampleArray::String(vals))) => vals
                .first()
                .and_then(|o| o.as_ref())
                .map(|s| parse_rnc_bytes(s.as_bytes()))
                .unwrap_or([NoCallReason::None; 2]),
            _ => [NoCallReason::None; 2],
        };

        samples.push(SampleGenotypeCall {
            gt,
            phased,
            ft,
            gq,
            dp,
            min_dp,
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
    )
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
            let mut has_called = false;
            for g in call.gt {
                if let Some(idx) = g.index() {
                    has_called = true;
                    derived_an += 1;
                    if idx >= 1 && (idx - 1) < derived_ac.len() {
                        derived_ac[idx - 1] += 1;
                    }
                }
            }
            if has_called {
                derived_ns += 1;
            }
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
            let s_aq = compute_sample_allele_aq(call, k);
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
        samples: SampleColumns::from_calls(k, samples),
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
    if let Some(targets) = win_targets {
        if targets.is_empty() {
            return (Vec::new(), Vec::new());
        }
    }

    let mut window_dirty: Vec<TargetInterval> = Vec::new();
    let mut macro_dirty: Vec<TargetInterval> = Vec::new();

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
                            let iv_w = TargetInterval::new(var.pos, var_end.min(win_end));
                            if win_targets
                                .is_none_or(|t| overlaps_sorted_intervals(t, iv_w.start, iv_w.end))
                            {
                                window_dirty.push(iv_w);
                                macro_dirty.push(TargetInterval::new(var.pos, var_end));
                            }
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
                            let end_full = base.site.end_pos().max(var_end);
                            let iv_w = TargetInterval::new(base.site.pos, end_full.min(win_end));
                            if win_targets
                                .is_none_or(|t| overlaps_sorted_intervals(t, iv_w.start, iv_w.end))
                            {
                                window_dirty.push(iv_w);
                                macro_dirty.push(TargetInterval::new(base.site.pos, end_full));
                            }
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
                        let end_full = base.site.end_pos();
                        let iv_w = TargetInterval::new(base.site.pos, end_full.min(win_end));
                        if win_targets
                            .is_none_or(|t| overlaps_sorted_intervals(t, iv_w.start, iv_w.end))
                        {
                            window_dirty.push(iv_w);
                            macro_dirty.push(TargetInterval::new(base.site.pos, end_full));
                        }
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
    if let Some(targets) = win_targets {
        if targets.is_empty() {
            return Vec::new();
        }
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
        merged.samples.set_rnc_enabled(filter_config.emit_rnc);
        merged.samples.reserve(num_new);
        let site_pos = merged.site.pos;
        let site_end = merged.site.end_pos();
        let mut evidence = (false, false, 0u32);
        let num_existing = merged.samples.num_samples;
        let k = merged.site.alt_alleles.len();
        if need_rich {
            rich_accums[site_idx].reset(k);
        }
        let mut masked_any_existing = false;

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
            if mask_existing {
                let old_gt = call.gt;
                let old_rnc = call.rnc;
                apply_sample_masking(&mut call, eff_ploidy, filter_config);
                if call.gt != old_gt || (filter_config.emit_rnc && call.rnc != old_rnc) {
                    merged.samples.gt0[s_idx] = call.gt[0];
                    merged.samples.gt1[s_idx] = call.gt[1];
                    merged.samples.phased[s_idx] = u8::from(call.phased);
                    merged.samples.ps[s_idx] = call.ps.map(|v| v as i32).unwrap_or(-1);
                    if merged.samples.rnc_enabled && call.rnc != [NoCallReason::None; 2] {
                        if !merged.samples.has_rnc {
                            merged.samples.rnc.resize(merged.samples.num_samples, 0);
                            merged.samples.has_rnc = true;
                        }
                        merged.samples.rnc[s_idx] =
                            (call.rnc[0] as u8) | ((call.rnc[1] as u8) << 4);
                    }
                    if call.gt != old_gt {
                        masked_any_existing = true;
                    }
                }
            }
            if need_rich {
                rich_accums[site_idx].observe_call(&call);
            }
            let is_variant_call = !call.ad.is_empty()
                || !call.vaf.is_empty()
                || (call.dp.is_some() && call.min_dp.is_none())
                || call
                    .gt
                    .iter()
                    .any(|g| matches!(g.index(), Some(idx) if idx >= 1));
            if is_variant_call {
                record_site_evidence(
                    &mut evidence,
                    call.ft.unwrap_or(FilterStatus::Pass),
                    eff_ploidy,
                );
            }
        }
        if masked_any_existing {
            merged.info_ns = 0;
            merged.info_an = 0;
            merged.info_ac.fill(0);
            merged.samples.has_ps = merged.samples.ps.iter().any(|&p| p >= 0);
            for s_idx in 0..num_existing {
                let c = merged.samples.get(s_idx);
                let mut any_called = false;
                for g in c.gt {
                    if let Some(a) = g.index() {
                        any_called = true;
                        merged.info_an += 1;
                        if a >= 1 && (a - 1) < merged.info_ac.len() {
                            merged.info_ac[a - 1] += 1;
                        }
                    }
                }
                if any_called {
                    merged.info_ns += 1;
                }
            }
        }
        if !merged.filter.contains(SiteFilter::REF_CALL)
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
        let call = rec.samples.get(sample_idx);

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

        let has_called_alt = call
            .gt
            .iter()
            .any(|g| matches!(g.index(), Some(idx) if idx >= 1));
        let is_ref_block_call = call.ad.is_empty() && call.vaf.is_empty() && !has_called_alt;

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

            let pl_00 = call.pl.first().copied().unwrap_or(0);
            let pl_01 = call.pl.get(1).copied().unwrap_or(0);
            let pl_11 =
                call.pl
                    .get(2)
                    .copied()
                    .unwrap_or(if call.is_haploid() { pl_01 } else { 0 });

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
                            let (a, b) = if j <= u { (j, u) } else { (u, j) };
                            let idx = (b * (b + 1)) / 2 + a;
                            pl.push(pl[idx]);
                        }
                        let uu_idx = (u * (u + 1)) / 2 + u;
                        pl.push(pl[uu_idx]);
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
                qual: rec.site.qual,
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyper::DefaultDeepVariantAggregator;
    use crate::index::write_indexed_gvcf_from_str;
    use crate::writer::{
        CohortVcfWriter, OutputIndexFormat, encode_indexed_window_records_for_format,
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
            let mut writer = CohortVcfWriter::create_with_index(
                path,
                &contigs,
                &samples,
                OutputIndexFormat::Tbi,
            )?;
            let chunk = encode_indexed_window_records_for_format(
                0,
                "chr1",
                std::slice::from_ref(&rec),
                fmt,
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
        use crate::writer::{BcfStringMap, HeaderMetadata, encode_indexed_window_records_for_format_with_dict};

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
                "##GLobster_version=0.7.0".to_string(),
                "##DeepVariant_version=1.9.0".to_string(),
            ],
            extra_info: ExtraInfoFlags::ALL,
            emit_rnc: true,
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
                hwe: Some(1.0),
                exc_het: Some(1.0),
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
            let chunk = encode_indexed_window_records_for_format_with_dict(
                0,
                "chr1",
                std::slice::from_ref(&rec),
                fmt,
                4,
                dict,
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
            assert!(clean[0].samples.has_rnc);
        }

        Ok(())
    }
}
