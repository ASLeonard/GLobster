use std::collections::{HashMap, HashSet};
use std::ffi::OsString;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
#[cfg(unix)]
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Instant;

use anyhow::{Context, Result, anyhow, bail};
use noodles::bgzf;
use rayon::prelude::*;

use crate::index::{ContigInfo, SampleCallerProvenance, TargetRegions, plan_macro_regions_with_targets};
use crate::schema::{
    AlleleBytes, CompactSlice, FilterStatus, GenotypeAllele, PackedWindowBuffer, RefBlock,
    VariantRecord,
};
use crate::store::StoreReader;
use crate::writer::{
    CohortVcfWriter, EncodedWindowChunk, OutputIndexFormat, RecordBgzfSink, bgzf_compression_level,
    encode_vcf_bgzf_stream_with_index,
};

const DEFAULT_FLUSH_TILE_STRIDE: usize = 16;
const EXPORT_WRITER_BUF_BYTES: usize = 256 * 1024;
const SINGLE_SAMPLE_SLICE_MIN_RECORDS: usize = 1024;

const HEADER_FILTER_LOWQUAL: &[u8] =
    b"##FILTER=<ID=LowQual,Description=\"Confidence in this variant being real is below calling threshold.\">\n";
const HEADER_FORMAT_VAF: &[u8] =
    b"##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Variant allele fractions.\">\n";
const HEADER_ALT_STAR: &[u8] =
    b"##ALT=<ID=*,Description=\"Represents allele(s) other than observed.\">\n";

/// Configuration for exporting per-sample `.g.vcf.gz` files from a `.glst` store.
#[derive(Debug, Clone)]
pub struct ExportGvcfConfig {
    /// Input `.glst` binary store path.
    pub store_path: PathBuf,
    /// Output directory where `<sample>.g.vcf.gz` (+ `.tbi`/`.csi`) files are written.
    pub output_dir: PathBuf,
    /// Optional reference FASTA path (`.fa`/`.fasta` or BGZF-compressed `.fa.gz`/`.bgz`, with `.fai` and optional `.gzi`).
    /// Strongly recommended so `<*>` blocks have exact `REF` bases; falls back to `REF=N` when omitted.
    pub fasta_path: Option<PathBuf>,
    /// Optional explicit list of sample names to export (`None` = all samples in store).
    pub samples: Option<Vec<String>>,
    /// Optional genomic target regions (`-r` / `-R`).
    pub target_regions: Option<TargetRegions>,
    /// Output index format (`.tbi`, `.csi`, or `None`; `.tbi` auto-promotes to `.csi` for contigs > 512 Mb).
    pub index_format: OutputIndexFormat,
    /// BGZF compression level (`0..=9`).
    pub compression_level: u8,
    /// Macro-region span in base pairs (defaults to `33_554_432`).
    pub macro_region_size: u32,
    /// Optional total process memory budget in bytes.
    pub memory_budget_bytes: Option<u64>,
    /// Verbose progress logging to stderr.
    pub verbose: bool,
}

/// Summary statistics from a `.glst` -> per-sample `.g.vcf.gz` export run.
#[derive(Debug, Clone, Default)]
pub struct ExportGvcfStats {
    pub num_samples: usize,
    pub num_contigs: usize,
    pub num_macro_regions: usize,
    pub total_ref_blocks: u64,
    pub total_variants: u64,
    pub output_paths: Vec<PathBuf>,
    pub index_paths: Vec<PathBuf>,
}

#[derive(Debug, Clone, Copy)]
struct FaiEntry {
    length: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

enum FastaBackend {
    Plain(File),
    Bgzf(Mutex<bgzf::io::IndexedReader<File>>),
}

/// Indexed FASTA reader supporting plain `.fa` (`.fai`) and BGZF-compressed `.fa.gz` (`.fai` + `.gzi`).
pub struct IndexedFasta {
    entries: HashMap<String, FaiEntry>,
    backend: FastaBackend,
}

impl IndexedFasta {
    /// Opens a FASTA file and loads its `.fai` index (plus `.gzi` when BGZF-compressed).
    pub fn open(fasta_path: &Path) -> Result<Self> {
        let mut fai_os: OsString = fasta_path.as_os_str().to_os_string();
        fai_os.push(".fai");
        let fai_path = PathBuf::from(fai_os);
        if !fai_path.is_file() {
            bail!(
                "missing FASTA index '{}'; run 'samtools faidx {}'",
                fai_path.display(),
                fasta_path.display()
            );
        }

        let fai_file = File::open(&fai_path)
            .with_context(|| format!("failed opening FASTA index {}", fai_path.display()))?;
        let mut entries = HashMap::new();
        for (line_idx, line_res) in BufReader::new(fai_file).lines().enumerate() {
            let line = line_res
                .with_context(|| format!("failed reading FASTA index {}", fai_path.display()))?;
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() {
                continue;
            }
            let mut cols = trimmed.split('\t');
            let name = cols.next().ok_or_else(|| {
                anyhow!("malformed .fai line {} in {}", line_idx + 1, fai_path.display())
            })?;
            let length: u64 = cols
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| anyhow!("invalid length on .fai line {}", line_idx + 1))?;
            let offset: u64 = cols
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| anyhow!("invalid offset on .fai line {}", line_idx + 1))?;
            let line_bases: u64 = cols
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| anyhow!("invalid line_bases on .fai line {}", line_idx + 1))?;
            let line_width: u64 = cols
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| anyhow!("invalid line_width on .fai line {}", line_idx + 1))?;
            if line_bases == 0 || line_width < line_bases {
                bail!(
                    "invalid .fai line geometry (line_bases={line_bases}, line_width={line_width}) on line {} of {}",
                    line_idx + 1,
                    fai_path.display()
                );
            }
            entries.insert(
                name.to_string(),
                FaiEntry {
                    length,
                    offset,
                    line_bases,
                    line_width,
                },
            );
        }

        let mut file = File::open(fasta_path)
            .with_context(|| format!("failed opening FASTA file {}", fasta_path.display()))?;
        let mut magic = [0u8; 2];
        let is_gzip_magic = file.read(&mut magic).unwrap_or(0) == 2 && magic == [0x1f, 0x8b];
        let path_str = fasta_path.to_string_lossy();
        let is_bgzf = is_gzip_magic || path_str.ends_with(".gz") || path_str.ends_with(".bgz");

        let backend = if is_bgzf {
            let mut gzi_os: OsString = fasta_path.as_os_str().to_os_string();
            gzi_os.push(".gzi");
            let gzi_path = PathBuf::from(gzi_os);
            if !gzi_path.is_file() {
                bail!(
                    "missing BGZF FASTA index '{}'; create it with 'samtools faidx {}' or 'bgzip -r {}'",
                    gzi_path.display(),
                    fasta_path.display(),
                    fasta_path.display()
                );
            }
            let gzi = bgzf::gzi::fs::read(&gzi_path).with_context(|| {
                format!("failed reading BGZF index {}", gzi_path.display())
            })?;
            file.seek(SeekFrom::Start(0))?;
            FastaBackend::Bgzf(Mutex::new(bgzf::io::IndexedReader::new(file, gzi)))
        } else {
            FastaBackend::Plain(file)
        };

        Ok(Self { entries, backend })
    }

    pub fn has_contig(&self, contig: &str) -> bool {
        self.entries.contains_key(contig)
    }

    pub fn contig_length(&self, contig: &str) -> Option<u64> {
        self.entries.get(contig).map(|e| e.length)
    }

    /// Reads 1-based inclusive `[start_1based, end_1based]` bases from `contig`,
    /// uppercased and stripped of FASTA line breaks.
    pub fn fetch_region_upper(
        &self,
        contig: &str,
        start_1based: u32,
        end_1based: u32,
    ) -> Result<Vec<u8>> {
        let entry = self
            .entries
            .get(contig)
            .ok_or_else(|| anyhow!("contig '{contig}' not found in FASTA .fai index"))?;
        if start_1based == 0 || end_1based < start_1based {
            bail!(
                "invalid FASTA region {contig}:{start_1based}-{end_1based}"
            );
        }
        let s1 = u64::from(start_1based);
        if s1 > entry.length {
            bail!(
                "FASTA region start {contig}:{start_1based} exceeds contig length {}",
                entry.length
            );
        }
        let e1 = u64::from(end_1based).min(entry.length);
        let expected_bases = (e1 - s1 + 1) as usize;

        let s0 = s1 - 1;
        let e0 = e1 - 1;
        let byte_start =
            entry.offset + (s0 / entry.line_bases) * entry.line_width + (s0 % entry.line_bases);
        let byte_end =
            entry.offset + (e0 / entry.line_bases) * entry.line_width + (e0 % entry.line_bases);
        let raw_len = (byte_end - byte_start + 1) as usize;

        let mut raw = vec![0u8; raw_len];
        match &self.backend {
            FastaBackend::Plain(file) => {
                read_plain_exact(file, byte_start, &mut raw).with_context(|| {
                    format!("failed reading FASTA region {contig}:{s1}-{e1}")
                })?;
            }
            FastaBackend::Bgzf(reader_mutex) => {
                let mut reader = reader_mutex
                    .lock()
                    .map_err(|_| anyhow!("BGZF FASTA reader mutex poisoned"))?;
                reader.seek(SeekFrom::Start(byte_start)).with_context(|| {
                    format!("failed seeking BGZF FASTA to {contig}:{s1} (offset {byte_start})")
                })?;
                reader.read_exact(&mut raw).with_context(|| {
                    format!("failed reading BGZF FASTA region {contig}:{s1}-{e1}")
                })?;
            }
        }

        // Compact out line breaks and uppercase ASCII in-place to avoid a second allocation.
        let mut write_idx = 0usize;
        for read_idx in 0..raw.len() {
            let b = raw[read_idx];
            if b != b'\n' && b != b'\r' {
                raw[write_idx] = b.to_ascii_uppercase();
                write_idx += 1;
            }
        }
        raw.truncate(write_idx);
        if raw.len() != expected_bases {
            bail!(
                "FASTA region {contig}:{s1}-{e1} yielded {} bases (expected {expected_bases}); check .fai alignment",
                raw.len()
            );
        }
        Ok(raw)
    }
}

#[cfg(unix)]
fn read_plain_exact(file: &File, offset: u64, mut buf: &mut [u8]) -> Result<()> {
    let mut cur = offset;
    while !buf.is_empty() {
        match file.read_at(buf, cur) {
            Ok(0) => bail!("unexpected EOF reading FASTA at offset {cur}"),
            Ok(n) => {
                cur += n as u64;
                buf = &mut buf[n..];
            }
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e.into()),
        }
    }
    Ok(())
}

#[cfg(not(unix))]
fn read_plain_exact(file: &File, offset: u64, buf: &mut [u8]) -> Result<()> {
    let mut cloned = file.try_clone()?;
    cloned.seek(SeekFrom::Start(offset))?;
    cloned.read_exact(buf)?;
    Ok(())
}

/// Reference-block FORMAT layout preserved from the sample's original DeepVariant gVCF header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RefFormatStyle {
    MedDp,
    MinDp,
}

fn detect_ref_format_style(raw_lines: &[String]) -> RefFormatStyle {
    for line in raw_lines {
        if line.contains("##FORMAT=<ID=MED_DP,") {
            return RefFormatStyle::MedDp;
        }
    }
    RefFormatStyle::MinDp
}

fn format_raw_vcf_header_lines(lines: &[String], sample_name: &str) -> Vec<u8> {
    let mut has_lowqual = false;
    let mut has_vaf = false;
    let mut has_star_alt = false;
    let mut has_chrom = false;
    for line in lines {
        if line.starts_with("##FILTER=<ID=LowQual,") {
            has_lowqual = true;
        } else if line.starts_with("##FORMAT=<ID=VAF,") {
            has_vaf = true;
        } else if line.starts_with("##ALT=<ID=*,") {
            has_star_alt = true;
        } else if line.starts_with("#CHROM\t") {
            has_chrom = true;
        }
    }

    let mut out = Vec::with_capacity(lines.iter().map(|l| l.len() + 1).sum::<usize>() + 256);
    let append_missing_tags = |buf: &mut Vec<u8>| {
        if !has_lowqual {
            buf.extend_from_slice(HEADER_FILTER_LOWQUAL);
        }
        if !has_vaf {
            buf.extend_from_slice(HEADER_FORMAT_VAF);
        }
        if !has_star_alt {
            buf.extend_from_slice(HEADER_ALT_STAR);
        }
    };

    for line in lines {
        if line.starts_with("#CHROM\t") {
            append_missing_tags(&mut out);
        }
        out.extend_from_slice(line.as_bytes());
        out.push(b'\n');
    }
    if !has_chrom {
        append_missing_tags(&mut out);
        out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
        out.extend_from_slice(sample_name.as_bytes());
        out.push(b'\n');
    }
    out
}

fn build_sample_vcf_header(
    store: &StoreReader,
    header_contigs: &[ContigInfo],
    global_sample_idx: usize,
    sample_name: &str,
) -> (Vec<u8>, RefFormatStyle) {
    if let Some(lines) = store.export_sample_raw_header(global_sample_idx) {
        let style = detect_ref_format_style(&lines);
        let out = format_raw_vcf_header_lines(&lines, sample_name);
        return (out, style);
    }

    let prov = &store.sample_provenance()[global_sample_idx];
    let bytes = format_synthesized_gvcf_header(header_contigs, prov, sample_name);
    (bytes, RefFormatStyle::MinDp)
}

fn format_synthesized_gvcf_header(
    contigs: &[ContigInfo],
    provenance: &SampleCallerProvenance,
    sample_name: &str,
) -> Vec<u8> {
    let mut out = Vec::with_capacity(2048);
    out.extend_from_slice(b"##fileformat=VCFv4.2\n");
    for (k, v) in &provenance.entries {
        out.extend_from_slice(b"##");
        out.extend_from_slice(k.as_bytes());
        out.push(b'=');
        out.extend_from_slice(v.as_bytes());
        out.push(b'\n');
    }
    out.extend_from_slice(
        b"##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
          ##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n",
    );
    out.extend_from_slice(HEADER_FILTER_LOWQUAL);
    out.extend_from_slice(
        b"##FILTER=<ID=NoCall,Description=\"Site has depth=0 resulting in no call.\">\n\
          ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position (for use with symbolic alleles)\">\n\
          ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
          ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">\n\
          ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n\
          ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">\n\
          ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read depth for each allele\">\n",
    );
    out.extend_from_slice(HEADER_FORMAT_VAF);
    out.extend_from_slice(
        b"##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods rounded to the closest integer\">\n\
          ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n",
    );
    out.extend_from_slice(HEADER_ALT_STAR);
    let mut itoa_buf = itoa::Buffer::new();
    for c in contigs {
        out.extend_from_slice(b"##contig=<ID=");
        out.extend_from_slice(c.name.as_bytes());
        if let Some(len) = c.length {
            out.extend_from_slice(b",length=");
            out.extend_from_slice(itoa_buf.format(len).as_bytes());
        }
        out.extend_from_slice(b">\n");
    }
    out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
    out.extend_from_slice(sample_name.as_bytes());
    out.push(b'\n');
    out
}

#[inline]
fn format_exact_f32(val: f32, ryu_buf: &mut ryu::Buffer, out: &mut Vec<u8>) {
    if !val.is_finite() {
        out.push(b'.');
        return;
    }
    if val == 0.0 {
        out.push(b'0');
        return;
    }
    let s = ryu_buf.format_finite(val);
    let trimmed = s.strip_suffix(".0").unwrap_or(s);
    out.extend_from_slice(trimmed.as_bytes());
}

#[inline]
fn write_gt_allele(allele: GenotypeAllele, itoa_buf: &mut itoa::Buffer, out: &mut Vec<u8>) {
    if let Some(idx) = allele.index() {
        out.extend_from_slice(itoa_buf.format(idx).as_bytes());
    } else {
        out.push(b'.');
    }
}

#[inline]
fn write_opt_gq(rb: &RefBlock, itoa_buf: &mut itoa::Buffer, out: &mut Vec<u8>) {
    out.push(b':');
    if rb.has_gq() {
        out.extend_from_slice(itoa_buf.format(rb.gq).as_bytes());
    } else {
        out.push(b'.');
    }
}

/// Formats a `RefBlock` into a single VCF line terminated by `\n`.
pub fn format_ref_block_line(
    contig_name: &str,
    rb: &RefBlock,
    ref_base: u8,
    style: RefFormatStyle,
    itoa_buf: &mut itoa::Buffer,
    out: &mut Vec<u8>,
) {
    out.extend_from_slice(contig_name.as_bytes());
    out.push(b'\t');
    out.extend_from_slice(itoa_buf.format(rb.start).as_bytes());
    out.extend_from_slice(b"\t.\t");
    out.push(ref_base);
    out.extend_from_slice(b"\t<*>\t0\t");
    let filter = rb.filter_status();
    if filter == FilterStatus::Pass {
        out.push(b'.');
    } else {
        out.extend_from_slice(filter.as_bytes());
    }
    out.extend_from_slice(b"\tEND=");
    out.extend_from_slice(itoa_buf.format(rb.end).as_bytes());
    out.push(b'\t');

    let ps_opt = rb.phase_set();
    let has_ps = ps_opt.is_some();
    let has_distinct_dp = rb.dp != rb.min_dp;

    match (style, has_distinct_dp, has_ps) {
        (RefFormatStyle::MedDp, true, false) => out.extend_from_slice(b"GT:GQ:MIN_DP:MED_DP:PL\t"),
        (RefFormatStyle::MedDp, true, true) => out.extend_from_slice(b"GT:GQ:MIN_DP:MED_DP:PL:PS\t"),
        (RefFormatStyle::MinDp, true, false) => out.extend_from_slice(b"GT:DP:GQ:MIN_DP:PL\t"),
        (RefFormatStyle::MinDp, true, true) => out.extend_from_slice(b"GT:DP:GQ:MIN_DP:PL:PS\t"),
        (_, false, false) => out.extend_from_slice(b"GT:GQ:MIN_DP:PL\t"),
        (_, false, true) => out.extend_from_slice(b"GT:GQ:MIN_DP:PL:PS\t"),
    }

    // GT
    let is_missing = rb.is_missing();
    let is_haploid = rb.is_haploid();
    let is_phased = rb.is_phased();
    if is_haploid {
        out.push(if is_missing { b'.' } else { b'0' });
    } else if is_missing {
        out.extend_from_slice(if is_phased { b".|." } else { b"./." });
    } else {
        out.extend_from_slice(if is_phased { b"0|0" } else { b"0/0" });
    }

    // Tag values matching the selected FORMAT schema
    if style == RefFormatStyle::MinDp && has_distinct_dp {
        out.push(b':');
        out.extend_from_slice(itoa_buf.format(rb.dp).as_bytes());
        write_opt_gq(rb, itoa_buf, out);
        out.push(b':');
        out.extend_from_slice(itoa_buf.format(rb.min_dp).as_bytes());
    } else {
        write_opt_gq(rb, itoa_buf, out);
        out.push(b':');
        out.extend_from_slice(itoa_buf.format(rb.min_dp).as_bytes());
        if style == RefFormatStyle::MedDp && has_distinct_dp {
            out.push(b':');
            out.extend_from_slice(itoa_buf.format(rb.dp).as_bytes());
        }
    }

    // PL
    out.push(b':');
    out.extend_from_slice(itoa_buf.format(rb.pl_00).as_bytes());
    out.push(b',');
    out.extend_from_slice(itoa_buf.format(rb.pl_01).as_bytes());
    if !is_haploid {
        out.push(b',');
        out.extend_from_slice(itoa_buf.format(rb.pl_11).as_bytes());
    }

    if let Some(ps) = ps_opt {
        out.push(b':');
        out.extend_from_slice(itoa_buf.format(ps).as_bytes());
    }
    out.push(b'\n');
}

/// Formats a `VariantRecord` into a single VCF line terminated by `\n`.
pub fn format_variant_record_line(
    contig_name: &str,
    v: &VariantRecord,
    itoa_buf: &mut itoa::Buffer,
    ryu_buf: &mut ryu::Buffer,
    out: &mut Vec<u8>,
) {
    out.extend_from_slice(contig_name.as_bytes());
    out.push(b'\t');
    out.extend_from_slice(itoa_buf.format(v.pos).as_bytes());
    out.extend_from_slice(b"\t.\t");
    out.extend_from_slice(&v.ref_allele);
    out.push(b'\t');
    for alt in v.alt_alleles() {
        out.extend_from_slice(alt);
        out.push(b',');
    }
    out.extend_from_slice(b"<*>\t");
    format_exact_f32(v.qual, ryu_buf, out);
    out.push(b'\t');
    out.extend_from_slice(v.filter.as_bytes());
    out.extend_from_slice(b"\t.\t");

    match (v.min_dp.is_some(), v.ps.is_some()) {
        (false, false) => out.extend_from_slice(b"GT:GQ:DP:AD:VAF:PL\t"),
        (false, true) => out.extend_from_slice(b"GT:GQ:DP:AD:VAF:PS:PL\t"),
        (true, false) => out.extend_from_slice(b"GT:GQ:DP:MIN_DP:AD:VAF:PL\t"),
        (true, true) => out.extend_from_slice(b"GT:GQ:DP:MIN_DP:AD:VAF:PS:PL\t"),
    }

    // GT
    write_gt_allele(v.gt[0], itoa_buf, out);
    if !v.is_haploid() {
        out.push(if v.phased { b'|' } else { b'/' });
        write_gt_allele(v.gt[1], itoa_buf, out);
    }

    // GQ
    out.push(b':');
    out.extend_from_slice(itoa_buf.format(v.gq).as_bytes());

    // DP
    out.push(b':');
    out.extend_from_slice(itoa_buf.format(v.dp).as_bytes());

    // Optional MIN_DP
    if let Some(mdp) = v.min_dp {
        out.push(b':');
        out.extend_from_slice(itoa_buf.format(mdp).as_bytes());
    }

    // AD
    out.push(b':');
    if v.ad().is_empty() {
        out.push(b'.');
    } else {
        for (i, &ad) in v.ad().iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(itoa_buf.format(ad).as_bytes());
        }
    }

    // VAF
    out.push(b':');
    if v.vaf().is_empty() {
        out.push(b'.');
    } else {
        for (i, &vaf) in v.vaf().iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            format_exact_f32(vaf, ryu_buf, out);
        }
    }

    // Optional PS (placed before PL to match DeepVariant canonical FORMAT)
    if let Some(ps) = v.ps {
        out.push(b':');
        out.extend_from_slice(itoa_buf.format(ps).as_bytes());
    }

    // PL
    out.push(b':');
    if v.pl().is_empty() {
        out.push(b'.');
    } else {
        for (i, &pl) in v.pl().iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(itoa_buf.format(pl).as_bytes());
        }
    }
    out.push(b'\n');
}

type SpanningVariantKey = (u32, AlleleBytes, CompactSlice<AlleleBytes, 1>);

#[derive(Debug, Default)]
struct SampleContigState {
    pending_ref: Option<(RefBlock, u8)>,
    active_spanning: Vec<SpanningVariantKey>,
}

impl SampleContigState {
    #[inline]
    fn contains_spanning(&self, v: &VariantRecord) -> bool {
        self.active_spanning
            .iter()
            .any(|(p, r, a)| *p == v.pos && *r == v.ref_allele && a.as_slice() == v.alt_alleles())
    }

    #[inline]
    fn track_spanning(&mut self, v: &VariantRecord, tile_start: u32) {
        self.active_spanning
            .retain(|(p, r, _)| p.saturating_add((r.len() as u32).saturating_sub(1)) >= tile_start);
        if !self.contains_spanning(v) {
            self.active_spanning
                .push((v.pos, v.ref_allele.clone(), CompactSlice::from_slice(v.alt_alleles())));
        }
    }
}

#[derive(Clone, Copy)]
enum ExportRecordRef<'a> {
    Ref(RefBlock, u8),
    Var(&'a VariantRecord),
}

#[inline]
fn lookup_ref_base(
    fasta: Option<&IndexedFasta>,
    contig_name: &str,
    fasta_start: u32,
    fasta_slice: &[u8],
    pos: u32,
) -> Result<u8> {
    let Some(fasta) = fasta else {
        return Ok(b'N');
    };
    if pos >= fasta_start {
        let idx = (pos - fasta_start) as usize;
        if let Some(&b) = fasta_slice.get(idx) {
            return Ok(b);
        }
    }
    let single = fasta.fetch_region_upper(contig_name, pos, pos)?;
    Ok(single[0])
}

/// Merges a sample's tile stream (`tile_id`, `PackedWindowBuffer`) in genomic order,
/// deduplicates tile-boundary-spanning variants, stitches adjacent identical `RefBlock`s
/// across tile and macro-region boundaries via `state.pending_ref`, and drives `on_record`.
#[allow(clippy::too_many_arguments)]
fn process_sample_tiles<'a, F>(
    state: &mut SampleContigState,
    tiles: &'a [(u32, Vec<PackedWindowBuffer>)],
    sample_slot: usize,
    tile_size: u32,
    contig_name: &str,
    fasta: Option<&IndexedFasta>,
    fasta_start: u32,
    fasta_slice: &[u8],
    mut on_record: F,
) -> Result<()>
where
    F: FnMut(ExportRecordRef<'a>) -> Result<()>,
{
    for (tile_id, bufs) in tiles {
        let buf = &bufs[sample_slot];
        if buf.is_empty() {
            continue;
        }
        let tile_start = tile_id * tile_size + 1;
        let tile_end = (tile_id + 1) * tile_size;

        let rbs = &buf.ref_blocks;
        let vars = &buf.variants;
        let mut r_idx = 0usize;
        let mut v_idx = 0usize;

        loop {
            while v_idx < vars.len() {
                let v = &vars[v_idx];
                if v.pos < tile_start && state.contains_spanning(v) {
                    v_idx += 1;
                } else {
                    break;
                }
            }

            let take_ref = match (r_idx < rbs.len(), v_idx < vars.len()) {
                (true, true) => rbs[r_idx].start <= vars[v_idx].pos,
                (true, false) => true,
                (false, true) => false,
                (false, false) => break,
            };

            if take_ref {
                let rb = rbs[r_idx];
                r_idx += 1;
                if let Some((ref mut prev, _)) = state.pending_ref
                    && prev.end.saturating_add(1) == rb.start
                    && prev.same_attrs(&rb)
                {
                    prev.end = rb.end;
                    continue;
                }
                if let Some((prev, prev_base)) = state.pending_ref.take() {
                    on_record(ExportRecordRef::Ref(prev, prev_base))?;
                }
                let base = lookup_ref_base(fasta, contig_name, fasta_start, fasta_slice, rb.start)?;
                state.pending_ref = Some((rb, base));
            } else {
                let v = &vars[v_idx];
                v_idx += 1;
                if v.end_pos() > tile_end {
                    state.track_spanning(v, tile_start);
                }
                if let Some((prev, prev_base)) = state.pending_ref.take() {
                    on_record(ExportRecordRef::Ref(prev, prev_base))?;
                }
                on_record(ExportRecordRef::Var(v))?;
            }
        }
    }
    Ok(())
}

fn encode_and_write_pending_ref(
    state: &mut SampleContigState,
    writer: &mut CohortVcfWriter,
    contig_name: &str,
    style: RefFormatStyle,
    compression_level: u8,
    track_index: bool,
) -> Result<u64> {
    let Some((rb, ref_base)) = state.pending_ref.take() else {
        state.active_spanning.clear();
        return Ok(0);
    };
    state.active_spanning.clear();
    let (_, chunk) = encode_vcf_bgzf_stream_with_index(compression_level, 1, track_index, |sink| {
        let mut itoa_buf = itoa::Buffer::new();
        sink.emit(rb.start, rb.end, |line| {
            format_ref_block_line(contig_name, &rb, ref_base, style, &mut itoa_buf, line);
        })?;
        Ok(1)
    })?;
    writer.write_encoded_window(contig_name, &chunk)?;
    Ok(1)
}

fn flush_pending_refs(
    states: &mut [SampleContigState],
    writers: &mut [CohortVcfWriter],
    contig_name: &str,
    styles: &[RefFormatStyle],
    compression_level: u8,
    track_index: bool,
) -> Result<u64> {
    let flushed: Vec<u64> = states
        .par_iter_mut()
        .zip(writers.par_iter_mut())
        .enumerate()
        .map(|(slot, (st, wr))| {
            encode_and_write_pending_ref(
                st,
                wr,
                contig_name,
                styles[slot],
                compression_level,
                track_index,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(flushed.into_iter().sum())
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn emit_export_record(
    sink: &mut RecordBgzfSink<'_>,
    contig_name: &str,
    item: ExportRecordRef<'_>,
    style: RefFormatStyle,
    itoa_buf: &mut itoa::Buffer,
    ryu_buf: &mut ryu::Buffer,
    rb_count: &mut u64,
    var_count: &mut u64,
) -> Result<()> {
    match item {
        ExportRecordRef::Ref(rb, base) => {
            *rb_count += 1;
            sink.emit(rb.start, rb.end, |line| {
                format_ref_block_line(contig_name, &rb, base, style, itoa_buf, line);
            })
        }
        ExportRecordRef::Var(v) => {
            *var_count += 1;
            sink.emit(v.pos, v.end_pos(), |line| {
                format_variant_record_line(contig_name, v, itoa_buf, ryu_buf, line);
            })
        }
    }
}

fn encode_record_refs_slice(
    records: &[ExportRecordRef<'_>],
    contig_name: &str,
    style: RefFormatStyle,
    compression_level: u8,
    track_index: bool,
) -> Result<(EncodedWindowChunk, u64, u64)> {
    let mut rb_count = 0u64;
    let mut var_count = 0u64;
    let (_, chunk) =
        encode_vcf_bgzf_stream_with_index(compression_level, records.len(), track_index, |sink| {
            let mut itoa_buf = itoa::Buffer::new();
            let mut ryu_buf = ryu::Buffer::new();
            for &item in records {
                emit_export_record(
                    sink,
                    contig_name,
                    item,
                    style,
                    &mut itoa_buf,
                    &mut ryu_buf,
                    &mut rb_count,
                    &mut var_count,
                )?;
            }
            Ok(records.len())
        })?;
    Ok((chunk, rb_count, var_count))
}

/// Computes the tight 1-based inclusive `[min_start, max_start]` FASTA slice needed for the
/// `RefBlock` starts present in `tiles` within `[region_start, region_end]`.
/// Returns `None` when `tiles` contain no `RefBlock`s starting inside `[region_start, region_end]`.
fn compute_tile_ref_fetch_span(
    tiles: &[(u32, Vec<PackedWindowBuffer>)],
    region_start: u32,
    region_end: u32,
) -> Option<(u32, u32)> {
    let mut min_start = u32::MAX;
    let mut max_start = 0u32;
    for (_, bufs) in tiles {
        for buf in bufs {
            for rb in &buf.ref_blocks {
                if rb.start >= region_start && rb.start <= region_end {
                    min_start = min_start.min(rb.start);
                    max_start = max_start.max(rb.start);
                }
            }
        }
    }
    if min_start <= max_start {
        Some((min_start, max_start))
    } else {
        None
    }
}

fn validate_sample_filename(sample_name: &str) -> Result<()> {
    if sample_name.is_empty()
        || sample_name == "."
        || sample_name == ".."
        || sample_name.contains('/')
        || sample_name.contains('\\')
        || sample_name.contains('\0')
    {
        bail!("invalid sample name '{sample_name}' for output filename");
    }
    Ok(())
}

fn resolve_target_sample_indices(
    store: &StoreReader,
    requested: Option<&[String]>,
) -> Result<Vec<usize>> {
    match requested {
        None => Ok((0..store.num_samples()).collect()),
        Some(names) => {
            if names.is_empty() {
                bail!("--samples / --samples-file resolved to 0 samples");
            }
            let mut seen = HashSet::with_capacity(names.len());
            let mut indices = Vec::with_capacity(names.len());
            for name in names {
                if !seen.insert(name.as_str()) {
                    bail!("duplicate sample name '{name}' in export sample list");
                }
                let idx = store.sample_index(name).ok_or_else(|| {
                    anyhow!(
                        "sample '{}' not found in .glst store {}",
                        name,
                        store.path().display()
                    )
                })?;
                indices.push(idx);
            }
            Ok(indices)
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ExportTuning {
    max_open_writers: usize,
    export_region_size: u32,
    flush_tile_stride: usize,
}

fn detect_nofile_soft_limit() -> Option<usize> {
    #[cfg(unix)]
    {
        let mut rlim = libc::rlimit {
            rlim_cur: 0,
            rlim_max: 0,
        };
        let rc = unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut rlim) };
        if rc == 0 && rlim.rlim_cur > 0 {
            return usize::try_from(rlim.rlim_cur).ok();
        }
        None
    }
    #[cfg(not(unix))]
    {
        None
    }
}

fn plan_export_tuning(
    batch_size: usize,
    tile_size: u32,
    macro_region_size: u32,
    memory_budget_bytes: Option<u64>,
    nofile_soft_limit: Option<usize>,
) -> ExportTuning {
    const BYTES_PER_OPEN_WRITER: u64 = 24 * 1024 * 1024;
    let effective_batch = batch_size.max(1);
    let fd_cap = match nofile_soft_limit {
        Some(lim) => lim.saturating_sub(64).clamp(16, 256),
        None => 64,
    };
    let writer_budget_cap = match memory_budget_bytes {
        Some(b) => ((b / 3) / BYTES_PER_OPEN_WRITER).clamp(4, 256) as usize,
        None => 256,
    };
    let max_open_writers = effective_batch.min(fd_cap).min(writer_budget_cap).max(1);

    let tiles_mem_cap: u64 = match memory_budget_bytes {
        Some(b) => (b / 4).clamp(64 * 1024 * 1024, 2 * 1024 * 1024 * 1024),
        None => 1024 * 1024 * 1024,
    };
    let safe_tile_size = tile_size.max(1);
    let bytes_per_tile = (max_open_writers as u64)
        .saturating_mul(crate::est_bytes_per_sample_window(safe_tile_size) as u64)
        .max(1);
    let max_tiles_from_macro = (macro_region_size.max(safe_tile_size) / safe_tile_size).max(1);
    let default_max_tiles = if max_open_writers <= 4 {
        max_tiles_from_macro.min((8_388_608 / safe_tile_size).max(1))
    } else {
        max_tiles_from_macro
    };
    let tiles_per_region =
        (tiles_mem_cap / bytes_per_tile).clamp(1, u64::from(default_max_tiles)) as u32;
    let export_region_size = tiles_per_region
        .saturating_mul(safe_tile_size)
        .min(macro_region_size.max(safe_tile_size))
        .max(safe_tile_size);

    ExportTuning {
        max_open_writers,
        export_region_size,
        flush_tile_stride: DEFAULT_FLUSH_TILE_STRIDE,
    }
}

/// Runs the `.glst` -> per-sample `.g.vcf.gz` (+ `.tbi`/`.csi`) export pipeline.
pub fn run_export_gvcf_pipeline(config: &ExportGvcfConfig) -> Result<ExportGvcfStats> {
    let _ = bgzf_compression_level(config.compression_level)?;
    let start_total = Instant::now();

    let store = StoreReader::open(&config.store_path)?;
    if store.num_samples() == 0 {
        bail!(
            ".glst store {} contains 0 samples",
            config.store_path.display()
        );
    }
    let fasta = config
        .fasta_path
        .as_deref()
        .map(IndexedFasta::open)
        .transpose()?;
    if fasta.is_none() {
        eprintln!(
            "[globster] WARNING: --fasta was not provided; exported <*> reference blocks will use REF=N (output will not be identical to original gVCFs and may be rejected by tools like GATK or bcftools norm; passing --fasta is strongly recommended)."
        );
    }

    let target_sample_indices =
        resolve_target_sample_indices(&store, config.samples.as_deref())?;
    for &idx in &target_sample_indices {
        validate_sample_filename(&store.sample_names()[idx])?;
    }

    // Resolve active contigs and verify FASTA coverage up front (before creating output_dir or writers)
    let mut header_contigs: Vec<ContigInfo> = store.contigs().to_vec();
    let mut active_contigs: Vec<ContigInfo> = header_contigs
        .iter()
        .filter(|c| store.has_contig_data(&c.name))
        .filter(|c| {
            config
                .target_regions
                .as_ref()
                .is_none_or(|t| t.contains_contig(&c.name))
        })
        .cloned()
        .collect();

    if let (Some(fa), Some(fa_path)) = (fasta.as_ref(), config.fasta_path.as_deref()) {
        for contig in &mut active_contigs {
            let fa_len = fa.contig_length(&contig.name).ok_or_else(|| {
                anyhow!(
                    "contig '{}' from .glst store is missing from FASTA {}",
                    contig.name,
                    fa_path.display()
                )
            })?;
            let fa_len_u32 = u32::try_from(fa_len).map_err(|_| {
                anyhow!(
                    "contig '{}' length {} bp in FASTA {} exceeds u32::MAX",
                    contig.name,
                    fa_len,
                    fa_path.display()
                )
            })?;
            if let Some(store_len) = contig.length {
                if fa_len != u64::from(store_len) {
                    bail!(
                        "contig '{}' length mismatch: .glst store has {} bp, FASTA {} has {} bp",
                        contig.name,
                        store_len,
                        fa_path.display(),
                        fa_len
                    );
                }
            } else {
                contig.length = Some(fa_len_u32);
                if let Some(hc) = header_contigs.iter_mut().find(|c| c.name == contig.name) {
                    hc.length = Some(fa_len_u32);
                }
            }
        }
    }

    fs::create_dir_all(&config.output_dir).with_context(|| {
        format!(
            "failed creating export output directory {}",
            config.output_dir.display()
        )
    })?;

    // Auto-promote .tbi -> .csi if any header or FASTA-backfilled contig exceeds 512 Mb
    let needs_csi = header_contigs
        .iter()
        .any(|c| c.length.is_some_and(|l| l > crate::TABIX_MAX_CONTIG_LEN));
    let effective_index_format = match config.index_format {
        OutputIndexFormat::Tbi if needs_csi => OutputIndexFormat::Csi,
        other => other,
    };
    let track_index = effective_index_format != OutputIndexFormat::None;

    // Group selected samples by batch_id so each store batch's tiles are read at most once
    let mut by_batch: Vec<Vec<usize>> = vec![Vec::new(); store.num_batches()];
    for &global_idx in &target_sample_indices {
        let (b_idx, _) = store
            .sample_batch_and_local(global_idx)
            .ok_or_else(|| anyhow!("missing batch mapping for sample index {global_idx}"))?;
        by_batch[b_idx].push(global_idx);
    }

    let max_batch_selected = by_batch.iter().map(Vec::len).max().unwrap_or(1).max(1);
    let nofile_soft_limit = detect_nofile_soft_limit();
    let tuning = plan_export_tuning(
        max_batch_selected,
        store.tile_size(),
        config.macro_region_size,
        config.memory_budget_bytes,
        nofile_soft_limit,
    );

    let regions = plan_macro_regions_with_targets(
        &active_contigs,
        tuning.export_region_size,
        store.tile_size(),
        config.target_regions.as_ref(),
    );

    if config.verbose {
        let budget_desc = match config.memory_budget_bytes {
            Some(b) => format!("{:.2} GiB", b as f64 / (1024.0 * 1024.0 * 1024.0)),
            None => String::from("uncapped"),
        };
        let tiles_per_region = (tuning.export_region_size / store.tile_size().max(1)).max(1);
        eprintln!(
            "[globster export] plan: {} samples, {} regions (region_size={} bp, {} tiles/region, max_open_writers={}, flush_tile_stride={}, budget={}, nofile={:?})",
            target_sample_indices.len(),
            regions.len(),
            tuning.export_region_size,
            tiles_per_region,
            tuning.max_open_writers,
            tuning.flush_tile_stride,
            budget_desc,
            nofile_soft_limit,
        );
    }

    let num_threads = rayon::current_num_threads().max(1);
    let tile_size = store.tile_size();

    let mut stats = ExportGvcfStats {
        num_samples: target_sample_indices.len(),
        num_contigs: active_contigs.len(),
        num_macro_regions: regions.len(),
        ..Default::default()
    };

    for batch_samples in by_batch {
        if batch_samples.is_empty() {
            continue;
        }
        for chunk in batch_samples.chunks(tuning.max_open_writers) {
            let chunk_len = chunk.len();
            let sample_map: Vec<(usize, usize)> = chunk
                .iter()
                .enumerate()
                .map(|(slot, &global_idx)| (global_idx, slot))
                .collect();

            let mut writers = Vec::with_capacity(chunk_len);
            let mut styles = Vec::with_capacity(chunk_len);
            let mut output_paths = Vec::with_capacity(chunk_len);
            for &global_idx in chunk {
                let sample_name = &store.sample_names()[global_idx];
                let (header_bytes, style) =
                    build_sample_vcf_header(&store, &header_contigs, global_idx, sample_name);
                let out_path = config.output_dir.join(format!("{sample_name}.g.vcf.gz"));
                let writer = CohortVcfWriter::create_with_raw_vcf_header(
                    &out_path,
                    &header_contigs,
                    &header_bytes,
                    effective_index_format,
                    config.compression_level,
                    EXPORT_WRITER_BUF_BYTES,
                )?;
                writers.push(writer);
                styles.push(style);
                output_paths.push(out_path);
            }

            let mut states: Vec<SampleContigState> =
                (0..chunk_len).map(|_| SampleContigState::default()).collect();
            let mut cur_contig: Option<String> = None;

            for (r_idx, region) in regions.iter().enumerate() {
                if let Some(ref prev_contig) = cur_contig
                    && prev_contig != &region.contig_name
                {
                    stats.total_ref_blocks += flush_pending_refs(
                        &mut states,
                        &mut writers,
                        prev_contig,
                        &styles,
                        config.compression_level,
                        track_index,
                    )?;
                }
                if cur_contig.as_deref() != Some(region.contig_name.as_str()) {
                    cur_contig = Some(region.contig_name.clone());
                }

                let tiles =
                    store.read_region_tiles_selected(region, &sample_map, chunk_len)?;
                if tiles.is_empty() {
                    continue;
                }

                let (fasta_start, fasta_slice) = match (&fasta, compute_tile_ref_fetch_span(&tiles, region.start, region.end)) {
                    (Some(fa), Some((fetch_start, fetch_end))) => (
                        fetch_start,
                        fa.fetch_region_upper(&region.contig_name, fetch_start, fetch_end)?,
                    ),
                    _ => (region.start, Vec::new()),
                };

                if chunk_len > 1 {
                    let counts: Vec<(u64, u64)> = states
                        .par_iter_mut()
                        .zip(writers.par_iter_mut())
                        .enumerate()
                        .map(|(slot, (st, wr))| -> Result<(u64, u64)> {
                            let mut rb_n = 0u64;
                            let mut var_n = 0u64;
                            for tile_group in tiles.chunks(tuning.flush_tile_stride) {
                                let est_records: usize = tile_group
                                    .iter()
                                    .map(|(_, bufs)| {
                                        bufs[slot].ref_blocks.len() + bufs[slot].variants.len()
                                    })
                                    .sum();
                                if est_records == 0 {
                                    continue;
                                }
                                let (_, encoded) = encode_vcf_bgzf_stream_with_index(
                                    config.compression_level,
                                    est_records,
                                    track_index,
                                    |sink| {
                                        let mut itoa_buf = itoa::Buffer::new();
                                        let mut ryu_buf = ryu::Buffer::new();
                                        let mut total = 0usize;
                                        process_sample_tiles(
                                            st,
                                            tile_group,
                                            slot,
                                            tile_size,
                                            &region.contig_name,
                                            fasta.as_ref(),
                                            fasta_start,
                                            &fasta_slice,
                                            |item| {
                                                total += 1;
                                                emit_export_record(
                                                    sink,
                                                    &region.contig_name,
                                                    item,
                                                    styles[slot],
                                                    &mut itoa_buf,
                                                    &mut ryu_buf,
                                                    &mut rb_n,
                                                    &mut var_n,
                                                )
                                            },
                                        )?;
                                        Ok(total)
                                    },
                                )?;
                                wr.write_encoded_window(&region.contig_name, &encoded)?;
                            }
                            Ok((rb_n, var_n))
                        })
                        .collect::<Result<Vec<_>>>()?;
                    for (rb_n, var_n) in counts {
                        stats.total_ref_blocks += rb_n;
                        stats.total_variants += var_n;
                    }
                } else {
                    let est_records: usize = tiles
                        .iter()
                        .map(|(_, bufs)| bufs[0].ref_blocks.len() + bufs[0].variants.len())
                        .sum();
                    let mut items: Vec<ExportRecordRef<'_>> = Vec::with_capacity(est_records);
                    process_sample_tiles(
                        &mut states[0],
                        &tiles,
                        0,
                        tile_size,
                        &region.contig_name,
                        fasta.as_ref(),
                        fasta_start,
                        &fasta_slice,
                        |item| {
                            items.push(item);
                            Ok(())
                        },
                    )?;
                    if !items.is_empty() {
                        let slice_count = num_threads
                            .min(items.len().div_ceil(SINGLE_SAMPLE_SLICE_MIN_RECORDS))
                            .max(1);
                        let slice_len = items.len().div_ceil(slice_count);
                        let encoded_chunks: Vec<(EncodedWindowChunk, u64, u64)> = items
                            .par_chunks(slice_len)
                            .map(|slice| {
                                encode_record_refs_slice(
                                    slice,
                                    &region.contig_name,
                                    styles[0],
                                    config.compression_level,
                                    track_index,
                                )
                            })
                            .collect::<Result<Vec<_>>>()?;
                        for (encoded, rb_n, var_n) in encoded_chunks {
                            stats.total_ref_blocks += rb_n;
                            stats.total_variants += var_n;
                            writers[0].write_encoded_window(&region.contig_name, &encoded)?;
                        }
                    }
                }

                if config.verbose {
                    eprintln!(
                        "[globster export] region {}/{} ({}:{}-{}) | chunk {} samples | {} ref_blocks, {} variants",
                        r_idx + 1,
                        regions.len(),
                        region.contig_name,
                        region.start,
                        region.end,
                        chunk_len,
                        stats.total_ref_blocks,
                        stats.total_variants,
                    );
                }
            }

            if let Some(ref last_contig) = cur_contig {
                stats.total_ref_blocks += flush_pending_refs(
                    &mut states,
                    &mut writers,
                    last_contig,
                    &styles,
                    config.compression_level,
                    track_index,
                )?;
            }

            let idx_paths: Vec<Option<PathBuf>> = writers
                .into_par_iter()
                .map(|wr| wr.finish_with_index())
                .collect::<Result<Vec<_>>>()?;

            stats.output_paths.extend(output_paths);
            for idx_p in idx_paths.into_iter().flatten() {
                stats.index_paths.push(idx_p);
            }
        }
    }

    if config.verbose {
        eprintln!(
            "[globster export] finished {} samples in {:.2}s",
            stats.num_samples,
            start_total.elapsed().as_secs_f64()
        );
    }
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schema::{REF_FLAG_HAPLOID, REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT, REF_FLAG_PHASED};
    use crate::writer::compress_bgzf_chunk_with_level;
    use std::io::Write;
    use tempfile::tempdir;

    fn build_test_fai(fasta_bytes: &[u8]) -> String {
        // Parses a simple multi-contig plain FASTA string with uniform line lengths per contig
        let mut out = String::new();
        let mut pos = 0usize;
        while pos < fasta_bytes.len() {
            if fasta_bytes[pos] == b'>' {
                let nl = fasta_bytes[pos..].iter().position(|&b| b == b'\n').unwrap();
                let name = std::str::from_utf8(&fasta_bytes[pos + 1..pos + nl])
                    .unwrap()
                    .trim();
                pos += nl + 1;
                let data_offset = pos;
                let mut total_bases = 0u64;
                let mut line_bases = None;
                let mut line_width = None;
                while pos < fasta_bytes.len() && fasta_bytes[pos] != b'>' {
                    let line_end_rel = fasta_bytes[pos..]
                        .iter()
                        .position(|&b| b == b'\n')
                        .map(|p| p + 1)
                        .unwrap_or(fasta_bytes.len() - pos);
                    let raw_line = &fasta_bytes[pos..pos + line_end_rel];
                    let base_count = raw_line
                        .iter()
                        .filter(|&&b| b != b'\n' && b != b'\r')
                        .count() as u64;
                    if line_bases.is_none() && base_count > 0 {
                        line_bases = Some(base_count);
                        line_width = Some(raw_line.len() as u64);
                    }
                    total_bases += base_count;
                    pos += line_end_rel;
                }
                let lb = line_bases.unwrap_or(1);
                let lw = line_width.unwrap_or(1);
                out.push_str(&format!("{name}\t{total_bases}\t{data_offset}\t{lb}\t{lw}\n"));
            } else {
                pos += 1;
            }
        }
        out
    }

    #[test]
    fn test_indexed_fasta_plain_multiline_and_crlf() -> Result<()> {
        let dir = tempdir()?;
        let fa_path = dir.path().join("ref.fa");
        let fai_path = dir.path().join("ref.fa.fai");
        let fa_bytes = b">chr1\r\nacgtA\r\nCGTac\r\nGT\r\n>chr2\nttggcc\naa\n";
        fs::write(&fa_path, fa_bytes)?;
        fs::write(&fai_path, build_test_fai(fa_bytes))?;

        let fa = IndexedFasta::open(&fa_path)?;
        assert_eq!(fa.contig_length("chr1"), Some(12));
        assert_eq!(fa.contig_length("chr2"), Some(8));
        assert_eq!(fa.fetch_region_upper("chr1", 1, 12)?, b"ACGTACGTACGT");
        assert_eq!(fa.fetch_region_upper("chr1", 4, 9)?, b"TACGTA");
        assert_eq!(fa.fetch_region_upper("chr2", 3, 100)?, b"GGCCAA");
        assert!(fa.fetch_region_upper("chrMissing", 1, 1).is_err());
        Ok(())
    }

    #[test]
    fn test_indexed_fasta_bgzf_with_gzi() -> Result<()> {
        let dir = tempdir()?;
        let fa_gz_path = dir.path().join("ref.fa.gz");
        let fai_path = dir.path().join("ref.fa.gz.fai");
        let gzi_path = dir.path().join("ref.fa.gz.gzi");

        let seq1 = b"ACGTACGTAC";
        let seq2 = b"TTTTGGGG";
        let raw_fa = b">chr1\nACGTACGTAC\n>chr2\nTTTTGGGG\n";
        let fai_str = build_test_fai(raw_fa);
        fs::write(&fai_path, fai_str)?;

        // Write two separate BGZF blocks and record a GZI entry for the second block
        let part1 = b">chr1\nACGTACGTAC\n";
        let part2 = b">chr2\nTTTTGGGG\n";
        let comp1 = compress_bgzf_chunk_with_level(part1, 4)?;
        let comp2 = compress_bgzf_chunk_with_level(part2, 4)?;
        let mut f = File::create(&fa_gz_path)?;
        f.write_all(&comp1)?;
        f.write_all(&comp2)?;
        f.write_all(&crate::writer::BGZF_EOF_BLOCK)?;
        f.flush()?;

        let gzi = bgzf::gzi::Index::from(vec![(comp1.len() as u64, part1.len() as u64)]);
        bgzf::gzi::fs::write(&gzi_path, &gzi)?;

        let fa = IndexedFasta::open(&fa_gz_path)?;
        assert_eq!(fa.fetch_region_upper("chr1", 1, 10)?, seq1);
        assert_eq!(fa.fetch_region_upper("chr2", 2, 7)?, &seq2[1..7]);
        Ok(())
    }

    #[test]
    fn test_format_ref_block_variants() {
        let mut itoa_buf = itoa::Buffer::new();
        let mut out = Vec::new();

        // Canonical MedDp
        let rb_med = RefBlock::new_full(
            1,
            500,
            32,
            25,
            60,
            600,
            50,
            0,
            FilterStatus::Pass,
            None,
        );
        format_ref_block_line("chr1", &rb_med, b'A', RefFormatStyle::MedDp, &mut itoa_buf, &mut out);
        assert_eq!(
            String::from_utf8(out.clone()).unwrap(),
            "chr1\t1\t.\tA\t<*>\t0\t.\tEND=500\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:25:32:0,60,600\n"
        );

        // Haploid missing with PS and LowQual
        out.clear();
        let rb_hap = RefBlock::new_with_pl00(
            100,
            150,
            0,
            0,
            0,
            0,
            0,
            0,
            REF_FLAG_HAPLOID | REF_FLAG_MISSING_GT,
            FilterStatus::LowQual,
            Some(100),
        );
        format_ref_block_line("chrX", &rb_hap, b'C', RefFormatStyle::MinDp, &mut itoa_buf, &mut out);
        assert_eq!(
            String::from_utf8(out.clone()).unwrap(),
            "chrX\t100\t.\tC\t<*>\t0\tLowQual\tEND=150\tGT:GQ:MIN_DP:PL:PS\t.:.:0:0,0:100\n"
        );

        // Phased RefCall with dp != min_dp under MinDp style promotes to GT:DP:GQ:MIN_DP:PL
        out.clear();
        let rb_phased = RefBlock::new_with_pl00(
            200,
            250,
            40,
            18,
            1,
            55,
            500,
            45,
            REF_FLAG_PHASED | REF_FLAG_HAS_GQ,
            FilterStatus::RefCall,
            None,
        );
        format_ref_block_line("chr1", &rb_phased, b'G', RefFormatStyle::MinDp, &mut itoa_buf, &mut out);
        assert_eq!(
            String::from_utf8(out.clone()).unwrap(),
            "chr1\t200\t.\tG\t<*>\t0\tRefCall\tEND=250\tGT:DP:GQ:MIN_DP:PL\t0|0:40:45:18:1,55,500\n"
        );

        // Default DeepVariant header with MED_DP declared but dp == min_dp emits GT:GQ:MIN_DP:PL (does not fabricate MED_DP)
        out.clear();
        let rb_flat_med = RefBlock::new_full(
            300,
            350,
            25,
            25,
            60,
            600,
            50,
            0,
            FilterStatus::Pass,
            None,
        );
        format_ref_block_line("chr1", &rb_flat_med, b'T', RefFormatStyle::MedDp, &mut itoa_buf, &mut out);
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "chr1\t300\t.\tT\t<*>\t0\t.\tEND=350\tGT:GQ:MIN_DP:PL\t0/0:50:25:0,60,600\n"
        );
    }

    #[test]
    fn test_format_raw_vcf_header_lines_restores_missing_tags_only_when_needed() {
        let minimal = vec![
            "##fileformat=VCFv4.2".to_string(),
            "##contig=<ID=chr1,length=1000>".to_string(),
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1".to_string(),
        ];
        let restored = String::from_utf8(format_raw_vcf_header_lines(&minimal, "S1")).unwrap();
        let lines: Vec<&str> = restored.lines().collect();
        assert_eq!(lines[0], "##fileformat=VCFv4.2");
        assert_eq!(lines[1], "##contig=<ID=chr1,length=1000>");
        assert!(lines[2].starts_with("##FILTER=<ID=LowQual,"));
        assert!(lines[3].starts_with("##FORMAT=<ID=VAF,"));
        assert!(lines[4].starts_with("##ALT=<ID=*,"));
        assert_eq!(
            lines[5],
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
        );

        let complete = vec![
            "##fileformat=VCFv4.2".to_string(),
            "##FILTER=<ID=LowQual,Description=\"custom\">".to_string(),
            "##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"custom\">".to_string(),
            "##ALT=<ID=*,Description=\"custom\">".to_string(),
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1".to_string(),
        ];
        let exact = String::from_utf8(format_raw_vcf_header_lines(&complete, "S1")).unwrap();
        assert_eq!(exact, format!("{}\n", complete.join("\n")));
    }

    #[test]
    fn test_format_variant_record_line() {
        let mut itoa_buf = itoa::Buffer::new();
        let mut ryu_buf = ryu::Buffer::new();
        let mut out = Vec::new();

        let rec = VariantRecord {
            pos: 1000,
            qual: 55.25,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            payload: crate::schema::VariantPayload::from_parts(
                crate::compact_slice![AlleleBytes::from_slice(b"G")],
                CompactSlice::from_slice(&[15, 15, 0]),
                CompactSlice::from_slice(&[0.5, 0.0]),
                CompactSlice::from_slice(&[500, 0, 480, 550, 520, 990]),
            ),
            gt: [GenotypeAllele::allele(0), GenotypeAllele::allele(1)],
            phased: true,
            gq: 48,
            dp: 30,
            min_dp: Some(25),
            ps: Some(900),
        };
        format_variant_record_line("chr1", &rec, &mut itoa_buf, &mut ryu_buf, &mut out);
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "chr1\t1000\t.\tA\tG,<*>\t55.25\tPASS\t.\tGT:GQ:DP:MIN_DP:AD:VAF:PS:PL\t0|1:48:30:25:15,15,0:0.5,0:900:500,0,480,550,520,990\n"
        );
    }

    #[test]
    fn test_cross_tile_stitching_and_spanning_dedup() -> Result<()> {
        let dir = tempdir()?;
        let fa_path = dir.path().join("ref.fa");
        let fai_path = dir.path().join("ref.fa.fai");
        // Contig length 20: tile 0 is 1..=10, tile 1 is 11..=20
        let raw_fa = b">chr1\nACGTACGTACTTTTGGGGAA\n";
        fs::write(&fa_path, raw_fa)?;
        fs::write(&fai_path, build_test_fai(raw_fa))?;
        let fasta = IndexedFasta::open(&fa_path)?;

        let rb_t0 = RefBlock::new_full(1, 5, 30, 25, 60, 600, 50, 0, FilterStatus::Pass, None);
        let del_span = VariantRecord {
            pos: 6,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"CGTACTTT"), // 6..=13 spans tile 0->1
            payload: crate::schema::VariantPayload::from_parts(
                crate::compact_slice![AlleleBytes::from_slice(b"C")],
                CompactSlice::from_slice(&[15, 15, 0]),
                CompactSlice::from_slice(&[0.5, 0.0]),
                CompactSlice::from_slice(&[500, 0, 480, 550, 520, 990]),
            ),
            gt: [GenotypeAllele::allele(0), GenotypeAllele::allele(1)],
            phased: false,
            gq: 50,
            dp: 30,
            min_dp: None,
            ps: None,
        };
        let rb_t0_tail = RefBlock::new_full(9, 10, 30, 25, 60, 600, 50, 0, FilterStatus::Pass, None);
        let rb_t1_head = RefBlock::new_full(11, 20, 30, 25, 60, 600, 50, 0, FilterStatus::Pass, None);

        let mut buf0 = PackedWindowBuffer::new();
        buf0.ref_blocks.push(rb_t0);
        buf0.ref_blocks.push(rb_t0_tail);
        buf0.variants.push(del_span.clone());

        let mut buf1 = PackedWindowBuffer::new();
        buf1.variants.push(del_span);
        buf1.ref_blocks.push(rb_t1_head);

        let mut state = SampleContigState::default();
        let mut out_items: Vec<(bool, u32, u32, u8)> = Vec::new();

        // Simulate macro-region 0 (bases 1..=10) then macro-region 1 (bases 11..=20)
        // Notice rb_t0_tail starts at pos 9 in macro-region 0 ('A') and stitches with rb_t1_head (11..=20) in macro-region 1!
        let tiles_mr0 = vec![(0u32, vec![buf0])];
        let slice0 = fasta.fetch_region_upper("chr1", 1, 10)?;
        process_sample_tiles(
            &mut state,
            &tiles_mr0,
            0,
            10,
            "chr1",
            Some(&fasta),
            1,
            &slice0,
            |item| {
                out_items.push(match item {
                    ExportRecordRef::Ref(rb, b) => (true, rb.start, rb.end, b),
                    ExportRecordRef::Var(v) => (false, v.pos, v.end_pos(), 0),
                });
                Ok(())
            },
        )?;

        let tiles_mr1 = vec![(1u32, vec![buf1])];
        let slice1 = fasta.fetch_region_upper("chr1", 11, 20)?;
        process_sample_tiles(
            &mut state,
            &tiles_mr1,
            0,
            10,
            "chr1",
            Some(&fasta),
            11,
            &slice1,
            |item| {
                out_items.push(match item {
                    ExportRecordRef::Ref(rb, b) => (true, rb.start, rb.end, b),
                    ExportRecordRef::Var(v) => (false, v.pos, v.end_pos(), 0),
                });
                Ok(())
            },
        )?;
        if let Some((rb, b)) = state.pending_ref.take() {
            out_items.push((true, rb.start, rb.end, b));
        }

        // Expect exactly 3 records: Ref(1..=5, 'A'), Var(6..=13), Ref(9..=20, 'A')
        assert_eq!(
            out_items,
            vec![(true, 1, 5, b'A'), (false, 6, 13, 0), (true, 9, 20, b'A')]
        );
        Ok(())
    }

    #[test]
    fn test_plan_export_tuning_respects_budget_and_fd_limit() {
        const GIB: u64 = 1024 * 1024 * 1024;
        let tile = 131_072u32;
        let macro_sz = 33_554_432u32;

        // HPC uncapped: 256-sample batch, high FD limit -> 256 writers, 2 MiB bp regions (16 tiles)
        let hpc = plan_export_tuning(256, tile, macro_sz, None, Some(4096));
        assert_eq!(hpc.max_open_writers, 256);
        assert_eq!(hpc.export_region_size, 2_097_152);
        assert_eq!(hpc.flush_tile_stride, DEFAULT_FLUSH_TILE_STRIDE);

        // macOS default ulimit -n = 256 -> fd_cap = 192 writers
        let mac = plan_export_tuning(256, tile, macro_sz, None, Some(256));
        assert_eq!(mac.max_open_writers, 192);
        assert_eq!(mac.export_region_size, 2_752_512);

        // 38 GiB budget (e.g. 800 samples in 256-sample batches) -> 256 writers, 4 MiB bp regions
        let b38 = plan_export_tuning(256, tile, macro_sz, Some(38 * GIB), Some(4096));
        assert_eq!(b38.max_open_writers, 256);
        assert_eq!(b38.export_region_size, 4_194_304);

        // 16 GiB budget -> 227 writers
        let b16 = plan_export_tuning(256, tile, macro_sz, Some(16 * GIB), Some(4096));
        assert_eq!(b16.max_open_writers, 227);
        assert_eq!(b16.export_region_size, 4_718_592);

        // 4 GiB tight budget -> 56 writers
        let b4 = plan_export_tuning(256, tile, macro_sz, Some(4 * GIB), Some(4096));
        assert_eq!(b4.max_open_writers, 56);
        assert_eq!(b4.export_region_size, 9_568_256);

        // 1 GiB very tight budget -> 14 writers
        let b1 = plan_export_tuning(256, tile, macro_sz, Some(GIB), Some(4096));
        assert_eq!(b1.max_open_writers, 14);
        assert_eq!(b1.export_region_size, 9_568_256);

        // Single-sample export -> 1 writer, capped at 8 MiB bp (64 tiles)
        let single = plan_export_tuning(1, tile, macro_sz, None, Some(4096));
        assert_eq!(single.max_open_writers, 1);
        assert_eq!(single.export_region_size, 8_388_608);
    }

    #[test]
    fn test_compute_tile_ref_fetch_span() {
        let mut empty_buf = PackedWindowBuffer::new();
        empty_buf.variants.push(VariantRecord {
            pos: 500,
            qual: 30.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            payload: crate::schema::VariantPayload::from_parts(
                crate::compact_slice![AlleleBytes::from_slice(b"G")],
                CompactSlice::from_slice(&[10, 10, 0]),
                CompactSlice::from_slice(&[0.5, 0.0]),
                CompactSlice::from_slice(&[300, 0, 290, 350, 340, 900]),
            ),
            gt: [GenotypeAllele::allele(0), GenotypeAllele::allele(1)],
            phased: false,
            gq: 30,
            dp: 20,
            min_dp: None,
            ps: None,
        });
        let tiles_var_only = vec![(0, vec![empty_buf])];
        assert_eq!(compute_tile_ref_fetch_span(&tiles_var_only, 1, 1000), None);

        // Includes one RefBlock starting before region_start (excluded from span; handled by lookup fallback)
        // and two inside [500, 1500].
        let mut mixed_buf = PackedWindowBuffer::new();
        mixed_buf
            .ref_blocks
            .push(RefBlock::new_full(100, 600, 30, 25, 60, 600, 50, 0, FilterStatus::Pass, None));
        mixed_buf
            .ref_blocks
            .push(RefBlock::new_full(605, 800, 30, 25, 60, 600, 50, 0, FilterStatus::Pass, None));
        mixed_buf
            .ref_blocks
            .push(RefBlock::new_full(1200, 1400, 30, 25, 60, 600, 50, 0, FilterStatus::Pass, None));
        let tiles_mixed = vec![(0, vec![mixed_buf])];
        assert_eq!(
            compute_tile_ref_fetch_span(&tiles_mixed, 500, 1500),
            Some((605, 1200))
        );
    }
}
