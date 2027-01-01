use std::cell::RefCell;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result, anyhow, bail};
use noodles::bgzf;
use noodles::core::Position;
use noodles::csi::{
    self,
    binning_index::index::{
        Header as IndexHeader,
        header::{Builder as IndexHeaderBuilder, ReferenceSequenceNames},
        reference_sequence::{bin::Chunk, index::BinnedIndex},
    },
};
use noodles::tabix;

use crate::genotyper::{
    ExtraInfoFlags, FilterConfig, FormatAggregator, MergedSiteRecord, NoCallReason, SOA_FT_MISSING,
    SampleColumns, SiteFilter, VariantIdMode, for_each_genotyped_site_slice_indexed,
};
use crate::index::{ContigInfo, SampleCallerProvenance};
use crate::ploidy::ContigPloidyContext;
use crate::schema::{FilterStatus, GenotypeAllele, PackedWindowBuffer};
use crate::unifier::{UnifiedSite, UnifiedWindow};

/// Output file format for the merged population dataset, auto-detected from the file extension.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    /// BGZF-compressed VCF v4.2 / v4.5 text (`.vcf.gz` / `.bgz`).
    VcfBgzf,
    /// BGZF-compressed binary BCF v2.2 (`.bcf`).
    Bcf,
}

impl OutputFormat {
    /// Detects the output format from the file path extension (`.bcf` or `.vcf.gz`/`.bgz`).
    pub fn from_path(path: &Path) -> Result<Self> {
        let s = path.to_string_lossy();
        if s.ends_with(".bcf") {
            Ok(Self::Bcf)
        } else if s.ends_with(".gz") || s.ends_with(".bgz") {
            Ok(Self::VcfBgzf)
        } else {
            bail!(
                "uncompressed VCF output '{}' is not supported; use .vcf.gz / .bgz (with --compression-level 0 if uncompressed BGZF is desired) or .bcf",
                path.display()
            );
        }
    }
}

/// Format for on-the-fly population VCF/BCF index generation alongside `.vcf.gz` / `.bgz` / `.bcf` output.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OutputIndexFormat {
    /// Generate a Tabix (`.tbi`) index alongside `.vcf.gz` output (default; automatically uses `.csi` for `.bcf`).
    #[default]
    Tbi,
    /// Generate a Coordinate-Sorted Index (`.csi`) alongside `.vcf.gz` or `.bcf` output (supports contigs > 512 Mb).
    Csi,
    /// Do not generate an index file.
    None,
}

/// Per-record coordinate and worker-local BGZF virtual-offset span within an encoded Micro-Window.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WindowIndexEntry {
    /// 1-based inclusive start coordinate on the contig (`POS`).
    pub start_pos: u32,
    /// 1-based inclusive end coordinate on the contig (`POS + REF.len() - 1`).
    pub end_pos: u32,
    /// Virtual position at the start of the record relative to the window's BGZF buffer (`0`).
    pub local_start_vpos: bgzf::VirtualPosition,
    /// Virtual position immediately after the record relative to the window's BGZF buffer (`0`).
    pub local_end_vpos: bgzf::VirtualPosition,
}

/// Pre-encoded (and optionally BGZF-compressed) Micro-Window buffer plus worker-local index entries.
#[derive(Debug, Clone, Default)]
pub struct EncodedWindowChunk {
    pub bytes: Vec<u8>,
    pub index_entries: Vec<WindowIndexEntry>,
}

/// Shifts a worker-local BGZF `VirtualPosition` by `base_compressed_offset` (the byte offset
/// in the final `.vcf.gz` file where the worker's compressed window chunk is concatenated).
#[inline]
pub fn shift_virtual_position(
    local_vpos: bgzf::VirtualPosition,
    base_compressed_offset: u64,
) -> Result<bgzf::VirtualPosition> {
    let global_compressed = base_compressed_offset
        .checked_add(local_vpos.compressed())
        .context("BGZF compressed offset overflow")?;
    bgzf::VirtualPosition::try_from((global_compressed, local_vpos.uncompressed()))
        .context("BGZF virtual position overflow (> 256 TiB)")
}

const DEFAULT_CSI_MIN_SHIFT: u8 = 14;
const DEFAULT_CSI_DEPTH: u8 = 5;
const CSI_DEPTH_5_MAX_CONTIG_LEN: u32 = 1 << 29;

fn build_csi_indexer_for_contigs(
    contigs: &[ContigInfo],
) -> csi::binning_index::Indexer<BinnedIndex> {
    let fits_default_depth = !contigs.is_empty()
        && contigs
            .iter()
            .all(|c| c.length.is_some_and(|len| len <= CSI_DEPTH_5_MAX_CONTIG_LEN));
    if fits_default_depth {
        csi::binning_index::Indexer::new(DEFAULT_CSI_MIN_SHIFT, DEFAULT_CSI_DEPTH)
            .unwrap_or_default()
    } else {
        // (14, 6) covers positions up to 2^32 (4,294,967,296 > u32::MAX) on 64-bit targets;
        // fall back to (13, 6) (2^31) on 32-bit targets.
        csi::binning_index::Indexer::new(DEFAULT_CSI_MIN_SHIFT, 6)
            .or_else(|| csi::binning_index::Indexer::new(13, 6))
            .unwrap_or_default()
    }
}

enum OnTheFlyIndexer {
    Tbi {
        path: PathBuf,
        indexer: tabix::index::Indexer,
    },
    Csi {
        path: PathBuf,
        header: IndexHeader,
        reference_sequence_names: ReferenceSequenceNames,
        indexer: csi::binning_index::Indexer<BinnedIndex>,
        last_contig: Option<(String, usize)>,
    },
}

impl OnTheFlyIndexer {
    fn new(
        output_vcf_path: &Path,
        format: OutputIndexFormat,
        contigs: &[ContigInfo],
    ) -> Option<Self> {
        match format {
            OutputIndexFormat::None => None,
            OutputIndexFormat::Tbi => {
                let mut os = output_vcf_path.as_os_str().to_os_string();
                os.push(".tbi");
                let mut indexer = tabix::index::Indexer::default();
                indexer.set_header(IndexHeaderBuilder::vcf().build());
                Some(Self::Tbi {
                    path: PathBuf::from(os),
                    indexer,
                })
            }
            OutputIndexFormat::Csi => {
                let mut os = output_vcf_path.as_os_str().to_os_string();
                os.push(".csi");
                let mut reference_sequence_names = ReferenceSequenceNames::new();
                for contig in contigs {
                    reference_sequence_names.insert(contig.name.as_bytes().to_vec().into());
                }
                Some(Self::Csi {
                    path: PathBuf::from(os),
                    header: IndexHeaderBuilder::vcf().build(),
                    reference_sequence_names,
                    indexer: build_csi_indexer_for_contigs(contigs),
                    last_contig: None,
                })
            }
        }
    }

    fn add_record(
        &mut self,
        contig_name: &str,
        start_1based: u32,
        end_1based: u32,
        chunk: Chunk,
    ) -> Result<()> {
        let start = Position::try_from(start_1based.max(1) as usize)
            .map_err(|e| anyhow!("invalid index start position {}: {}", start_1based, e))?;
        let end = Position::try_from(end_1based.max(start_1based.max(1)) as usize)
            .map_err(|e| anyhow!("invalid index end position {}: {}", end_1based, e))?;

        match self {
            Self::Tbi { indexer, .. } => {
                indexer
                    .add_record(contig_name, start, end, chunk)
                    .with_context(|| {
                        format!(
                            "failed adding record {}:{}..={} to Tabix indexer",
                            contig_name, start_1based, end_1based
                        )
                    })?;
            }
            Self::Csi {
                reference_sequence_names,
                indexer,
                last_contig,
                ..
            } => {
                let ref_seq_id = if let Some((last_name, id)) = last_contig
                    && last_name == contig_name
                {
                    *id
                } else {
                    let (id, _) =
                        reference_sequence_names.insert_full(contig_name.as_bytes().to_vec().into());
                    *last_contig = Some((contig_name.to_string(), id));
                    id
                };
                indexer
                    .add_record(Some((ref_seq_id, start, end, true)), chunk)
                    .with_context(|| {
                        format!(
                            "failed adding record {}:{}..={} to CSI indexer",
                            contig_name, start_1based, end_1based
                        )
                    })?;
            }
        }
        Ok(())
    }

    fn finish(self) -> Result<PathBuf> {
        match self {
            Self::Tbi { path, indexer } => {
                let index = indexer.build();
                tabix::fs::write(&path, &index).with_context(|| {
                    format!("failed to write on-the-fly Tabix index {}", path.display())
                })?;
                Ok(path)
            }
            Self::Csi {
                path,
                mut header,
                reference_sequence_names,
                indexer,
                ..
            } => {
                let ref_count = reference_sequence_names.len();
                *header.reference_sequence_names_mut() = reference_sequence_names;
                let index = indexer.set_header(header).build(ref_count);
                csi::fs::write(&path, &index).with_context(|| {
                    format!("failed to write on-the-fly CSI index {}", path.display())
                })?;
                Ok(path)
            }
        }
    }
}

/// Standard 28-byte empty BGZF block marking End-Of-File per SAM/BAM/BGZF specification (§ 4.1.2).
pub const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Optional header metadata controlling provenance lines, opt-in `INFO`, `FORMAT/RNC`, and VCF v4.5 Local Alleles.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct HeaderMetadata {
    pub extra_header_lines: Vec<String>,
    pub extra_info: ExtraInfoFlags,
    pub emit_rnc: bool,
    pub local_alleles: bool,
}

fn escape_vcf_header_quoted(val: &str) -> String {
    let mut out = String::with_capacity(val.len());
    for ch in val.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '"' => out.push_str("\\\""),
            _ => out.push(ch),
        }
    }
    out
}

/// Builds GLobster version/config and heterogeneity-safe caller provenance header lines
/// from per-sample input gVCF provenance (`##DeepVariant_*`, `##reference`).
///
/// Emits top-level caller headers when all samples share a single profile, or compact
/// aggregate `##GLobster_input_profile=<ID=P...,Count=...>` summary lines when heterogeneous.
pub fn build_cohort_provenance_lines(
    samples: &[SampleCallerProvenance],
    filter_config: &FilterConfig,
) -> Vec<String> {
    let mut lines = Vec::new();
    lines.push(format!("##GLobster_version={}", env!("CARGO_PKG_VERSION")));
    lines.push(format!(
        "##GLobster_config=min_qual={};min_aq={};min_dp={};min_call_rate={};max_homopolymer_alleles={};spanning_deletions={};min_sample_dp={};min_sample_gq={};rnc={};info={};id_mode={};local_alleles={}",
        filter_config.min_qual,
        filter_config.min_aq,
        filter_config.min_dp,
        filter_config.min_call_rate,
        filter_config.max_homopolymer_alleles,
        filter_config.spanning_deletions,
        filter_config.min_sample_dp,
        filter_config.min_sample_gq,
        filter_config.emit_rnc,
        filter_config.extra_info.format_list(),
        filter_config.id_mode.as_cli_str(),
        filter_config.local_alleles,
    ));

    if samples.is_empty() {
        return lines;
    }

    let mut profiles: Vec<&SampleCallerProvenance> = Vec::new();
    let mut counts: Vec<usize> = Vec::new();

    for prov in samples {
        if let Some(pos) = profiles.iter().position(|p| *p == prov) {
            counts[pos] += 1;
        } else {
            profiles.push(prov);
            counts.push(1);
        }
    }

    let mut distinct_refs: Vec<&str> = Vec::new();
    for p in &profiles {
        if let Some(r) = p.get("reference")
            && !distinct_refs.contains(&r)
        {
            distinct_refs.push(r);
        }
    }
    if distinct_refs.len() > 1 {
        eprintln!(
            "[globster] Warning: conflicting ##reference headers across input gVCFs ({})",
            distinct_refs.join(" vs ")
        );
    }

    if profiles.len() == 1 {
        for (k, v) in &profiles[0].entries {
            lines.push(format!("##{k}={v}"));
        }
        return lines;
    }

    for (idx, (prov, count)) in profiles.iter().zip(counts.iter()).enumerate() {
        let pid = format!("P{}", idx + 1);
        let mut line = format!("##GLobster_input_profile=<ID={pid},Count={count}");
        if prov.is_empty() {
            line.push_str(",Caller=\"unknown\"");
        } else {
            for (k, v) in &prov.entries {
                line.push(',');
                line.push_str(k);
                line.push_str("=\"");
                line.push_str(&escape_vcf_header_quoted(v));
                line.push('"');
            }
        }
        line.push('>');
        lines.push(line);
    }

    lines
}

/// Generates the complete population VCF v4.5 header bytes for the cohort using default metadata.
pub fn format_vcf_header(contigs: &[ContigInfo], sample_names: &[String]) -> Vec<u8> {
    format_vcf_header_with_metadata(contigs, sample_names, &HeaderMetadata::default())
}

/// Generates the complete population VCF v4.5 header bytes for the cohort with provenance,
/// opt-in `INFO`, and optional `FORMAT/RNC` declarations.
pub fn format_vcf_header_with_metadata(
    contigs: &[ContigInfo],
    sample_names: &[String],
    metadata: &HeaderMetadata,
) -> Vec<u8> {
    let mut out = Vec::with_capacity(2048 + sample_names.len() * 24 + metadata.extra_header_lines.len() * 64);
    if metadata.local_alleles {
        out.extend_from_slice(b"##fileformat=VCFv4.5\n");
    } else {
        out.extend_from_slice(b"##fileformat=VCFv4.2\n");
    }
    out.extend_from_slice(b"##source=GLobster\n");
    for line in &metadata.extra_header_lines {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if !trimmed.is_empty() {
            out.extend_from_slice(trimmed.as_bytes());
            out.push(b'\n');
        }
    }
    out.extend_from_slice(b"##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    out.extend_from_slice(
        b"##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference or no alternate alleles are called\">\n",
    );
    out.extend_from_slice(
        b"##FILTER=<ID=LowQual,Description=\"Variant quality is below minimum threshold or no sample passed filter\">\n",
    );
    out.extend_from_slice(
        b"##FILTER=<ID=LowDP,Description=\"Combined read depth across samples is below minimum threshold\">\n",
    );
    out.extend_from_slice(
        b"##FILTER=<ID=LowCallRate,Description=\"Fraction of samples with called genotypes is below minimum threshold\">\n",
    );
    out.extend_from_slice(
        b"##FILTER=<ID=Homopolymer,Description=\"Homopolymer indel site with multiple single-base repeat length alleles\">\n",
    );
    out.extend_from_slice(
        b"##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Combined depth across samples\">\n",
    );
    out.extend_from_slice(
        b"##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of samples with data\">\n",
    );
    out.extend_from_slice(
        b"##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">\n",
    );
    out.extend_from_slice(
        b"##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">\n",
    );
    out.extend_from_slice(
        b"##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency for each ALT allele in the same order as listed\">\n",
    );
    out.extend_from_slice(
        b"##INFO=<ID=AQ,Number=A,Type=Integer,Description=\"Allele quality score for each ALT allele in the same order as listed\">\n",
    );
    out.extend_from_slice(
        b"##INFO=<ID=UNCALLED,Number=.,Type=String,Description=\"Uncalled candidate alternate alleles pruned from ALT\">\n",
    );
    if metadata.extra_info.contains(ExtraInfoFlags::MAF) {
        out.extend_from_slice(
            b"##INFO=<ID=MAF,Number=1,Type=Float,Description=\"Minor allele frequency across REF and ALT alleles\">\n",
        );
    }
    if metadata.extra_info.contains(ExtraInfoFlags::F_MISSING) {
        out.extend_from_slice(
            b"##INFO=<ID=F_MISSING,Number=1,Type=Float,Description=\"Fraction of eligible samples with missing genotypes\">\n",
        );
    }
    if metadata.extra_info.contains(ExtraInfoFlags::AC_HOM) {
        out.extend_from_slice(
            b"##INFO=<ID=AC_Hom,Number=A,Type=Integer,Description=\"Allele count in homozygous genotypes for each ALT allele\">\n",
        );
    }
    if metadata.extra_info.contains(ExtraInfoFlags::AC_HET) {
        out.extend_from_slice(
            b"##INFO=<ID=AC_Het,Number=A,Type=Integer,Description=\"Allele count in heterozygous genotypes for each ALT allele\">\n",
        );
    }
    if metadata.extra_info.contains(ExtraInfoFlags::AC_HEMI) {
        out.extend_from_slice(
            b"##INFO=<ID=AC_Hemi,Number=A,Type=Integer,Description=\"Allele count in hemizygous (haploid) genotypes for each ALT allele\">\n",
        );
    }
    if metadata.extra_info.contains(ExtraInfoFlags::HWE) {
        out.extend_from_slice(
            b"##INFO=<ID=HWE,Number=A,Type=Float,Description=\"Exact Hardy-Weinberg equilibrium two-sided p-value for each ALT allele\">\n",
        );
    }
    if metadata.extra_info.contains(ExtraInfoFlags::EXC_HET) {
        out.extend_from_slice(
            b"##INFO=<ID=ExcHet,Number=A,Type=Float,Description=\"Exact test one-sided p-value for excess heterozygosity for each ALT allele\">\n",
        );
    }
    if metadata.extra_info.contains(ExtraInfoFlags::AB) {
        out.extend_from_slice(
            b"##INFO=<ID=AB,Number=A,Type=Float,Description=\"Mean allelic balance across diploid 0/ALT heterozygous carriers\">\n",
        );
    }
    if metadata.extra_info.contains(ExtraInfoFlags::PASS_AC) {
        out.extend_from_slice(
            b"##INFO=<ID=PASS_AC,Number=A,Type=Integer,Description=\"Allele count in sample genotypes with FT=PASS for each ALT allele\">\n",
        );
    }
    if metadata.extra_info.contains(ExtraInfoFlags::HP) {
        out.extend_from_slice(
            b"##INFO=<ID=HP,Number=1,Type=Integer,Description=\"Maximum number of same-motif 1-bp homopolymer indel alleles across called ALT alleles\">\n",
        );
    }
    out.extend_from_slice(b"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    out.extend_from_slice(
        b"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">\n",
    );
    out.extend_from_slice(b"##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n");
    out.extend_from_slice(
        b"##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">\n",
    );
    if metadata.local_alleles {
        out.extend_from_slice(
            b"##FORMAT=<ID=LAA,Number=.,Type=Integer,Description=\"1-based indices into ALT of the alleles localized for this sample\">\n",
        );
        out.extend_from_slice(
            b"##FORMAT=<ID=LAD,Number=LR,Type=Integer,Description=\"Read depth for each local allele\">\n",
        );
        out.extend_from_slice(
            b"##FORMAT=<ID=LVAF,Number=LA,Type=Float,Description=\"Variant allele fractions for each local ALT allele\">\n",
        );
        out.extend_from_slice(
            b"##FORMAT=<ID=LPL,Number=LG,Type=Integer,Description=\"Phred-scaled genotype likelihoods for local alleles\">\n",
        );
    } else {
        out.extend_from_slice(
            b"##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read depth for each allele\">\n",
        );
        out.extend_from_slice(
            b"##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Variant allele fractions\">\n",
        );
        out.extend_from_slice(
            b"##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods rounded to the closest integer\">\n",
        );
    }
    out.extend_from_slice(
        b"##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Sample genotype filter\">\n",
    );
    out.extend_from_slice(b"##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n");
    if metadata.emit_rnc {
        out.extend_from_slice(
            b"##FORMAT=<ID=RNC,Number=1,Type=String,Description=\"Reason for No Call per allele (. = called, I = input no-call, D = low/zero depth, Q = low GQ, M = missing gVCF data, P = partial span coverage, - = spanning deletion, L = lost/unrepresentable allele, C = conflict, Z = zero ploidy)\">\n",
        );
    }

    let mut itoa_buf = itoa::Buffer::new();
    for contig in contigs {
        out.extend_from_slice(b"##contig=<ID=");
        out.extend_from_slice(contig.name.as_bytes());
        if let Some(len) = contig.length {
            out.extend_from_slice(b",length=");
            out.extend_from_slice(itoa_buf.format(len).as_bytes());
        }
        out.extend_from_slice(b">\n");
    }

    out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in sample_names {
        out.push(b'\t');
        out.extend_from_slice(s.as_bytes());
    }
    out.push(b'\n');
    out
}

#[inline]
fn round_clean_float(val: f32) -> f32 {
    if val == 0.0 {
        return 0.0;
    }
    let raw = val as f64;
    let scale = if raw.abs() < 0.001 {
        1_000_000.0
    } else {
        10_000.0
    };
    ((raw * scale).round() / scale) as f32
}

#[inline]
fn format_clean_float(val: f32, ryu_buf: &mut ryu::Buffer, out: &mut Vec<u8>) {
    if val == 0.0 {
        if val.is_sign_negative() {
            out.extend_from_slice(b"-0");
        } else {
            out.push(b'0');
        }
        return;
    }
    if val == 1.0 {
        out.push(b'1');
        return;
    }
    if val == 0.5 {
        out.extend_from_slice(b"0.5");
        return;
    }
    if (0.001..1.0).contains(&val) {
        let scaled = ((val as f64) * 10_000.0).round() as u32;
        if scaled == 10_000 {
            out.push(b'1');
            return;
        }
        let d0 = (scaled / 1000) as u8;
        let r0 = scaled % 1000;
        let d1 = (r0 / 100) as u8;
        let r1 = r0 % 100;
        let d2 = (r1 / 10) as u8;
        let d3 = (r1 % 10) as u8;
        let buf = [b'0', b'.', b'0' + d0, b'0' + d1, b'0' + d2, b'0' + d3];
        let len = if d3 != 0 {
            6
        } else if d2 != 0 {
            5
        } else if d1 != 0 {
            4
        } else {
            3
        };
        out.extend_from_slice(&buf[..len]);
        return;
    }
    let rounded = round_clean_float(val);
    let s = ryu_buf.format_finite(rounded);
    let s = s.strip_suffix(".0").unwrap_or(s);
    out.extend_from_slice(s.as_bytes());
}

#[inline]
fn format_pvalue_float(val: f32, ryu_buf: &mut ryu::Buffer, out: &mut Vec<u8>) {
    if !val.is_finite() || val <= 0.0 {
        out.push(b'0');
        return;
    }
    if val >= 1.0 {
        out.push(b'1');
        return;
    }
    if val >= 0.001 {
        format_clean_float(val, ryu_buf, out);
        return;
    }
    let formatted = format!("{val:.3e}");
    if let Some((mantissa, exp)) = formatted.split_once('e') {
        let trimmed = mantissa.trim_end_matches('0').trim_end_matches('.');
        out.extend_from_slice(trimmed.as_bytes());
        out.push(b'e');
        out.extend_from_slice(exp.as_bytes());
    } else {
        out.extend_from_slice(formatted.as_bytes());
    }
}

#[inline]
fn format_site_filter(filter: SiteFilter, out: &mut Vec<u8>) {
    if filter.is_pass() {
        out.extend_from_slice(b"PASS");
        return;
    }
    let mut first = true;
    for (flag, label) in [
        (SiteFilter::REF_CALL, &b"RefCall"[..]),
        (SiteFilter::LOW_QUAL, &b"LowQual"[..]),
        (SiteFilter::LOW_DP, &b"LowDP"[..]),
        (SiteFilter::LOW_CALL_RATE, &b"LowCallRate"[..]),
        (SiteFilter::HOMOPOLYMER, &b"Homopolymer"[..]),
    ] {
        if filter.contains(flag) {
            if !first {
                out.push(b';');
            }
            out.extend_from_slice(label);
            first = false;
        }
    }
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline]
fn hash_variant_site_128(contig_name: &str, site: &UnifiedSite) -> u128 {
    let mut s0: u64 = 0xcbf2_9ce4_8422_2325;
    let mut s1: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut feed = |bytes: &[u8]| {
        for &b in bytes {
            s0 ^= u64::from(b);
            s0 = s0.wrapping_mul(0x100_0000_01b3);
            s1 ^= u64::from(b).wrapping_add(0x51);
            s1 = s1.wrapping_mul(0x9e37_79b1_85eb_ca87).rotate_left(13);
        }
    };

    feed(contig_name.as_bytes());
    feed(&[0x00]);
    feed(&site.pos.to_le_bytes());
    feed(&[0x00]);
    feed(&site.ref_allele);
    feed(&[0x00]);
    for (i, alt) in site.alt_alleles.iter().enumerate() {
        if i > 0 {
            feed(&[0x1f]);
        }
        feed(alt);
    }

    let h0 = splitmix64(s0 ^ s1.rotate_left(17));
    let h1 = splitmix64(s1 ^ s0.rotate_right(23));
    (u128::from(h0) << 64) | u128::from(h1)
}

/// Formats the VCF/BCF `ID` field for `site` according to `id_mode`.
pub fn format_variant_id(
    contig_name: &str,
    site: &UnifiedSite,
    id_mode: VariantIdMode,
    seq_id: u64,
    out: &mut Vec<u8>,
) {
    match id_mode {
        VariantIdMode::None => out.push(b'.'),
        VariantIdMode::Allele => {
            if site.alt_alleles.is_empty() {
                out.push(b'.');
                return;
            }
            let mut itoa_buf = itoa::Buffer::new();
            let pos_bytes = itoa_buf.format(site.pos).as_bytes().to_vec();
            for (i, alt) in site.alt_alleles.iter().enumerate() {
                if i > 0 {
                    out.push(b';');
                }
                let (trimmed_ref, trimmed_alt): (&[u8], &[u8]) =
                    if alt.as_slice() == b"*" || alt.starts_with(b"<") {
                        (&site.ref_allele, alt)
                    } else {
                        let min_len = site.ref_allele.len().min(alt.len());
                        let mut trim = 0usize;
                        while trim + 1 < min_len
                            && site.ref_allele[site.ref_allele.len() - 1 - trim]
                                == alt[alt.len() - 1 - trim]
                        {
                            trim += 1;
                        }
                        (
                            &site.ref_allele[..site.ref_allele.len() - trim],
                            &alt[..alt.len() - trim],
                        )
                    };
                out.extend_from_slice(contig_name.as_bytes());
                out.push(b'_');
                out.extend_from_slice(&pos_bytes);
                out.push(b'_');
                out.extend_from_slice(trimmed_ref);
                out.push(b'_');
                out.extend_from_slice(trimmed_alt);
            }
        }
        VariantIdMode::Hash => {
            const BASE36: &[u8; 36] = b"0123456789abcdefghijklmnopqrstuvwxyz";
            let mut digest = hash_variant_site_128(contig_name, site);
            out.extend_from_slice(b"v_");
            let mut chars = [b'0'; 20];
            for slot in chars.iter_mut().rev() {
                *slot = BASE36[(digest % 36) as usize];
                digest /= 36;
            }
            out.extend_from_slice(&chars);
        }
        VariantIdMode::Sequential => {
            if seq_id == 0 {
                out.push(b'.');
            } else {
                let mut itoa_buf = itoa::Buffer::new();
                out.extend_from_slice(itoa_buf.format(seq_id).as_bytes());
            }
        }
    }
}

/// Appends a single `MergedSiteRecord` in VCF 4.5 text format to `out` (with `ID=.`).
pub fn format_site_record(contig_name: &str, record: &MergedSiteRecord, out: &mut Vec<u8>) {
    format_site_record_with_id(contig_name, record, VariantIdMode::None, 0, out);
}

/// Appends a single `MergedSiteRecord` in VCF 4.5 text format to `out` using `id_mode` and `seq_id`.
pub fn format_site_record_with_id(
    contig_name: &str,
    record: &MergedSiteRecord,
    id_mode: VariantIdMode,
    seq_id: u64,
    out: &mut Vec<u8>,
) {
    let mut itoa_buf = itoa::Buffer::new();

    // CHROM
    out.extend_from_slice(contig_name.as_bytes());
    out.push(b'\t');

    // POS
    out.extend_from_slice(itoa_buf.format(record.site.pos).as_bytes());
    out.push(b'\t');

    // ID
    format_variant_id(contig_name, &record.site, id_mode, seq_id, out);
    out.push(b'\t');

    // REF
    out.extend_from_slice(&record.site.ref_allele);
    out.push(b'\t');

    // ALT
    if record.site.alt_alleles.is_empty() {
        out.push(b'.');
    } else {
        for (i, alt) in record.site.alt_alleles.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(alt);
        }
    }
    out.push(b'\t');

    // QUAL (1 decimal place for compact, deterministic output)
    let qual_tenths = (record.site.qual.max(0.0) * 10.0).round() as u64;
    out.extend_from_slice(itoa_buf.format(qual_tenths / 10).as_bytes());
    out.push(b'.');
    out.extend_from_slice(itoa_buf.format(qual_tenths % 10).as_bytes());
    out.push(b'\t');

    // FILTER (`PASS` or semicolon-separated `<REASON>` codes)
    format_site_filter(record.filter, out);
    out.push(b'\t');

    // INFO (`DP`, `NS`, `AN`, `AC`, `AF`)
    out.extend_from_slice(b"DP=");
    out.extend_from_slice(itoa_buf.format(record.info_dp).as_bytes());
    out.extend_from_slice(b";NS=");
    out.extend_from_slice(itoa_buf.format(record.info_ns).as_bytes());
    out.extend_from_slice(b";AN=");
    out.extend_from_slice(itoa_buf.format(record.info_an).as_bytes());
    if !record.info_ac.is_empty() {
        out.extend_from_slice(b";AC=");
        for (i, &ac) in record.info_ac.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(itoa_buf.format(ac).as_bytes());
        }
    }
    if !record.info_af.is_empty() {
        out.extend_from_slice(b";AF=");
        let mut ryu_buf = ryu::Buffer::new();
        for (i, &af) in record.info_af.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            format_clean_float(af, &mut ryu_buf, out);
        }
    }
    if !record.info_aq.is_empty() {
        out.extend_from_slice(b";AQ=");
        for (i, &aq) in record.info_aq.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(itoa_buf.format(aq).as_bytes());
        }
    }
    if !record.site.uncalled_alts.is_empty() {
        out.extend_from_slice(b";UNCALLED=");
        for (i, alt) in record.site.uncalled_alts.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(alt);
        }
    }
    if !record.rich_info.flags.is_empty() {
        let rich = &record.rich_info;
        let mut ryu_buf = ryu::Buffer::new();
        if let Some(maf) = rich.maf {
            out.extend_from_slice(b";MAF=");
            format_clean_float(maf, &mut ryu_buf, out);
        }
        if let Some(f_miss) = rich.f_missing {
            out.extend_from_slice(b";F_MISSING=");
            format_clean_float(f_miss, &mut ryu_buf, out);
        }
        if !rich.ac_hom.is_empty() {
            out.extend_from_slice(b";AC_Hom=");
            for (i, &v) in rich.ac_hom.iter().enumerate() {
                if i > 0 {
                    out.push(b',');
                }
                out.extend_from_slice(itoa_buf.format(v).as_bytes());
            }
        }
        if !rich.ac_het.is_empty() {
            out.extend_from_slice(b";AC_Het=");
            for (i, &v) in rich.ac_het.iter().enumerate() {
                if i > 0 {
                    out.push(b',');
                }
                out.extend_from_slice(itoa_buf.format(v).as_bytes());
            }
        }
        if !rich.ac_hemi.is_empty() {
            out.extend_from_slice(b";AC_Hemi=");
            for (i, &v) in rich.ac_hemi.iter().enumerate() {
                if i > 0 {
                    out.push(b',');
                }
                out.extend_from_slice(itoa_buf.format(v).as_bytes());
            }
        }
        if !rich.hwe.is_empty() {
            out.extend_from_slice(b";HWE=");
            for (i, &hwe) in rich.hwe.iter().enumerate() {
                if i > 0 {
                    out.push(b',');
                }
                format_pvalue_float(hwe, &mut ryu_buf, out);
            }
        }
        if !rich.exc_het.is_empty() {
            out.extend_from_slice(b";ExcHet=");
            for (i, &exc_het) in rich.exc_het.iter().enumerate() {
                if i > 0 {
                    out.push(b',');
                }
                format_pvalue_float(exc_het, &mut ryu_buf, out);
            }
        }
        if !rich.ab.is_empty() {
            out.extend_from_slice(b";AB=");
            for (i, &v_opt) in rich.ab.iter().enumerate() {
                if i > 0 {
                    out.push(b',');
                }
                match v_opt {
                    Some(v) => format_clean_float(v, &mut ryu_buf, out),
                    None => out.push(b'.'),
                }
            }
        }
        if !rich.pass_ac.is_empty() {
            out.extend_from_slice(b";PASS_AC=");
            for (i, &v) in rich.pass_ac.iter().enumerate() {
                if i > 0 {
                    out.push(b',');
                }
                out.extend_from_slice(itoa_buf.format(v).as_bytes());
            }
        }
        if let Some(hp) = rich.hp {
            out.extend_from_slice(b";HP=");
            out.extend_from_slice(itoa_buf.format(hp).as_bytes());
        }
    }
    out.push(b'\t');

    // FORMAT
    let has_ps = record.samples.has_ps;
    let has_rnc = record.samples.has_rnc;
    let local_alleles = record.samples.local_alleles;
    match (local_alleles, has_ps, has_rnc) {
        (false, false, false) => out.extend_from_slice(b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT"),
        (false, true, false) => out.extend_from_slice(b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS"),
        (false, false, true) => out.extend_from_slice(b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:RNC"),
        (false, true, true) => out.extend_from_slice(b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS:RNC"),
        (true, false, false) => out.extend_from_slice(b"GT:GQ:DP:MIN_DP:LAA:LAD:LVAF:LPL:FT"),
        (true, true, false) => out.extend_from_slice(b"GT:GQ:DP:MIN_DP:LAA:LAD:LVAF:LPL:FT:PS"),
        (true, false, true) => out.extend_from_slice(b"GT:GQ:DP:MIN_DP:LAA:LAD:LVAF:LPL:FT:RNC"),
        (true, true, true) => {
            out.extend_from_slice(b"GT:GQ:DP:MIN_DP:LAA:LAD:LVAF:LPL:FT:PS:RNC")
        }
    }

    // Sample columns
    for idx in 0..record.samples.len() {
        out.push(b'\t');
        format_sample_from_columns(&record.samples, idx, has_ps, has_rnc, out, &mut itoa_buf);
    }
    out.push(b'\n');
}

#[inline]
fn format_sample_from_columns(
    cols: &SampleColumns,
    idx: usize,
    has_ps: bool,
    has_rnc: bool,
    out: &mut Vec<u8>,
    itoa_buf: &mut itoa::Buffer,
) {
    let gq = cols.gq[idx];
    let dp = cols.dp[idx];
    let min_dp = cols.min_dp[idx];
    let pl_len = cols.pl_len[idx] as usize;

    // Fast path for the >95% common unphased diploid 0/0 RefBlock call
    if cols.gt0[idx] == GenotypeAllele::REF
        && cols.gt1[idx] == GenotypeAllele::REF
        && (!cols.any_phased || cols.phased[idx] == 0)
        && cols.ad_len[idx] == 0
        && cols.vaf_len[idx] == 0
        && cols.ft[idx] == FilterStatus::Pass as u8
        && gq >= 0
        && dp >= 0
        && min_dp >= 0
    {
        if cols.local_alleles {
            if cols.laa_len[idx] == 0 && pl_len == 0 {
                out.extend_from_slice(b"0/0:");
                out.extend_from_slice(itoa_buf.format(gq).as_bytes());
                out.push(b':');
                out.extend_from_slice(itoa_buf.format(dp).as_bytes());
                out.push(b':');
                out.extend_from_slice(itoa_buf.format(min_dp).as_bytes());
                out.extend_from_slice(b":.:.:.:.:PASS");
                if has_ps {
                    out.push(b':');
                    let ps = cols.ps[idx];
                    if ps == i32::MIN {
                        out.push(b'.');
                    } else {
                        out.extend_from_slice(itoa_buf.format(ps as u32).as_bytes());
                    }
                }
                if has_rnc {
                    out.extend_from_slice(b":..");
                }
                return;
            }
        } else if pl_len >= 1 {
            let pl = cols.pl_slice(idx);
            if pl[0] == 0 {
                out.extend_from_slice(b"0/0:");
                out.extend_from_slice(itoa_buf.format(gq).as_bytes());
                out.push(b':');
                out.extend_from_slice(itoa_buf.format(dp).as_bytes());
                out.push(b':');
                out.extend_from_slice(itoa_buf.format(min_dp).as_bytes());
                out.extend_from_slice(b":.:.:0");
                for &val in &pl[1..] {
                    out.push(b',');
                    out.extend_from_slice(itoa_buf.format(val).as_bytes());
                }
                out.extend_from_slice(b":PASS");
                if has_ps {
                    out.push(b':');
                    let ps = cols.ps[idx];
                    if ps == i32::MIN {
                        out.push(b'.');
                    } else {
                        out.extend_from_slice(itoa_buf.format(ps as u32).as_bytes());
                    }
                }
                if has_rnc {
                    out.extend_from_slice(b":..");
                }
                return;
            }
        }
    }

    // GT (haploid if gt1 is NONE, otherwise diploid)
    format_allele(cols.gt0[idx], out, itoa_buf);
    if !cols.gt1[idx].is_none() {
        out.push(if cols.any_phased && cols.phased[idx] != 0 {
            b'|'
        } else {
            b'/'
        });
        format_allele(cols.gt1[idx], out, itoa_buf);
    }
    out.push(b':');

    // GQ
    if gq == i16::MIN {
        out.push(b'.');
    } else {
        out.extend_from_slice(itoa_buf.format(gq).as_bytes());
    }
    out.push(b':');

    // DP
    if dp == i32::MIN {
        out.push(b'.');
    } else {
        out.extend_from_slice(itoa_buf.format(dp).as_bytes());
    }
    out.push(b':');

    // MIN_DP
    if min_dp == i32::MIN {
        out.push(b'.');
    } else {
        out.extend_from_slice(itoa_buf.format(min_dp).as_bytes());
    }
    out.push(b':');

    // LAA (when local_alleles is enabled)
    if cols.local_alleles {
        let laa = cols.laa_slice(idx);
        if laa.is_empty() {
            out.push(b'.');
        } else {
            for (i, &val) in laa.iter().enumerate() {
                if i > 0 {
                    out.push(b',');
                }
                out.extend_from_slice(itoa_buf.format(val).as_bytes());
            }
        }
        out.push(b':');
    }

    // AD (or LAD)
    let ad = cols.ad_slice(idx);
    if ad.is_empty() {
        out.push(b'.');
    } else {
        for (i, &val) in ad.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            if val == 0 {
                out.push(b'0');
            } else {
                out.extend_from_slice(itoa_buf.format(val).as_bytes());
            }
        }
    }
    out.push(b':');

    // VAF
    let vaf = cols.vaf_slice(idx);
    if vaf.is_empty() {
        out.push(b'.');
    } else {
        let mut ryu_buf = ryu::Buffer::new();
        for (i, &val) in vaf.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            format_clean_float(val, &mut ryu_buf, out);
        }
    }
    out.push(b':');

    // PL
    let pl = cols.pl_slice(idx);
    if pl.is_empty() {
        out.push(b'.');
    } else {
        for (i, &val) in pl.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            if val == 0 {
                out.push(b'0');
            } else {
                out.extend_from_slice(itoa_buf.format(val).as_bytes());
            }
        }
    }
    out.push(b':');

    // FT
    let ft = cols.ft[idx];
    if ft == SOA_FT_MISSING {
        out.push(b'.');
    } else {
        out.extend_from_slice(FilterStatus::from_u8(ft).as_bytes());
    }

    // PS (included when at least one sample at this site carries a phase set)
    if has_ps {
        out.push(b':');
        let ps = cols.ps[idx];
        if ps == i32::MIN {
            out.push(b'.');
        } else {
            out.extend_from_slice(itoa_buf.format(ps as u32).as_bytes());
        }
    }

    // RNC (included when at least one sample at this site carries a non-`.` reason)
    if has_rnc {
        out.push(b':');
        let [r0, r1] = cols.rnc_pair(idx);
        out.push(r0.as_byte());
        if !cols.gt1[idx].is_none() {
            out.push(r1.as_byte());
        }
    }
}

#[inline]
fn format_allele(a: GenotypeAllele, out: &mut Vec<u8>, itoa_buf: &mut itoa::Buffer) {
    match a.index() {
        Some(idx) => out.extend_from_slice(itoa_buf.format(idx).as_bytes()),
        None => out.push(b'.'),
    }
}

/// BCF v2.2 string map dictionary indices matching the deterministic header order in
/// [`format_vcf_header_with_metadata`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BcfStringMap {
    pub pass: u8,
    pub ref_call: u8,
    pub low_qual: u8,
    pub low_dp: u8,
    pub low_call_rate: u8,
    pub homopolymer: u8,
    pub info_dp: u8,
    pub info_ns: u8,
    pub info_an: u8,
    pub info_ac: u8,
    pub info_af: u8,
    pub info_aq: u8,
    pub info_uncalled: u8,
    pub info_maf: u8,
    pub info_f_missing: u8,
    pub info_ac_hom: u8,
    pub info_ac_het: u8,
    pub info_ac_hemi: u8,
    pub info_hwe: u8,
    pub info_exc_het: u8,
    pub info_ab: u8,
    pub info_pass_ac: u8,
    pub info_hp: u8,
    pub fmt_gt: u8,
    pub fmt_gq: u8,
    pub fmt_min_dp: u8,
    pub fmt_laa: u8,
    pub fmt_ad: u8,
    pub fmt_vaf: u8,
    pub fmt_pl: u8,
    pub fmt_ft: u8,
    pub fmt_ps: u8,
    pub fmt_rnc: u8,
}

impl Default for BcfStringMap {
    fn default() -> Self {
        Self::new(ExtraInfoFlags::NONE, false)
    }
}

impl BcfStringMap {
    pub fn new(extra_info: ExtraInfoFlags, emit_rnc: bool) -> Self {
        Self::new_with_local_alleles(extra_info, emit_rnc, false)
    }

    pub fn new_with_local_alleles(
        extra_info: ExtraInfoFlags,
        emit_rnc: bool,
        local_alleles: bool,
    ) -> Self {
        let mut next = 13u8;
        let mut alloc = |enabled: bool| -> u8 {
            if enabled {
                let id = next;
                next += 1;
                id
            } else {
                u8::MAX
            }
        };
        let info_maf = alloc(extra_info.contains(ExtraInfoFlags::MAF));
        let info_f_missing = alloc(extra_info.contains(ExtraInfoFlags::F_MISSING));
        let info_ac_hom = alloc(extra_info.contains(ExtraInfoFlags::AC_HOM));
        let info_ac_het = alloc(extra_info.contains(ExtraInfoFlags::AC_HET));
        let info_ac_hemi = alloc(extra_info.contains(ExtraInfoFlags::AC_HEMI));
        let info_hwe = alloc(extra_info.contains(ExtraInfoFlags::HWE));
        let info_exc_het = alloc(extra_info.contains(ExtraInfoFlags::EXC_HET));
        let info_ab = alloc(extra_info.contains(ExtraInfoFlags::AB));
        let info_pass_ac = alloc(extra_info.contains(ExtraInfoFlags::PASS_AC));
        let info_hp = alloc(extra_info.contains(ExtraInfoFlags::HP));

        let fmt_gt = alloc(true);
        let fmt_gq = alloc(true);
        // FORMAT/DP reuses INFO/DP index 6.
        let fmt_min_dp = alloc(true);
        let fmt_laa = alloc(local_alleles);
        let fmt_ad = alloc(true);
        let fmt_vaf = alloc(true);
        let fmt_pl = alloc(true);
        let fmt_ft = alloc(true);
        let fmt_ps = alloc(true);
        let fmt_rnc = alloc(emit_rnc);

        Self {
            pass: 0,
            ref_call: 1,
            low_qual: 2,
            low_dp: 3,
            low_call_rate: 4,
            homopolymer: 5,
            info_dp: 6,
            info_ns: 7,
            info_an: 8,
            info_ac: 9,
            info_af: 10,
            info_aq: 11,
            info_uncalled: 12,
            info_maf,
            info_f_missing,
            info_ac_hom,
            info_ac_het,
            info_ac_hemi,
            info_hwe,
            info_exc_het,
            info_ab,
            info_pass_ac,
            info_hp,
            fmt_gt,
            fmt_gq,
            fmt_min_dp,
            fmt_laa,
            fmt_ad,
            fmt_vaf,
            fmt_pl,
            fmt_ft,
            fmt_ps,
            fmt_rnc,
        }
    }
}

const BCF_FLOAT_MISSING_BITS: u32 = 0x7f80_0001;
const BCF_FLOAT_EOV_BITS: u32 = 0x7f80_0002;

/// Generates the uncompressed BCF v2.2 binary header bytes (`b"BCF\x02\x02"`, `u32` length,
/// NUL-terminated ASCII VCF v4.5 header) using default metadata.
pub fn format_bcf_header(contigs: &[ContigInfo], sample_names: &[String]) -> Vec<u8> {
    format_bcf_header_with_metadata(contigs, sample_names, &HeaderMetadata::default())
}

/// Generates the uncompressed BCF v2.2 binary header bytes with provenance, opt-in `INFO`,
/// and optional `FORMAT/RNC` declarations.
pub fn format_bcf_header_with_metadata(
    contigs: &[ContigInfo],
    sample_names: &[String],
    metadata: &HeaderMetadata,
) -> Vec<u8> {
    let vcf_header = format_vcf_header_with_metadata(contigs, sample_names, metadata);
    let l_text = (vcf_header.len() + 1) as u32;
    let mut out = Vec::with_capacity(9 + vcf_header.len() + 1);
    out.extend_from_slice(b"BCF\x02\x02");
    out.extend_from_slice(&l_text.to_le_bytes());
    out.extend_from_slice(&vcf_header);
    out.push(0x00);
    out
}

#[inline]
fn write_bcf_type_descriptor(out: &mut Vec<u8>, raw_ty: u8, len: usize) {
    let clamped = len.min(0x0f) as u8;
    out.push((clamped << 4) | raw_ty);
    if len >= 0x0f {
        write_bcf_scalar_int(out, len as i32);
    }
}

#[inline]
fn write_bcf_scalar_int(out: &mut Vec<u8>, val: i32) {
    if (-120..=127).contains(&val) {
        out.extend_from_slice(&[0x11, (val as i8) as u8]);
    } else if (-32760..=32767).contains(&val) {
        out.push(0x12);
        out.extend_from_slice(&(val as i16).to_le_bytes());
    } else {
        out.push(0x13);
        out.extend_from_slice(&val.to_le_bytes());
    }
}

#[inline]
fn write_bcf_typed_bytes(out: &mut Vec<u8>, bytes: &[u8]) {
    write_bcf_type_descriptor(out, 7, bytes.len());
    out.extend_from_slice(bytes);
}

#[inline]
fn write_bcf_u32_array(out: &mut Vec<u8>, values: &[u32]) {
    let max_val = values.iter().copied().max().unwrap_or(0);
    if max_val <= 127 {
        write_bcf_type_descriptor(out, 1, values.len());
        for &v in values {
            out.push(v as u8);
        }
    } else if max_val <= 32767 {
        write_bcf_type_descriptor(out, 2, values.len());
        for &v in values {
            out.extend_from_slice(&(v as i16).to_le_bytes());
        }
    } else {
        write_bcf_type_descriptor(out, 3, values.len());
        for &v in values {
            out.extend_from_slice(&(v as i32).to_le_bytes());
        }
    }
}

#[inline]
fn write_bcf_soa_i16_scalars(out: &mut Vec<u8>, key: u8, values: &[i16], max_val: i16) {
    out.extend_from_slice(&[0x11, key]);
    if max_val <= 127 {
        out.push(0x11);
        out.reserve(values.len());
        out.extend(values.iter().map(|&v| v.max(-128) as i8 as u8));
    } else {
        out.push(0x12);
        #[cfg(target_endian = "little")]
        out.extend_from_slice(bytemuck::cast_slice(values));
        #[cfg(not(target_endian = "little"))]
        {
            out.reserve(values.len() * 2);
            for &v in values {
                out.extend_from_slice(&v.to_le_bytes());
            }
        }
    }
}

#[inline]
fn write_bcf_soa_i32_scalars(out: &mut Vec<u8>, key: u8, values: &[i32], max_val: i32) {
    out.extend_from_slice(&[0x11, key]);
    if max_val <= 127 {
        out.push(0x11);
        out.reserve(values.len());
        out.extend(values.iter().map(|&v| v.max(-128) as i8 as u8));
    } else if max_val <= 32767 {
        out.push(0x12);
        let start = out.len();
        out.resize(start + values.len() * 2, 0);
        for (&v, dst) in values.iter().zip(out[start..].as_chunks_mut::<2>().0) {
            dst.copy_from_slice(&(v.max(-32768) as i16).to_le_bytes());
        }
    } else {
        out.push(0x13);
        #[cfg(target_endian = "little")]
        out.extend_from_slice(bytemuck::cast_slice(values));
        #[cfg(not(target_endian = "little"))]
        {
            out.reserve(values.len() * 4);
            for &v in values {
                out.extend_from_slice(&v.to_le_bytes());
            }
        }
    }
}

fn write_bcf_soa_u16_vectors(
    out: &mut Vec<u8>,
    data: &[u16],
    stride: usize,
    max_len: usize,
    num_samples: usize,
    max_val: u16,
) {
    write_bcf_soa_u16_vectors_with_lengths(
        out,
        data,
        stride,
        max_len,
        num_samples,
        max_val,
        None,
    );
}

fn write_bcf_soa_u16_vectors_with_lengths(
    out: &mut Vec<u8>,
    data: &[u16],
    stride: usize,
    max_len: usize,
    num_samples: usize,
    max_val: u16,
    lengths: Option<&[u16]>,
) {
    const BCF_I32_MISSING: [u8; 4] = 0x8000_0000u32.to_le_bytes();
    const BCF_I32_EOV: [u8; 4] = 0x8000_0001u32.to_le_bytes();

    if stride == 0 {
        if max_val <= 127 {
            write_bcf_type_descriptor(out, 1, max_len);
            out.reserve(num_samples * max_len);
            for _ in 0..num_samples {
                out.push(0x80);
                for _ in 1..max_len {
                    out.push(0x81);
                }
            }
        } else if max_val <= i16::MAX as u16 {
            write_bcf_type_descriptor(out, 2, max_len);
            out.reserve(num_samples * max_len * 2);
            for _ in 0..num_samples {
                out.extend_from_slice(&0x8000u16.to_le_bytes());
                for _ in 1..max_len {
                    out.extend_from_slice(&0x8001u16.to_le_bytes());
                }
            }
        } else {
            write_bcf_type_descriptor(out, 3, max_len);
            out.reserve(num_samples * max_len * 4);
            for _ in 0..num_samples {
                out.extend_from_slice(&BCF_I32_MISSING);
                for _ in 1..max_len {
                    out.extend_from_slice(&BCF_I32_EOV);
                }
            }
        }
        return;
    }
    if max_val <= 127 {
        write_bcf_type_descriptor(out, 1, max_len);
        out.reserve(num_samples * max_len);
        if max_len == stride {
            out.extend(data.iter().map(|&v| (v as u8) | ((v >> 8) as u8)));
        } else if stride > 0 {
            for row in data.chunks_exact(stride) {
                out.extend(row[..max_len].iter().map(|&v| (v as u8) | ((v >> 8) as u8)));
            }
        }
    } else if max_val <= i16::MAX as u16 {
        write_bcf_type_descriptor(out, 2, max_len);
        if max_len == stride {
            #[cfg(target_endian = "little")]
            out.extend_from_slice(bytemuck::cast_slice(data));
            #[cfg(not(target_endian = "little"))]
            {
                out.reserve(data.len() * 2);
                for &v in data {
                    out.extend_from_slice(&v.to_le_bytes());
                }
            }
        } else if stride > 0 {
            out.reserve(num_samples * max_len * 2);
            for row in data.chunks_exact(stride) {
                #[cfg(target_endian = "little")]
                out.extend_from_slice(bytemuck::cast_slice(&row[..max_len]));
                #[cfg(not(target_endian = "little"))]
                for &v in &row[..max_len] {
                    out.extend_from_slice(&v.to_le_bytes());
                }
            }
        }
    } else {
        write_bcf_type_descriptor(out, 3, max_len);
        out.reserve(num_samples * max_len * 4);
        if let Some(lens) = lengths {
            for (s_idx, row) in data.chunks_exact(stride).enumerate() {
                let len = usize::from(lens[s_idx]).min(max_len);
                if len == 0 {
                    if max_len > 0 {
                        out.extend_from_slice(&BCF_I32_MISSING);
                        for _ in 1..max_len {
                            out.extend_from_slice(&BCF_I32_EOV);
                        }
                    }
                } else {
                    for &v in &row[..len] {
                        out.extend_from_slice(&u32::from(v).to_le_bytes());
                    }
                    for _ in len..max_len {
                        out.extend_from_slice(&BCF_I32_EOV);
                    }
                }
            }
        } else {
            for row in data.chunks_exact(stride) {
                for &v in &row[..max_len] {
                    match v {
                        0x8000 => out.extend_from_slice(&BCF_I32_MISSING),
                        0x8001 => out.extend_from_slice(&BCF_I32_EOV),
                        _ => out.extend_from_slice(&u32::from(v).to_le_bytes()),
                    }
                }
            }
        }
    }
}

const FT_PADDED_LUT: [[u8; 8]; 6] = [
    *b"PASS\0\0\0\0",
    *b"RefCall\0",
    *b"LowQual\0",
    *b"NoCall\0\0",
    *b"LowQual\0",
    *b".\0\0\0\0\0\0\0",
];

/// Appends a single `MergedSiteRecord` in binary BCF v2.2 format to `out` using the default dictionary.
pub fn format_bcf_site_record(contig_id: u16, record: &MergedSiteRecord, out: &mut Vec<u8>) {
    format_bcf_site_record_with_dict(contig_id, record, BcfStringMap::default(), out);
}

/// Appends a single `MergedSiteRecord` in binary BCF v2.2 format to `out` using `dict`.
pub fn format_bcf_site_record_with_dict(
    contig_id: u16,
    record: &MergedSiteRecord,
    dict: BcfStringMap,
    out: &mut Vec<u8>,
) {
    format_bcf_site_record_with_options(contig_id, "", record, dict, VariantIdMode::None, 0, out);
}

/// Appends a single `MergedSiteRecord` in binary BCF v2.2 format to `out` using `dict`,
/// populating the `ID` field according to `id_mode` and `seq_id`.
pub fn format_bcf_site_record_with_options(
    contig_id: u16,
    contig_name: &str,
    record: &MergedSiteRecord,
    dict: BcfStringMap,
    id_mode: VariantIdMode,
    seq_id: u64,
    out: &mut Vec<u8>,
) {
    let header_pos = out.len();
    out.extend_from_slice(&[0u8; 8]); // placeholder for l_shared: u32 and l_indiv: u32

    let site_start = out.len();

    // 1. CHROM (i32, 0-based contig index)
    out.extend_from_slice(&(contig_id as i32).to_le_bytes());

    // 2. POS (i32, 0-based start coordinate)
    let pos_0based = record.site.pos.saturating_sub(1) as i32;
    out.extend_from_slice(&pos_0based.to_le_bytes());

    // 3. RLEN (i32, reference allele span length)
    let rlen = record.site.ref_allele.len() as i32;
    out.extend_from_slice(&rlen.to_le_bytes());

    // 4. QUAL (f32, rounded to 1 decimal place to match VCF text output)
    let qual_rounded = (record.site.qual.max(0.0) * 10.0).round() / 10.0;
    out.extend_from_slice(&qual_rounded.to_le_bytes());

    // 5. n_info (u16) and n_allele (u16)
    let rich = &record.rich_info;
    let rich_info_count: u16 = u16::from(rich.maf.is_some())
        + u16::from(rich.f_missing.is_some())
        + u16::from(!rich.ac_hom.is_empty())
        + u16::from(!rich.ac_het.is_empty())
        + u16::from(!rich.ac_hemi.is_empty())
        + u16::from(!rich.hwe.is_empty())
        + u16::from(!rich.exc_het.is_empty())
        + u16::from(!rich.ab.is_empty())
        + u16::from(!rich.pass_ac.is_empty())
        + u16::from(rich.hp.is_some());
    let n_info: u16 = 3
        + u16::from(!record.info_ac.is_empty())
        + u16::from(!record.info_af.is_empty())
        + u16::from(!record.info_aq.is_empty())
        + u16::from(!record.site.uncalled_alts.is_empty())
        + rich_info_count;
    let n_allele: u16 = (1 + record.site.alt_alleles.len()) as u16;
    out.extend_from_slice(&n_info.to_le_bytes());
    out.extend_from_slice(&n_allele.to_le_bytes());

    // 6. n_fmt_sample (u32: upper 8 bits = n_fmt, lower 24 bits = n_sample)
    let n_sample = record.samples.len() as u32;
    let has_ps = record.samples.has_ps;
    let has_rnc = record.samples.has_rnc;
    let base_fmt: u32 = if record.samples.local_alleles { 9 } else { 8 };
    let n_fmt: u32 = if n_sample > 0 {
        base_fmt + u32::from(has_ps) + u32::from(has_rnc)
    } else {
        0
    };
    let n_fmt_sample: u32 = (n_fmt << 24) | (n_sample & 0x00ff_ffff);
    out.extend_from_slice(&n_fmt_sample.to_le_bytes());

    // 7. ID (missing String = Type::String(0) -> 0x07, or populated typed String)
    if id_mode == VariantIdMode::None {
        out.push(0x07);
    } else {
        let mut id_buf = Vec::with_capacity(64);
        format_variant_id(contig_name, &record.site, id_mode, seq_id, &mut id_buf);
        if id_buf.is_empty() || id_buf == b"." {
            out.push(0x07);
        } else {
            write_bcf_typed_bytes(out, &id_buf);
        }
    }

    // 8. REF and ALT alleles
    write_bcf_typed_bytes(out, &record.site.ref_allele);
    for alt in &record.site.alt_alleles {
        write_bcf_typed_bytes(out, alt);
    }

    // 9. FILTER (`PASS` = index 0, or one or more failing filter indices)
    if record.filter.is_pass() {
        out.extend_from_slice(&[0x11, dict.pass]);
    } else {
        let mut filter_ids = [0u8; 5];
        let mut n_filters = 0usize;
        for (flag, bcf_idx) in [
            (SiteFilter::REF_CALL, dict.ref_call),
            (SiteFilter::LOW_QUAL, dict.low_qual),
            (SiteFilter::LOW_DP, dict.low_dp),
            (SiteFilter::LOW_CALL_RATE, dict.low_call_rate),
            (SiteFilter::HOMOPOLYMER, dict.homopolymer),
        ] {
            if record.filter.contains(flag) {
                filter_ids[n_filters] = bcf_idx;
                n_filters += 1;
            }
        }
        write_bcf_type_descriptor(out, 1, n_filters);
        out.extend_from_slice(&filter_ids[..n_filters]);
    }

    // 10. INFO fields (`DP`, `NS`, `AN`, `AC`, `AF`, `AQ`, `UNCALLED`, + opt-in rich INFO)
    out.extend_from_slice(&[0x11, dict.info_dp]);
    write_bcf_scalar_int(out, record.info_dp as i32);

    out.extend_from_slice(&[0x11, dict.info_ns]);
    write_bcf_scalar_int(out, record.info_ns as i32);

    out.extend_from_slice(&[0x11, dict.info_an]);
    write_bcf_scalar_int(out, record.info_an as i32);

    if !record.info_ac.is_empty() {
        out.extend_from_slice(&[0x11, dict.info_ac]);
        write_bcf_u32_array(out, &record.info_ac);
    }

    if !record.info_af.is_empty() {
        out.extend_from_slice(&[0x11, dict.info_af]);
        write_bcf_type_descriptor(out, 5, record.info_af.len());
        for &af in &record.info_af {
            let rounded = round_clean_float(af);
            out.extend_from_slice(&rounded.to_le_bytes());
        }
    }

    if !record.info_aq.is_empty() {
        out.extend_from_slice(&[0x11, dict.info_aq]);
        write_bcf_u32_array(out, &record.info_aq);
    }

    if !record.site.uncalled_alts.is_empty() {
        out.extend_from_slice(&[0x11, dict.info_uncalled]);
        let total_len: usize = record
            .site
            .uncalled_alts
            .iter()
            .map(|a| a.len())
            .sum::<usize>()
            + record.site.uncalled_alts.len().saturating_sub(1);
        write_bcf_type_descriptor(out, 7, total_len);
        for (i, alt) in record.site.uncalled_alts.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(alt);
        }
    }

    if rich_info_count > 0 {
        if let Some(maf) = rich.maf {
            out.extend_from_slice(&[0x11, dict.info_maf, 0x15]);
            out.extend_from_slice(&round_clean_float(maf).to_le_bytes());
        }
        if let Some(f_miss) = rich.f_missing {
            out.extend_from_slice(&[0x11, dict.info_f_missing, 0x15]);
            out.extend_from_slice(&round_clean_float(f_miss).to_le_bytes());
        }
        if !rich.ac_hom.is_empty() {
            out.extend_from_slice(&[0x11, dict.info_ac_hom]);
            write_bcf_u32_array(out, &rich.ac_hom);
        }
        if !rich.ac_het.is_empty() {
            out.extend_from_slice(&[0x11, dict.info_ac_het]);
            write_bcf_u32_array(out, &rich.ac_het);
        }
        if !rich.ac_hemi.is_empty() {
            out.extend_from_slice(&[0x11, dict.info_ac_hemi]);
            write_bcf_u32_array(out, &rich.ac_hemi);
        }
        if !rich.hwe.is_empty() {
            out.extend_from_slice(&[0x11, dict.info_hwe]);
            write_bcf_type_descriptor(out, 5, rich.hwe.len());
            for &hwe in &rich.hwe {
                out.extend_from_slice(&hwe.to_le_bytes());
            }
        }
        if !rich.exc_het.is_empty() {
            out.extend_from_slice(&[0x11, dict.info_exc_het]);
            write_bcf_type_descriptor(out, 5, rich.exc_het.len());
            for &exc_het in &rich.exc_het {
                out.extend_from_slice(&exc_het.to_le_bytes());
            }
        }
        if !rich.ab.is_empty() {
            out.extend_from_slice(&[0x11, dict.info_ab]);
            write_bcf_type_descriptor(out, 5, rich.ab.len());
            for &v_opt in &rich.ab {
                match v_opt {
                    Some(v) => out.extend_from_slice(&round_clean_float(v).to_le_bytes()),
                    None => out.extend_from_slice(&BCF_FLOAT_MISSING_BITS.to_le_bytes()),
                }
            }
        }
        if !rich.pass_ac.is_empty() {
            out.extend_from_slice(&[0x11, dict.info_pass_ac]);
            write_bcf_u32_array(out, &rich.pass_ac);
        }
        if let Some(hp) = rich.hp {
            out.extend_from_slice(&[0x11, dict.info_hp]);
            write_bcf_scalar_int(out, hp as i32);
        }
    }

    let site_end = out.len();
    let l_shared = (site_end - site_start) as u32;

    // 11. Samples (FORMAT series: GT, GQ, DP, MIN_DP, AD, VAF, PL, FT[, PS][, RNC])
    if !record.samples.is_empty() {
        let cols = &record.samples;

        // GT (Type::Int8 when <= 62 ALTs, Int16 up to 16382 ALTs, Int32 above 16382 ALTs)
        // Per VCF v4.5 / BCF v2.2 (§ 6.3.3.9), the phasing bit (0x01) on allele 0 is explicit:
        // - Called haploid genotypes (`0`, `1`) carry bit 0 = 1; missing `.` is 0x00.
        // - Phased diploid genotypes (`a|b`) carry bit 0 = 1 on BOTH alleles (`a` and `b`).
        let num_alts = record.site.alt_alleles.len();
        if num_alts > 16_382 {
            if cols.max_ploidy == 1 {
                out.extend_from_slice(&[0x11, dict.fmt_gt, 0x13]);
                out.reserve(cols.len() * 4);
                for &g in &cols.gt0 {
                    let code: u32 = match g.index() {
                        Some(idx) => (((idx as u32) + 1) << 1) | 0x01,
                        None => 0,
                    };
                    out.extend_from_slice(&code.to_le_bytes());
                }
            } else {
                out.extend_from_slice(&[0x11, dict.fmt_gt, 0x23]);
                out.reserve(cols.len() * 8);
                for i in 0..cols.len() {
                    let g0 = cols.gt0[i];
                    let g1 = cols.gt1[i];
                    if g1.is_none() {
                        let a0: u32 = match g0.index() {
                            Some(idx) => (((idx as u32) + 1) << 1) | 0x01,
                            None => 0,
                        };
                        out.extend_from_slice(&a0.to_le_bytes());
                        out.extend_from_slice(&0x8000_0001u32.to_le_bytes()); // Int32::EndOfVector
                    } else {
                        let phased = u32::from(if cols.any_phased { cols.phased[i] } else { 0 });
                        let a0: u32 = match g0.index() {
                            Some(idx) => (((idx as u32) + 1) << 1) | phased,
                            None => 0,
                        };
                        let a1: u32 = match g1.index() {
                            Some(idx) => (((idx as u32) + 1) << 1) | phased,
                            None => 0,
                        };
                        out.extend_from_slice(&a0.to_le_bytes());
                        out.extend_from_slice(&a1.to_le_bytes());
                    }
                }
            }
        } else if num_alts > 62 {
            if cols.max_ploidy == 1 {
                out.extend_from_slice(&[0x11, dict.fmt_gt, 0x12]);
                out.reserve(cols.len() * 2);
                for &g in &cols.gt0 {
                    let code: u16 = match g.index() {
                        Some(idx) => (((idx as u16) + 1) << 1) | 0x01,
                        None => 0,
                    };
                    out.extend_from_slice(&code.to_le_bytes());
                }
            } else {
                out.extend_from_slice(&[0x11, dict.fmt_gt, 0x22]);
                out.reserve(cols.len() * 4);
                for i in 0..cols.len() {
                    let g0 = cols.gt0[i];
                    let g1 = cols.gt1[i];
                    if g1.is_none() {
                        let a0: u16 = match g0.index() {
                            Some(idx) => (((idx as u16) + 1) << 1) | 0x01,
                            None => 0,
                        };
                        out.extend_from_slice(&a0.to_le_bytes());
                        out.extend_from_slice(&0x8001u16.to_le_bytes()); // Int16::EndOfVector
                    } else {
                        let phased = u16::from(if cols.any_phased { cols.phased[i] } else { 0 });
                        let a0: u16 = match g0.index() {
                            Some(idx) => (((idx as u16) + 1) << 1) | phased,
                            None => 0,
                        };
                        let a1: u16 = match g1.index() {
                            Some(idx) => (((idx as u16) + 1) << 1) | phased,
                            None => 0,
                        };
                        out.extend_from_slice(&a0.to_le_bytes());
                        out.extend_from_slice(&a1.to_le_bytes());
                    }
                }
            }
        } else if cols.max_ploidy == 1 {
            out.extend_from_slice(&[0x11, dict.fmt_gt, 0x11]);
            out.reserve(cols.len());
            out.extend(cols.gt0.iter().map(|&g| match g.index() {
                Some(idx) => (((idx as u8).saturating_add(1)) << 1) | 0x01,
                None => 0,
            }));
        } else if cols.max_ploidy == 2 && !cols.any_haploid && !cols.any_phased {
            out.extend_from_slice(&[0x11, dict.fmt_gt, 0x21]);
            let start = out.len();
            out.resize(start + cols.len() * 2, 0);
            for ((&g0, &g1), dst) in cols
                .gt0
                .iter()
                .zip(cols.gt1.iter())
                .zip(out[start..].as_chunks_mut::<2>().0)
            {
                dst[0] = match g0.index() {
                    Some(idx) => ((idx as u8).saturating_add(1)) << 1,
                    None => 0,
                };
                dst[1] = match g1.index() {
                    Some(idx) => ((idx as u8).saturating_add(1)) << 1,
                    None => 0,
                };
            }
        } else {
            out.extend_from_slice(&[0x11, dict.fmt_gt, 0x21]);
            out.reserve(cols.len() * 2);
            for i in 0..cols.len() {
                let g0 = cols.gt0[i];
                let g1 = cols.gt1[i];
                if g1.is_none() {
                    let a0 = match g0.index() {
                        Some(idx) => (((idx as u8).saturating_add(1)) << 1) | 0x01,
                        None => 0,
                    };
                    out.extend_from_slice(&[a0, 0x81]); // Int8::EndOfVector for haploid sample at a mixed-ploidy site
                } else {
                    let phased = if cols.any_phased { cols.phased[i] } else { 0 };
                    let a0 = match g0.index() {
                        Some(idx) => (((idx as u8).saturating_add(1)) << 1) | phased,
                        None => 0,
                    };
                    let a1 = match g1.index() {
                        Some(idx) => (((idx as u8).saturating_add(1)) << 1) | phased,
                        None => 0,
                    };
                    out.extend_from_slice(&[a0, a1]);
                }
            }
        }

        // GQ (Number=1, Integer)
        write_bcf_soa_i16_scalars(out, dict.fmt_gq, &cols.gq, cols.max_gq);

        // DP (Number=1, Integer)
        write_bcf_soa_i32_scalars(out, dict.info_dp, &cols.dp, cols.max_dp);

        // MIN_DP (Number=1, Integer)
        write_bcf_soa_i32_scalars(out, dict.fmt_min_dp, &cols.min_dp, cols.max_min_dp);

        // LAA (Number=., Integer, only when local_alleles is enabled)
        if cols.local_alleles {
            out.extend_from_slice(&[0x11, dict.fmt_laa]);
            write_bcf_soa_u16_vectors_with_lengths(
                out,
                &cols.laa_data,
                cols.laa_stride,
                cols.max_laa_len,
                cols.len(),
                cols.max_laa,
                Some(&cols.laa_len),
            );
        }

        // AD / LAD (Number=R or LR, Integer)
        out.extend_from_slice(&[0x11, dict.fmt_ad]);
        write_bcf_soa_u16_vectors(
            out,
            &cols.ad_data,
            cols.ad_stride,
            cols.max_ad_len,
            cols.len(),
            cols.max_ad as u16,
        );

        // VAF (Number=A, Float)
        out.extend_from_slice(&[0x11, dict.fmt_vaf]);
        let max_vaf_len = cols.max_vaf_len;
        write_bcf_type_descriptor(out, 5, max_vaf_len);
        let float_missing = BCF_FLOAT_MISSING_BITS.to_le_bytes();
        let float_eov = BCF_FLOAT_EOV_BITS.to_le_bytes();
        let vaf_stride = cols.vaf_stride;
        out.reserve(cols.len() * max_vaf_len * 4);
        for i in 0..cols.len() {
            let len = if cols.any_vaf {
                cols.vaf_len[i] as usize
            } else {
                0
            };
            if len == 0 {
                out.extend_from_slice(&float_missing);
                for _ in 1..max_vaf_len {
                    out.extend_from_slice(&float_eov);
                }
            } else {
                let base = i * vaf_stride;
                for &v in &cols.vaf_data[base..base + len] {
                    let rounded = (v * 10000.0).round() / 10000.0;
                    out.extend_from_slice(&rounded.to_le_bytes());
                }
                for _ in len..max_vaf_len {
                    out.extend_from_slice(&float_eov);
                }
            }
        }

        // PL (Number=G, Integer)
        out.extend_from_slice(&[0x11, dict.fmt_pl]);
        write_bcf_soa_u16_vectors(
            out,
            &cols.pl_data,
            cols.pl_stride,
            cols.max_pl_len,
            cols.len(),
            cols.max_pl as u16,
        );

        // FT (Number=1, Type=String / raw_ty = 7)
        out.extend_from_slice(&[0x11, dict.fmt_ft]);
        let max_ft_len = cols.max_ft_len;
        write_bcf_type_descriptor(out, 7, max_ft_len);
        if max_ft_len > 0 {
            debug_assert!(max_ft_len <= 8);
            let start = out.len();
            out.resize(start + cols.len() * max_ft_len, 0);
            for (&ft_byte, dst) in cols.ft.iter().zip(out[start..].chunks_exact_mut(max_ft_len)) {
                let lut_idx = if ft_byte <= 4 { ft_byte as usize } else { 5 };
                dst.copy_from_slice(&FT_PADDED_LUT[lut_idx][..max_ft_len]);
            }
        }

        // PS (Number=1, Integer; emitted when at least one sample at this site has a phase set)
        if has_ps {
            write_bcf_soa_i32_scalars(out, dict.fmt_ps, &cols.ps, cols.max_ps);
        }

        // RNC (Number=1, Type=String; emitted when at least one sample at this site has a non-`.` reason)
        if has_rnc {
            out.extend_from_slice(&[0x11, dict.fmt_rnc]);
            let max_rnc_len = usize::from(cols.max_ploidy).max(1);
            write_bcf_type_descriptor(out, 7, max_rnc_len);
            out.reserve(cols.len() * max_rnc_len);
            if max_rnc_len == 1 {
                for &packed in &cols.rnc {
                    out.push(NoCallReason::from_u8(packed & 0x0f).as_byte());
                }
            } else {
                for i in 0..cols.len() {
                    let [r0, r1] = cols.rnc_pair(i);
                    out.push(r0.as_byte());
                    if cols.gt1[i].is_none() {
                        out.push(0x00);
                    } else {
                        out.push(r1.as_byte());
                    }
                }
            }
        }
    }

    let samples_end = out.len();
    let l_indiv = (samples_end - site_end) as u32;
    out[header_pos..header_pos + 4].copy_from_slice(&l_shared.to_le_bytes());
    out[header_pos + 4..header_pos + 8].copy_from_slice(&l_indiv.to_le_bytes());
}

/// Default BGZF output compression level (`4` uses sirocco's greedy mode while keeping
/// compressed BCF/VCF sizes close to level `6`).
pub const DEFAULT_BGZF_COMPRESSION_LEVEL: u8 = 4;

/// Validates and converts an integer BGZF compression level (`0..=9` with `sirocco`).
pub fn bgzf_compression_level(level: u8) -> Result<sirocco::deflate::Level> {
    if level > 9 {
        bail!("invalid BGZF compression level {level} (expected 0..=9)");
    }
    Ok(sirocco::deflate::Level::new(level))
}

const BGZF_HEADER_SIZE: usize = 18;
const BGZF_TRAILER_SIZE: usize = 8;
const BGZF_MAX_BLOCK_INPUT: usize = 65_280;
const BGZF_STAGING_CAP: usize = BGZF_MAX_BLOCK_INPUT + 8192;

#[inline]
fn compress_bgzf_block_into(
    encoder: &mut sirocco::deflate::Encoder,
    compress_buf: &mut Vec<u8>,
    data: &[u8],
    out: &mut Vec<u8>,
) -> Result<()> {
    if data.is_empty() {
        return Ok(());
    }
    let bound = sirocco::deflate::compress_bound(sirocco::Format::Deflate, data.len());
    if compress_buf.len() < bound {
        compress_buf.resize(bound, 0);
    }
    let progress = encoder.compress(
        data,
        &mut compress_buf[..bound],
        sirocco::deflate::Flush::Finish,
    );
    if !progress.done || progress.full {
        encoder.reset();
        bail!(
            "sirocco deflate failed (done={}, full={})",
            progress.done,
            progress.full
        );
    }
    let clen = progress.output.len();
    let block_size = BGZF_HEADER_SIZE + clen + BGZF_TRAILER_SIZE;
    let bsize = u16::try_from(block_size - 1)
        .map_err(|e| anyhow!("BGZF block size overflow ({block_size} bytes): {e}"))?;
    let bsize_le = bsize.to_le_bytes();
    let crc_le = crc32fast::hash(data).to_le_bytes();
    let isize_le = (data.len() as u32).to_le_bytes();

    let hdr: [u8; BGZF_HEADER_SIZE] = [
        0x1f, 0x8b, // gzip magic
        0x08, // CM = DEFLATE
        0x04, // FLG = FEXTRA
        0x00, 0x00, 0x00, 0x00, // MTIME = 0
        0x00, // XFL = 0
        0xff, // OS = unknown
        0x06, 0x00, // XLEN = 6
        b'B', b'C', // SI1, SI2
        0x02, 0x00, // SLEN = 2
        bsize_le[0], bsize_le[1],
    ];
    out.reserve(block_size);
    out.extend_from_slice(&hdr);
    out.extend_from_slice(&compress_buf[..clen]);
    out.extend_from_slice(&crc_le);
    out.extend_from_slice(&isize_le);
    Ok(())
}

/// Compresses raw VCF/BCF bytes into self-contained BGZF frames **without** a trailing 28-byte EOF block
/// at the specified `compression_level`.
pub fn compress_bgzf_chunk_with_level(
    uncompressed: &[u8],
    compression_level: u8,
) -> Result<Vec<u8>> {
    with_direct_bgzf_encoder(compression_level, |enc| {
        if uncompressed.is_empty() {
            return Ok(Vec::new());
        }
        let mut out = Vec::with_capacity(uncompressed.len() / 2 + 64);
        for block in uncompressed.chunks(BGZF_MAX_BLOCK_INPUT) {
            compress_bgzf_block_into(&mut enc.encoder, &mut enc.compress_buf, block, &mut out)?;
        }
        Ok(out)
    })
}

#[inline]
fn shrink_excess_bgzf_capacity(bytes: &mut Vec<u8>) {
    if bytes.capacity() > bytes.len().saturating_mul(2).max(65_536) {
        bytes.shrink_to_fit();
    }
}

pub struct RecordBgzfSink<'a> {
    enc: &'a mut DirectBgzfEncoder,
    bytes: &'a mut Vec<u8>,
    index_entries: &'a mut Vec<WindowIndexEntry>,
    track_index: bool,
}

impl RecordBgzfSink<'_> {
    #[inline(always)]
    pub fn emit(
        &mut self,
        start_pos: u32,
        end_pos: u32,
        format_fn: impl FnOnce(&mut Vec<u8>),
    ) -> Result<()> {
        let (local_start_vpos, local_end_vpos) =
            self.enc.write_record_and_vpos(self.bytes, format_fn)?;
        if self.track_index {
            self.index_entries.push(WindowIndexEntry {
                start_pos,
                end_pos,
                local_start_vpos,
                local_end_vpos,
            });
        }
        Ok(())
    }
}

#[inline]
fn encode_bgzf_record_stream(
    output_format: OutputFormat,
    compression_level: u8,
    site_cap: usize,
    num_samples: usize,
    track_index: bool,
    drive: impl FnOnce(&mut RecordBgzfSink<'_>) -> Result<usize>,
) -> Result<(usize, EncodedWindowChunk)> {
    let is_bcf = output_format == OutputFormat::Bcf;
    let approx_rec_len = 64 + num_samples * if is_bcf { 20 } else { 28 };
    let mut index_entries = if track_index {
        Vec::with_capacity(site_cap)
    } else {
        Vec::new()
    };
    let mut bytes = Vec::with_capacity(site_cap.max(1) * approx_rec_len / 6 + 1024);
    let site_count = with_direct_bgzf_encoder(compression_level, |enc| {
        let mut sink = RecordBgzfSink {
            enc,
            bytes: &mut bytes,
            index_entries: &mut index_entries,
            track_index,
        };
        let count = drive(&mut sink)?;
        if count == 0 {
            return Ok(0);
        }
        sink.enc.finish_chunk(sink.bytes)?;
        Ok(count)
    })?;
    if site_count == 0 {
        return Ok((0, EncodedWindowChunk::default()));
    }
    shrink_excess_bgzf_capacity(&mut bytes);
    Ok((
        site_count,
        EncodedWindowChunk {
            bytes,
            index_entries,
        },
    ))
}

/// Encodes and BGZF-compresses an arbitrary stream of single-sample VCF records into a
/// self-contained `EncodedWindowChunk`, optionally skipping virtual-offset tracking when `--no-index` is set.
pub fn encode_vcf_bgzf_stream_with_index(
    compression_level: u8,
    record_cap: usize,
    track_index: bool,
    drive: impl FnOnce(&mut RecordBgzfSink<'_>) -> Result<usize>,
) -> Result<(usize, EncodedWindowChunk)> {
    let _ = bgzf_compression_level(compression_level)?;
    encode_bgzf_record_stream(
        OutputFormat::VcfBgzf,
        compression_level,
        record_cap,
        1,
        track_index,
        drive,
    )
}

/// Encodes and BGZF-compresses a Micro-Window's `MergedSiteRecord`s on a worker thread at
/// `compression_level` using `dict`, `id_mode`, and `base_seq_id`.
#[allow(clippy::too_many_arguments)]
pub fn encode_indexed_window_records_for_format_with_options(
    contig_id: u16,
    contig_name: &str,
    records: &[MergedSiteRecord],
    output_format: OutputFormat,
    compression_level: u8,
    dict: BcfStringMap,
    id_mode: VariantIdMode,
    base_seq_id: u64,
) -> Result<EncodedWindowChunk> {
    if records.is_empty() {
        let _ = bgzf_compression_level(compression_level)?;
        return Ok(EncodedWindowChunk::default());
    }
    let (_, chunk) = encode_bgzf_record_stream(
        output_format,
        compression_level,
        records.len(),
        records[0].samples.len(),
        true,
        |sink| {
            for (i, rec) in records.iter().enumerate() {
                let seq_id = base_seq_id.saturating_add(i as u64);
                sink.emit(rec.site.pos, rec.site.end_pos(), |buf| {
                    if output_format == OutputFormat::Bcf {
                        format_bcf_site_record_with_options(
                            contig_id,
                            contig_name,
                            rec,
                            dict,
                            id_mode,
                            seq_id,
                            buf,
                        );
                    } else {
                        format_site_record_with_id(contig_name, rec, id_mode, seq_id, buf);
                    }
                })?;
            }
            Ok(records.len())
        },
    )?;
    Ok(chunk)
}

pub(crate) const SITE_PAR_CHUNK_SIZE: usize = 256;

#[inline]
pub(crate) fn adaptive_site_par_chunk_size(num_samples: usize) -> usize {
    let raw = 2_097_152usize / (num_samples.max(1).saturating_mul(20));
    let aligned = (raw / 32).max(1) * 32;
    aligned.clamp(32, SITE_PAR_CHUNK_SIZE)
}

struct DirectBgzfEncoder {
    encoder: sirocco::deflate::Encoder,
    level: u8,
    staging_buf: Vec<u8>,
    compress_buf: Vec<u8>,
}

impl DirectBgzfEncoder {
    fn new(compression_level: u8) -> Result<Self> {
        let lvl = bgzf_compression_level(compression_level)?;
        Ok(Self {
            encoder: sirocco::deflate::Encoder::new(sirocco::Format::Deflate, lvl),
            level: compression_level,
            staging_buf: Vec::with_capacity(BGZF_STAGING_CAP),
            compress_buf: vec![0u8; 65_536 + 64],
        })
    }

    #[inline]
    fn ensure_level(&mut self, compression_level: u8) -> Result<()> {
        if self.level != compression_level {
            let lvl = bgzf_compression_level(compression_level)?;
            let prev = std::mem::replace(
                &mut self.encoder,
                sirocco::deflate::Encoder::with_tables(sirocco::Format::Deflate, lvl, Box::new([])),
            );
            self.encoder = sirocco::deflate::Encoder::with_tables(
                sirocco::Format::Deflate,
                lvl,
                prev.into_tables(),
            );
            self.level = compression_level;
        }
        Ok(())
    }

    #[inline]
    fn reset(&mut self) {
        self.staging_buf.clear();
        if self.staging_buf.capacity() > 4 * BGZF_MAX_BLOCK_INPUT {
            self.staging_buf = Vec::with_capacity(BGZF_STAGING_CAP);
        }
    }

    #[inline]
    fn write_record_and_vpos(
        &mut self,
        out: &mut Vec<u8>,
        format_fn: impl FnOnce(&mut Vec<u8>),
    ) -> Result<(bgzf::VirtualPosition, bgzf::VirtualPosition)> {
        let local_start =
            bgzf::VirtualPosition::try_from((out.len() as u64, self.staging_buf.len() as u16))
                .context("BGZF local start virtual position overflow")?;
        format_fn(&mut self.staging_buf);
        if self.staging_buf.len() >= BGZF_MAX_BLOCK_INPUT {
            let total = self.staging_buf.len();
            let mut off = 0usize;
            while total - off >= BGZF_MAX_BLOCK_INPUT {
                compress_bgzf_block_into(
                    &mut self.encoder,
                    &mut self.compress_buf,
                    &self.staging_buf[off..off + BGZF_MAX_BLOCK_INPUT],
                    out,
                )?;
                off += BGZF_MAX_BLOCK_INPUT;
            }
            let rem = total - off;
            if rem > 0 {
                self.staging_buf.copy_within(off..total, 0);
            }
            self.staging_buf.truncate(rem);
        }
        let local_end =
            bgzf::VirtualPosition::try_from((out.len() as u64, self.staging_buf.len() as u16))
                .context("BGZF local end virtual position overflow")?;
        Ok((local_start, local_end))
    }

    #[inline]
    fn finish_chunk(&mut self, out: &mut Vec<u8>) -> Result<()> {
        if !self.staging_buf.is_empty() {
            compress_bgzf_block_into(
                &mut self.encoder,
                &mut self.compress_buf,
                &self.staging_buf,
                out,
            )?;
            self.staging_buf.clear();
        }
        Ok(())
    }
}

thread_local! {
    static ENCODE_TLS: RefCell<Option<DirectBgzfEncoder>> = const { RefCell::new(None) };
}

#[inline]
fn with_direct_bgzf_encoder<R>(
    compression_level: u8,
    f: impl FnOnce(&mut DirectBgzfEncoder) -> Result<R>,
) -> Result<R> {
    let _ = bgzf_compression_level(compression_level)?;
    ENCODE_TLS.with(|cell| {
        let mut slot = cell.borrow_mut();
        let encoder = match slot.as_mut() {
            Some(enc) => {
                enc.ensure_level(compression_level)?;
                enc.reset();
                enc
            }
            None => slot.insert(DirectBgzfEncoder::new(compression_level)?),
        };
        let res = f(encoder);
        encoder.reset();
        res
    })
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn encode_site_slice_indexed_for_format<A: FormatAggregator>(
    contig_id: u16,
    contig_name: &str,
    sample_windows: &[PackedWindowBuffer],
    unified_window: &UnifiedWindow,
    slice_start: usize,
    slice_end: usize,
    window_end: u32,
    contig_ploidy: Option<&ContigPloidyContext>,
    filter_config: &FilterConfig,
    aggregator: &A,
    output_format: OutputFormat,
    compression_level: u8,
    base_seq_id: u64,
) -> Result<(usize, EncodedWindowChunk)> {
    let slice_len = slice_end.saturating_sub(slice_start);
    let id_mode = filter_config.id_mode;
    let dict = BcfStringMap::new_with_local_alleles(
        filter_config.extra_info,
        filter_config.emit_rnc,
        filter_config.local_alleles,
    );
    let mut cur_seq_id = base_seq_id;

    encode_bgzf_record_stream(
        output_format,
        compression_level,
        slice_len,
        sample_windows.len(),
        true,
        |sink| {
            for_each_genotyped_site_slice_indexed(
                sample_windows,
                unified_window,
                slice_start,
                slice_end,
                window_end,
                contig_ploidy,
                filter_config,
                aggregator,
                |rec| {
                    let seq_id = cur_seq_id;
                    cur_seq_id = cur_seq_id.saturating_add(1);
                    sink.emit(rec.site.pos, rec.site.end_pos(), |buf| {
                        if output_format == OutputFormat::Bcf {
                            format_bcf_site_record_with_options(
                                contig_id,
                                contig_name,
                                rec,
                                dict,
                                id_mode,
                                seq_id,
                                buf,
                            );
                        } else {
                            format_site_record_with_id(contig_name, rec, id_mode, seq_id, buf);
                        }
                    })
                },
            )
        },
    )
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
pub(crate) const OUTPUT_CACHE_RECLAIM_INTERVAL: u64 = 32 * 1024 * 1024;
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
pub(crate) const OUTPUT_CACHE_ALIGN: u64 = 4 * 1024 * 1024;
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
pub(crate) const OUTPUT_CACHE_EVICT_LAG: u64 = 256 * 1024 * 1024;
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
pub(crate) const OUTPUT_CACHE_SWEEP_LAG: u64 = 1536 * 1024 * 1024;

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct OutputCachePolicy {
    pub(crate) reclaim_interval: u64,
    pub(crate) evict_lag: u64,
    pub(crate) sweep_lag: u64,
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
impl OutputCachePolicy {
    pub(crate) const fn cohort_default() -> Self {
        Self {
            reclaim_interval: OUTPUT_CACHE_RECLAIM_INTERVAL,
            evict_lag: OUTPUT_CACHE_EVICT_LAG,
            sweep_lag: OUTPUT_CACHE_SWEEP_LAG,
        }
    }

    pub(crate) const fn export_multi_writer() -> Self {
        Self {
            reclaim_interval: 4 * 1024 * 1024,
            evict_lag: 16 * 1024 * 1024,
            sweep_lag: 64 * 1024 * 1024,
        }
    }
}

/// Phase timing breakdown (in microseconds) for a single `CohortVcfWriter` write call.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct WriterBatchTiming {
    pub idx_us: u64,
    pub write_us: u64,
    pub reclaim_us: u64,
}

impl WriterBatchTiming {
    #[inline]
    pub fn total_us(self) -> u64 {
        self.idx_us + self.write_us + self.reclaim_us
    }
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct OutputReclaimPlan {
    pub(crate) evict_range: Option<(u64, u64)>,
    pub(crate) sweep_range: Option<(u64, u64)>,
    pub(crate) next_sync_offset: u64,
    pub(crate) next_evict_offset: u64,
    pub(crate) next_sweep_offset: u64,
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
#[inline]
pub(crate) fn plan_output_cache_reclaim(
    kernel_written: u64,
    last_sync_offset: u64,
    last_evict_offset: u64,
    last_sweep_offset: u64,
) -> Option<OutputReclaimPlan> {
    plan_output_cache_reclaim_with_policy(
        kernel_written,
        last_sync_offset,
        last_evict_offset,
        last_sweep_offset,
        OutputCachePolicy::cohort_default(),
    )
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
#[inline]
pub(crate) fn plan_output_cache_reclaim_with_policy(
    kernel_written: u64,
    last_sync_offset: u64,
    last_evict_offset: u64,
    last_sweep_offset: u64,
    policy: OutputCachePolicy,
) -> Option<OutputReclaimPlan> {
    if kernel_written.saturating_sub(last_sync_offset) < policy.reclaim_interval {
        return None;
    }
    let sync_end = kernel_written & !(OUTPUT_CACHE_ALIGN - 1);
    if sync_end <= last_sync_offset {
        return None;
    }
    let evict_end = sync_end.saturating_sub(policy.evict_lag) & !(OUTPUT_CACHE_ALIGN - 1);
    let evict_range =
        (evict_end > last_evict_offset).then_some((last_evict_offset, evict_end - last_evict_offset));
    let sweep_end = sync_end.saturating_sub(policy.sweep_lag) & !(OUTPUT_CACHE_ALIGN - 1);
    let sweep_range =
        (sweep_end > last_sweep_offset).then_some((last_sweep_offset, sweep_end - last_sweep_offset));
    Some(OutputReclaimPlan {
        evict_range,
        sweep_range,
        next_sync_offset: sync_end,
        next_evict_offset: evict_end.max(last_evict_offset),
        next_sweep_offset: sweep_end.max(last_sweep_offset),
    })
}

/// Sequential output writer that accepts pre-compressed BGZF Micro-Window byte buffers
/// in genomic order and builds a `.tbi` or `.csi` index on the fly.
pub struct CohortVcfWriter {
    inner: BufWriter<File>,
    output_format: OutputFormat,
    compressed_offset: u64,
    last_sync_offset: u64,
    last_evict_offset: u64,
    last_sweep_offset: u64,
    cache_policy: OutputCachePolicy,
    indexer: Option<OnTheFlyIndexer>,
}

impl CohortVcfWriter {
    /// Creates a new output `.vcf.gz`/`.bgz` or `.bcf` file with provenance, opt-in `INFO`,
    /// and `FORMAT/RNC` metadata.
    pub fn create_with_metadata(
        output_path: &Path,
        contigs: &[ContigInfo],
        sample_names: &[String],
        index_format: OutputIndexFormat,
        compression_level: u8,
        metadata: &HeaderMetadata,
    ) -> Result<Self> {
        let _ = bgzf_compression_level(compression_level)?;
        let output_format = OutputFormat::from_path(output_path)?;
        let header_bytes = match output_format {
            OutputFormat::VcfBgzf => format_vcf_header_with_metadata(contigs, sample_names, metadata),
            OutputFormat::Bcf => format_bcf_header_with_metadata(contigs, sample_names, metadata),
        };
        Self::create_from_header_bytes(
            output_path,
            output_format,
            contigs,
            &header_bytes,
            index_format,
            compression_level,
            4 * 1024 * 1024,
            OutputCachePolicy::cohort_default(),
        )
    }

    /// Creates a new `.vcf.gz`/`.bgz` file using pre-built raw VCF header bytes and a custom
    /// output `BufWriter` buffer capacity.
    pub fn create_with_raw_vcf_header(
        output_path: &Path,
        contigs: &[ContigInfo],
        raw_header_bytes: &[u8],
        index_format: OutputIndexFormat,
        compression_level: u8,
        buf_capacity: usize,
    ) -> Result<Self> {
        let _ = bgzf_compression_level(compression_level)?;
        let output_format = OutputFormat::from_path(output_path)?;
        if output_format != OutputFormat::VcfBgzf {
            bail!(
                "raw VCF header writer requires .vcf.gz or .bgz output path (got {})",
                output_path.display()
            );
        }
        Self::create_from_header_bytes(
            output_path,
            output_format,
            contigs,
            raw_header_bytes,
            index_format,
            compression_level,
            buf_capacity.max(64 * 1024),
            OutputCachePolicy::export_multi_writer(),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn create_from_header_bytes(
        output_path: &Path,
        output_format: OutputFormat,
        contigs: &[ContigInfo],
        header_bytes: &[u8],
        index_format: OutputIndexFormat,
        compression_level: u8,
        buf_capacity: usize,
        cache_policy: OutputCachePolicy,
    ) -> Result<Self> {
        let file = File::create(output_path)
            .with_context(|| format!("failed to create output file {}", output_path.display()))?;
        let mut inner = BufWriter::with_capacity(buf_capacity, file);

        let compressed_header = compress_bgzf_chunk_with_level(header_bytes, compression_level)?;
        inner.write_all(&compressed_header)?;
        let compressed_offset = compressed_header.len() as u64;

        // BCF2 binary files cannot use Tabix (.tbi) line-based indexing; automatically use CSI (.bcf.csi)
        let effective_index_format = match (output_format, index_format) {
            (OutputFormat::Bcf, OutputIndexFormat::Tbi) => OutputIndexFormat::Csi,
            (_, fmt) => fmt,
        };

        let indexer = OnTheFlyIndexer::new(output_path, effective_index_format, contigs);

        Ok(Self {
            inner,
            output_format,
            compressed_offset,
            last_sync_offset: 0,
            last_evict_offset: 0,
            last_sweep_offset: 0,
            cache_policy,
            indexer,
        })
    }

    /// Evicts clean output pages behind a trailing cursor on Linux so large cohort runs
    /// and multi-writer exports do not bloat the node/cgroup page cache.
    #[inline]
    fn maybe_reclaim_output_cache(&mut self) {
        #[cfg(target_os = "linux")]
        {
            let kernel_written = self
                .compressed_offset
                .saturating_sub(self.inner.buffer().len() as u64);
            let Some(plan) = plan_output_cache_reclaim_with_policy(
                kernel_written,
                self.last_sync_offset,
                self.last_evict_offset,
                self.last_sweep_offset,
                self.cache_policy,
            ) else {
                return;
            };
            let file = self.inner.get_ref();
            if let Some((offset, len)) = plan.evict_range {
                crate::index::fadvise_dontneed_range(file, offset, len);
            }
            if let Some((offset, len)) = plan.sweep_range {
                crate::index::fadvise_dontneed_range(file, offset, len);
            }
            self.last_sync_offset = plan.next_sync_offset;
            self.last_evict_offset = plan.next_evict_offset;
            self.last_sweep_offset = plan.next_sweep_offset;
        }
        #[cfg(not(target_os = "linux"))]
        {
            let _ = (
                self.last_sync_offset,
                self.last_evict_offset,
                self.last_sweep_offset,
                self.cache_policy,
            );
        }
    }

    /// Returns the detected [`OutputFormat`] (`VcfBgzf` or `Bcf`) for this writer.
    #[inline]
    pub fn output_format(&self) -> OutputFormat {
        self.output_format
    }

    /// Appends a pre-encoded `EncodedWindowChunk` to the output stream, updates the on-the-fly
    /// `.tbi` or `.csi` index, and returns microsecond breakdown `(idx_us, write_us, reclaim_us)`.
    pub fn write_encoded_window_timed(
        &mut self,
        contig_name: &str,
        chunk: &EncodedWindowChunk,
    ) -> Result<WriterBatchTiming> {
        if chunk.bytes.is_empty() {
            return Ok(WriterBatchTiming::default());
        }
        let base_offset = self.compressed_offset;
        let t_idx = Instant::now();
        if let Some(indexer) = &mut self.indexer {
            for entry in &chunk.index_entries {
                let global_start = shift_virtual_position(entry.local_start_vpos, base_offset)?;
                let global_end = shift_virtual_position(entry.local_end_vpos, base_offset)?;
                indexer.add_record(
                    contig_name,
                    entry.start_pos,
                    entry.end_pos,
                    Chunk::new(global_start, global_end),
                )?;
            }
        }
        let idx_us = t_idx.elapsed().as_micros() as u64;

        let t_write = Instant::now();
        self.inner.write_all(&chunk.bytes)?;
        self.compressed_offset += chunk.bytes.len() as u64;
        let write_us = t_write.elapsed().as_micros() as u64;

        let t_reclaim = Instant::now();
        self.maybe_reclaim_output_cache();
        let reclaim_us = t_reclaim.elapsed().as_micros() as u64;

        Ok(WriterBatchTiming {
            idx_us,
            write_us,
            reclaim_us,
        })
    }

    /// Appends a pre-encoded `EncodedWindowChunk` to the output stream and updates the on-the-fly
    /// `.tbi` or `.csi` index by shifting each record's local virtual position by `self.compressed_offset`.
    pub fn write_encoded_window(
        &mut self,
        contig_name: &str,
        chunk: &EncodedWindowChunk,
    ) -> Result<()> {
        let _ = self.write_encoded_window_timed(contig_name, chunk)?;
        Ok(())
    }

    /// Appends the final 28-byte BGZF EOF marker, flushes and closes the VCF/BCF file handle,
    /// and writes the on-the-fly `.tbi` or `.csi` index file if enabled.
    pub fn finish_with_index(self) -> Result<Option<PathBuf>> {
        let Self {
            mut inner,
            indexer,
            last_sweep_offset,
            ..
        } = self;
        inner.write_all(&BGZF_EOF_BLOCK)?;
        inner.flush()?;
        crate::index::fadvise_dontneed_to_eof(inner.get_ref(), last_sweep_offset);
        drop(inner);
        match indexer {
            Some(indexer) => Ok(Some(indexer.finish()?)),
            None => Ok(None),
        }
    }

    /// Appends the final 28-byte BGZF EOF marker, flushes the file,
    /// and writes any configured index file.
    pub fn finish(self) -> Result<()> {
        let _ = self.finish_with_index()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyper::{RichInfoFields, SampleGenotypeCall};
    use crate::index::LoadedIndex;
    use crate::schema::{CompactSlice, FilterStatus};
    use crate::unifier::UnifiedSite;
    use crate::compact_slice;
    use std::io::{BufRead, Read};
    use tempfile::tempdir;

    #[test]
    fn test_parallel_bgzf_window_concatenation_and_on_the_fly_indexing() -> Result<()> {
        for index_format in [OutputIndexFormat::Tbi, OutputIndexFormat::Csi] {
            let dir = tempdir()?;
            let out_path = dir.path().join("merged.vcf.gz");

            let contigs = vec![ContigInfo {
                id: 0,
                name: "chr1".to_string(),
                length: Some(100_000),
            }];
            let samples = vec!["HG001".to_string(), "HG002".to_string()];

            let mut writer = CohortVcfWriter::create_with_metadata(
                &out_path,
                &contigs,
                &samples,
                index_format,
                DEFAULT_BGZF_COMPRESSION_LEVEL,
                &HeaderMetadata::default(),
            )?;
            assert_eq!(writer.output_format(), OutputFormat::VcfBgzf);

            let rec1 = MergedSiteRecord {
                site: UnifiedSite {
                    pos: 100,
                    ref_allele: compact_slice![b'A'],
                    alt_alleles: compact_slice![compact_slice![b'G']],
                    uncalled_alts: compact_slice![],
                    qual: 50.0,
                },
                samples: SampleColumns::from_calls(
                    1,
                    vec![
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                            phased: false,
                            ft: Some(FilterStatus::Pass),
                            gq: Some(45),
                            dp: Some(30),
                            min_dp: None,
                            laa: vec![],
                            ad: vec![15, 15],
                            vaf: vec![0.5],
                            pl: vec![45, 0, 50],
                            ps: None,
                            rnc: [NoCallReason::None; 2],
                        },
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                            phased: false,
                            ft: Some(FilterStatus::Pass),
                            gq: Some(50),
                            dp: Some(32),
                            min_dp: Some(28),
                            laa: vec![],
                            ad: vec![28, 0],
                            vaf: vec![],
                            pl: vec![0, 60, 600],
                            ps: None,
                            rnc: [NoCallReason::None; 2],
                        },
                    ],
                ),
                info_dp: 62,
                rich_info: RichInfoFields::default(),
                filter: SiteFilter::PASS,
                info_ns: 2,
                info_an: 4,
                info_ac: compact_slice![1],
                info_af: compact_slice![0.25],
                info_aq: CompactSlice::new(),
            };

            let rec2 = MergedSiteRecord {
                site: UnifiedSite {
                    pos: 50_000,
                    ref_allele: compact_slice![b'C'],
                    alt_alleles: compact_slice![compact_slice![b'T']],
                    uncalled_alts: compact_slice![compact_slice![b'A']],
                    qual: 80.0,
                },
                samples: SampleColumns::from_calls(
                    1,
                    vec![
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
                            phased: false,
                            ft: None,
                            gq: None,
                            dp: None,
                            min_dp: None,
                            laa: vec![],
                            ad: vec![],
                            vaf: vec![],
                            pl: vec![],
                            ps: None,
                            rnc: [NoCallReason::None; 2],
                        },
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                            phased: true,
                            ft: Some(FilterStatus::LowQual),
                            gq: Some(60),
                            dp: Some(40),
                            min_dp: None,
                            laa: vec![],
                            ad: vec![0, 40],
                            vaf: vec![1.0],
                            pl: vec![800, 120, 0],
                            ps: Some(50_000),
                            rnc: [NoCallReason::None; 2],
                        },
                    ],
                ),
                info_dp: 40,
                rich_info: RichInfoFields::default(),
                filter: SiteFilter::LOW_QUAL.with(SiteFilter::LOW_CALL_RATE),
                info_ns: 1,
                info_an: 2,
                info_ac: compact_slice![2],
                info_af: compact_slice![1.0],
                info_aq: CompactSlice::new(),
            };

            // Compress two windows independently and concatenate them with on-the-fly indexing
            let chunk1 = encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                &[rec1],
                OutputFormat::VcfBgzf,
                DEFAULT_BGZF_COMPRESSION_LEVEL,
                BcfStringMap::default(),
                VariantIdMode::None,
                0,
            )?;
            let chunk2 = encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                &[rec2],
                OutputFormat::VcfBgzf,
                DEFAULT_BGZF_COMPRESSION_LEVEL,
                BcfStringMap::default(),
                VariantIdMode::None,
                0,
            )?;

            writer.write_encoded_window("chr1", &chunk1)?;
            writer.write_encoded_window("chr1", &chunk2)?;
            let idx_path = writer.finish_with_index()?.expect("expected index path");
            assert!(idx_path.exists());

            // 1. Decompress the entire concatenated BGZF file
            let mut reader = bgzf::io::Reader::new(File::open(&out_path)?);
            let mut decompressed = String::new();
            reader.read_to_string(&mut decompressed)?;

            assert!(decompressed.contains("##fileformat=VCFv4.2\n"));
            assert!(decompressed.contains("##contig=<ID=chr1,length=100000>\n"));
            assert!(
                decompressed.contains(
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001\tHG002\n"
                )
            );
            assert!(decompressed.contains(
                "chr1\t100\t.\tA\tG\t50.0\tPASS\tDP=62;NS=2;AN=4;AC=1;AF=0.25\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT\t0/1:45:30:.:15,15:0.5:45,0,50:PASS\t0/0:50:32:28:28,0:.:0,60,600:PASS\n"
            ));
            assert!(decompressed.contains(
                "chr1\t50000\t.\tC\tT\t80.0\tLowQual;LowCallRate\tDP=40;NS=1;AN=2;AC=2;AF=1;UNCALLED=A\tGT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS\t./.:.:.:.:.:.:.:.:.\t1|1:60:40:.:0,40:1:800,120,0:LowQual:50000\n"
            ));

            // 2. Load the generated .tbi/.csi index via LoadedIndex and seek directly to window 2 (pos 50,000)
            let loaded_idx = LoadedIndex::load_for_vcf(&out_path)?;
            let chunks = loaded_idx.query_chunks("chr1", 49_000, 51_000)?;
            assert!(!chunks.is_empty());

            let mut seek_reader = bgzf::io::Reader::new(File::open(&out_path)?);
            seek_reader.seek(chunks[0].start())?;
            let mut line = String::new();
            seek_reader.read_line(&mut line)?;
            assert!(
                line.starts_with("chr1\t50000\t.\tC\tT\t"),
                "expected to seek directly to chr1:50000, got: {}",
                line
            );
        }

        Ok(())
    }

    #[test]
    fn test_bcf_encoding_and_on_the_fly_csi_indexing() -> Result<()> {
        use noodles::bcf;
        use noodles::vcf::variant::RecordBuf;

        let dir = tempdir()?;
        let out_path = dir.path().join("merged.bcf");

        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(100_000),
        }];
        let samples = vec!["HG001".to_string(), "HG002".to_string()];

        // Even when created with default Tbi, a .bcf path automatically upgrades to .bcf.csi
        let mut writer = CohortVcfWriter::create_with_metadata(
            &out_path,
            &contigs,
            &samples,
            OutputIndexFormat::Tbi,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
            &HeaderMetadata::default(),
        )?;
        assert_eq!(writer.output_format(), OutputFormat::Bcf);
        assert!(OutputFormat::from_path(Path::new("cohort.vcf")).is_err());

        let rec1 = MergedSiteRecord {
            site: UnifiedSite {
                pos: 100,
                ref_allele: compact_slice![b'A'],
                alt_alleles: compact_slice![compact_slice![b'G']],
                uncalled_alts: compact_slice![],
                qual: 50.0,
            },
            samples: SampleColumns::from_calls(
                1,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        phased: false,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(45),
                        dp: Some(30),
                        min_dp: None,
                        laa: vec![],
                        ad: vec![15, 15],
                        vaf: vec![0.5],
                        pl: vec![45, 0, 50],
                        ps: None,
                        rnc: [NoCallReason::None; 2],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        phased: false,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(50),
                        dp: Some(32),
                        min_dp: Some(28),
                        laa: vec![],
                        ad: vec![28, 0],
                        vaf: vec![],
                        pl: vec![0, 60, 600],
                        ps: None,
                        rnc: [NoCallReason::None; 2],
                    },
                ],
            ),
            info_dp: 62,
            rich_info: RichInfoFields::default(),
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 4,
            info_ac: compact_slice![1],
            info_af: compact_slice![0.25],
            info_aq: compact_slice![45],
        };

        let rec2 = MergedSiteRecord {
            site: UnifiedSite {
                pos: 50_000,
                ref_allele: compact_slice![b'C'],
                alt_alleles: compact_slice![compact_slice![b'T']],
                uncalled_alts: compact_slice![compact_slice![b'A']],
                qual: 80.0,
            },
            samples: SampleColumns::from_calls(
                1,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
                        phased: false,
                        ft: None,
                        gq: None,
                        dp: None,
                        min_dp: None,
                        laa: vec![],
                        ad: vec![],
                        vaf: vec![],
                        pl: vec![],
                        ps: None,
                        rnc: [NoCallReason::None; 2],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                        phased: true,
                        ft: Some(FilterStatus::LowQual),
                        gq: Some(60),
                        dp: Some(40),
                        min_dp: None,
                        laa: vec![],
                        ad: vec![0, 40],
                        vaf: vec![1.0],
                        pl: vec![800, 120, 0],
                        ps: Some(50_000),
                        rnc: [NoCallReason::None; 2],
                    },
                ],
            ),
            info_dp: 40,
            rich_info: RichInfoFields::default(),
            filter: SiteFilter::LOW_QUAL.with(SiteFilter::LOW_CALL_RATE),
            info_ns: 1,
            info_an: 2,
            info_ac: compact_slice![2],
            info_af: compact_slice![1.0],
            info_aq: compact_slice![120],
        };

        let chunk1 = encode_indexed_window_records_for_format_with_options(
            0,
            "chr1",
            &[rec1],
            OutputFormat::Bcf,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
            BcfStringMap::default(),
            VariantIdMode::None,
            0,
        )?;
        let chunk2 = encode_indexed_window_records_for_format_with_options(
            0,
            "chr1",
            &[rec2],
            OutputFormat::Bcf,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
            BcfStringMap::default(),
            VariantIdMode::None,
            0,
        )?;

        writer.write_encoded_window("chr1", &chunk1)?;
        writer.write_encoded_window("chr1", &chunk2)?;
        let idx_path = writer.finish_with_index()?.expect("expected .bcf.csi path");
        assert!(idx_path.exists());
        assert!(idx_path.to_string_lossy().ends_with(".bcf.csi"));

        // 1. Decode the entire BCF2 file using noodles::bcf::io::Reader and full RecordBuf conversion
        let mut bcf_reader = bcf::io::Reader::new(File::open(&out_path)?);
        let header = bcf_reader.read_header()?;
        assert_eq!(header.sample_names().len(), 2);
        assert_eq!(header.sample_names()[0], "HG001");
        assert_eq!(header.sample_names()[1], "HG002");

        let mut decoded_records = Vec::new();
        for res in bcf_reader.records() {
            let record = res?;
            let rec_buf = RecordBuf::try_from_variant_record(&header, &record)?;
            let chrom = rec_buf.reference_sequence_name().to_string();
            let pos = usize::from(rec_buf.variant_start().unwrap());
            let qual = rec_buf.quality_score().unwrap();
            let ref_bases = rec_buf.reference_bases().to_string();
            let alt_bases: Vec<String> = rec_buf
                .alternate_bases()
                .as_ref()
                .iter()
                .map(|a| a.clone().unwrap_or_else(|| ".".to_string()))
                .collect();
            decoded_records.push((chrom, pos, qual, ref_bases, alt_bases));
        }
        assert_eq!(
            decoded_records,
            vec![
                (
                    "chr1".to_string(),
                    100,
                    50.0,
                    "A".to_string(),
                    vec!["G".to_string()]
                ),
                (
                    "chr1".to_string(),
                    50_000,
                    80.0,
                    "C".to_string(),
                    vec!["T".to_string()]
                )
            ]
        );

        // 2. Seek directly to the second window (chr1:50000) using the on-the-fly .bcf.csi index
        let loaded_idx = LoadedIndex::load_for_vcf(&out_path)?;
        let chunks = loaded_idx.query_chunks("chr1", 49_000, 51_000)?;
        assert_eq!(chunks.len(), 1);

        let mut seek_bcf = bcf::io::Reader::new(File::open(&out_path)?);
        let seek_header = seek_bcf.read_header()?;
        seek_bcf.get_mut().seek(chunks[0].start())?;
        let mut rec = bcf::Record::default();
        let bytes = seek_bcf.read_record(&mut rec)?;
        assert!(bytes > 0);
        assert_eq!(
            rec.reference_sequence_name(seek_header.string_maps())?,
            "chr1"
        );
        assert_eq!(
            usize::from(rec.variant_start().transpose()?.unwrap()),
            50_000
        );

        Ok(())
    }

    #[test]
    fn test_format_clean_float_matches_ryu_across_unit_interval() {
        let mut ryu_buf = ryu::Buffer::new();
        let mut fast_out = Vec::new();
        let mut ref_out = Vec::new();

        for k in 0..=10_000u32 {
            let val = (k as f64 / 10_000.0) as f32;
            fast_out.clear();
            ref_out.clear();

            format_clean_float(val, &mut ryu_buf, &mut fast_out);

            let rounded = round_clean_float(val);
            let s = ryu_buf.format_finite(rounded);
            let s = s.strip_suffix(".0").unwrap_or(s);
            ref_out.extend_from_slice(s.as_bytes());

            assert_eq!(
                std::str::from_utf8(&fast_out).unwrap(),
                std::str::from_utf8(&ref_out).unwrap(),
                "mismatch for k={} (val={})",
                k,
                val
            );
        }

        // Also verify rare < 0.001 values and edge cases
        for val in [0.0f32, 0.000123, 0.0005, 0.000999, 0.5, 0.99999, 1.0, 2.5] {
            fast_out.clear();
            ref_out.clear();
            format_clean_float(val, &mut ryu_buf, &mut fast_out);
            let rounded = round_clean_float(val);
            let s = ryu_buf.format_finite(rounded);
            let s = s.strip_suffix(".0").unwrap_or(s);
            ref_out.extend_from_slice(s.as_bytes());
            assert_eq!(fast_out, ref_out, "mismatch for val={val}");
        }
    }

    #[test]
    fn test_reusable_bgzf_writer_levels_and_virtual_positions() -> Result<()> {
        use crate::genotyper::DefaultDeepVariantAggregator;
        use crate::index::LoadedIndex;
        use crate::schema::{RefBlock, VariantRecord};
        use crate::unifier::unify_window_sites_with_carriers;
        use noodles::bcf;

        let dir = tempdir()?;
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(500_000),
        }];
        let samples = vec!["HG001".to_string(), "HG002".to_string()];

        // Out-of-range level must fail cleanly.
        assert!(bgzf_compression_level(10).is_err());
        assert!(bgzf_compression_level(13).is_err());

        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord::from_parts(100, 50.0, FilterStatus::Pass, b"A".as_slice().into(), compact_slice![b"G".as_slice().into()], compact_slice![15, 15, 0], compact_slice![0.5, 0.0], compact_slice![45, 0, 50, 99, 99, 990], [GenotypeAllele::REF, GenotypeAllele::allele(1)], false, 45, 30, None, None));
        s0.variants.push(VariantRecord::from_parts(20_000, 60.0, FilterStatus::Pass, b"C".as_slice().into(), compact_slice![b"T".as_slice().into()], compact_slice![0, 40, 0], compact_slice![1.0, 0.0], compact_slice![120, 40, 0, 120, 40, 120], [GenotypeAllele::allele(1), GenotypeAllele::allele(1)], false, 60, 40, None, None));
        s0.variants.push(VariantRecord::from_parts(50_000, 80.0, FilterStatus::Pass, b"G".as_slice().into(), compact_slice![b"A".as_slice().into()], compact_slice![18, 18, 0], compact_slice![0.5, 0.0], compact_slice![55, 0, 60, 99, 99, 990], [GenotypeAllele::REF, GenotypeAllele::allele(1)], false, 55, 36, None, None));
        let mut s1 = PackedWindowBuffer::new();
        s1.ref_blocks
            .push(RefBlock::new(1, 100_000, 30, 50, 500, 40, 0));

        let sample_windows = vec![s0, s1];
        let unified = unify_window_sites_with_carriers(
            &sample_windows,
            1,
            100_000,
            None,
            None,
            true,
        );
        assert_eq!(unified.sites.len(), 3);

        // Encode 4 consecutive slices on the SAME thread across levels 0, 4, 4, 6 -> verifying
        // reusable writer reset, `base_cpos` subtraction, and level-switching.
        let aggregator = DefaultDeepVariantAggregator;
        let filter_cfg = FilterConfig::default();

        let (n0, c0) = encode_site_slice_indexed_for_format(
            0,
            "chr1",
            &sample_windows,
            &unified,
            0,
            1,
            100_000,
            None,
            &filter_cfg,
            &aggregator,
            OutputFormat::Bcf,
            0,
            1,
        )?;
        let (n1, c1) = encode_site_slice_indexed_for_format(
            0,
            "chr1",
            &sample_windows,
            &unified,
            1,
            2,
            100_000,
            None,
            &filter_cfg,
            &aggregator,
            OutputFormat::Bcf,
            4,
            2,
        )?;
        let (n2, c2) = encode_site_slice_indexed_for_format(
            0,
            "chr1",
            &sample_windows,
            &unified,
            2,
            3,
            100_000,
            None,
            &filter_cfg,
            &aggregator,
            OutputFormat::Bcf,
            6,
            3,
        )?;
        assert_eq!((n0, n1, n2), (1, 1, 1));
        assert_eq!(c0.index_entries[0].local_start_vpos.compressed(), 0);
        assert_eq!(c1.index_entries[0].local_start_vpos.compressed(), 0);
        assert_eq!(c2.index_entries[0].local_start_vpos.compressed(), 0);
        assert_eq!(c0.index_entries[0].local_start_vpos.uncompressed(), 0);
        assert_eq!(c1.index_entries[0].local_start_vpos.uncompressed(), 0);
        assert_eq!(c2.index_entries[0].local_start_vpos.uncompressed(), 0);

        let out_path = dir.path().join("reused.bcf");
        let mut writer = CohortVcfWriter::create_with_metadata(
            &out_path,
            &contigs,
            &samples,
            OutputIndexFormat::Csi,
            1,
            &HeaderMetadata::default(),
        )?;
        writer.write_encoded_window("chr1", &c0)?;
        writer.write_encoded_window("chr1", &c1)?;
        writer.write_encoded_window("chr1", &c2)?;
        writer.finish_with_index()?;

        let mut reader = bcf::io::Reader::new(File::open(&out_path)?);
        let header = reader.read_header()?;
        let mut positions = Vec::new();
        let mut rec = bcf::Record::default();
        while reader.read_record(&mut rec)? > 0 {
            positions.push(usize::from(rec.variant_start().transpose()?.unwrap()));
        }
        assert_eq!(positions, vec![100, 20_000, 50_000]);

        let idx = LoadedIndex::load_for_vcf(&out_path)?;
        let chunks = idx.query_chunks("chr1", 49_500, 50_500)?;
        assert_eq!(chunks.len(), 1);
        let mut seek_bcf = bcf::io::Reader::new(File::open(&out_path)?);
        let _ = seek_bcf.read_header()?;
        seek_bcf.get_mut().seek(chunks[0].start())?;
        assert!(seek_bcf.read_record(&mut rec)? > 0);
        assert_eq!(
            usize::from(rec.variant_start().transpose()?.unwrap()),
            50_000
        );
        assert_eq!(header.sample_names().len(), 2);

        Ok(())
    }

    #[test]
    fn test_plan_output_cache_reclaim_dual_cursor_and_4mib_alignment() {
        let mib = 1024 * 1024u64;

        // Below 32 MiB interval -> no action
        assert_eq!(plan_output_cache_reclaim(31 * mib, 0, 0, 0), None);

        // 35 MiB written -> aligns down to 32 MiB, no eviction yet (< 256 MiB)
        let p1 = plan_output_cache_reclaim(35 * mib, 0, 0, 0).unwrap();
        assert_eq!(p1.evict_range, None);
        assert_eq!(p1.sweep_range, None);
        assert_eq!(p1.next_sync_offset, 32 * mib);

        // At 265 MiB -> aligns to 264 MiB, evicts [0, 8 MiB)
        let p2 = plan_output_cache_reclaim(265 * mib, 224 * mib, 0, 0).unwrap();
        assert_eq!(p2.evict_range, Some((0, 8 * mib)));
        assert_eq!(p2.sweep_range, None);
        assert_eq!(p2.next_sync_offset, 264 * mib);
        assert_eq!(p2.next_evict_offset, 8 * mib);

        // At 1600 MiB -> evicts [1312, 1344), sweeps [32, 64)
        let p3 = plan_output_cache_reclaim(1600 * mib, 1568 * mib, 1312 * mib, 32 * mib).unwrap();
        assert_eq!(p3.evict_range, Some((1312 * mib, 32 * mib)));
        assert_eq!(p3.sweep_range, Some((32 * mib, 32 * mib)));
        assert_eq!(p3.next_sweep_offset, 64 * mib);
    }

    #[test]
    fn test_adaptive_site_par_chunk_size() {
        assert_eq!(adaptive_site_par_chunk_size(1), 256);
        assert_eq!(adaptive_site_par_chunk_size(10), 256);
        assert_eq!(adaptive_site_par_chunk_size(100), 256);
        assert_eq!(adaptive_site_par_chunk_size(365), 256);
        assert_eq!(adaptive_site_par_chunk_size(500), 192);
        assert_eq!(adaptive_site_par_chunk_size(1000), 96);
        assert_eq!(adaptive_site_par_chunk_size(2000), 32);
        assert_eq!(adaptive_site_par_chunk_size(5000), 32);
    }

    #[test]
    fn test_direct_bgzf_encoder_multiblock_and_exact_boundary() -> Result<()> {
        use noodles::bcf;
        use std::io::Read;

        let dir = tempdir()?;
        let out_path = dir.path().join("multiblock.bcf");
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(500_000),
        }];

        // Large cohort (> 3,500 samples) guarantees a single BCF record exceeds BGZF_MAX_BLOCK_INPUT (65,280 B),
        // exercising multi-block flushing inside a single `write_record_and_vpos` call and CSI seeking across it.
        let num_samples = 3600usize;
        let samples: Vec<String> = (0..num_samples).map(|i| format!("S{i:04}")).collect();
        let make_rec = |pos: u32, gq_base: u8| -> MergedSiteRecord {
            let mut cols = SampleColumns::with_capacity(num_samples, 1);
            cols.prepare_for_site(num_samples, 1, false);
            for i in 0..num_samples {
                if i == 0 {
                    cols.gt0[i] = GenotypeAllele::REF;
                    cols.gt1[i] = GenotypeAllele::allele(1);
                    cols.gq[i] = 40;
                    cols.dp[i] = 30;
                    cols.min_dp[i] = i32::MIN;
                    cols.ad_len[i] = 2;
                    cols.ad_data[i * 2] = 15;
                    cols.ad_data[i * 2 + 1] = 15;
                    cols.vaf_len[i] = 1;
                    cols.vaf_data[i] = 0.5;
                    cols.any_vaf = true;
                    cols.pl_len[i] = 3;
                    cols.pl_data[i * 3] = 40;
                    cols.pl_data[i * 3 + 1] = 0;
                    cols.pl_data[i * 3 + 2] = 50;
                    cols.ft[i] = FilterStatus::Pass as u8;
                    cols.max_ad_len = cols.max_ad_len.max(2);
                    cols.max_pl_len = cols.max_pl_len.max(3);
                    cols.max_vaf_len = cols.max_vaf_len.max(1);
                    cols.max_gq = cols.max_gq.max(40);
                    cols.max_dp = cols.max_dp.max(30);
                    cols.max_ad = cols.max_ad.max(15);
                    cols.max_pl = cols.max_pl.max(50);
                    cols.max_ft_len = cols.max_ft_len.max(4);
                } else {
                    cols.write_autosomal_ref_block_fast_at(
                        i,
                        gq_base + (i % 10) as u8,
                        28,
                        25,
                        60,
                        600,
                        FilterStatus::Pass,
                        1,
                    );
                }
            }
            MergedSiteRecord {
                site: UnifiedSite {
                    pos,
                    ref_allele: b"A".as_slice().into(),
                    alt_alleles: compact_slice![b"G".as_slice().into()],
                    uncalled_alts: compact_slice![],
                    qual: 55.0,
                },
                samples: cols,
                info_dp: (num_samples as u32) * 28,
                rich_info: RichInfoFields::default(),
                filter: SiteFilter::PASS,
                info_ns: num_samples as u32,
                info_an: (num_samples as u32) * 2,
                info_ac: compact_slice![1],
                info_af: compact_slice![1.0 / (2 * num_samples) as f32],
                info_aq: compact_slice![40],
            }
        };

        let rec_small = make_rec(100, 30);
        let rec_big = make_rec(50_000, 31);
        let rec_tail = make_rec(120_000, 32);

        // Verify single record BCF payload is > BGZF_MAX_BLOCK_INPUT (65,280 bytes)
        let mut probe_bcf = Vec::new();
        format_bcf_site_record(0, &rec_big, &mut probe_bcf);
        assert!(probe_bcf.len() > BGZF_MAX_BLOCK_INPUT);

        // Test exact BGZF_MAX_BLOCK_INPUT boundary roundtrip across levels 0, 1, 4, 6
        let exact_payload: Vec<u8> = (0..BGZF_MAX_BLOCK_INPUT)
            .map(|i| ((i * 73 + 11) & 0xff) as u8)
            .collect();
        for lvl in [0u8, 1, 4, 6] {
            let compressed = compress_bgzf_chunk_with_level(&exact_payload, lvl)?;
            let mut full = compressed;
            full.extend_from_slice(&BGZF_EOF_BLOCK);
            let mut dec = Vec::new();
            bgzf::io::Reader::new(std::io::Cursor::new(full)).read_to_end(&mut dec)?;
            assert_eq!(dec, exact_payload);
        }

        let chunk1 = encode_indexed_window_records_for_format_with_options(
            0,
            "chr1",
            &[rec_small, rec_big],
            OutputFormat::Bcf,
            4,
            BcfStringMap::default(),
            VariantIdMode::None,
            0,
        )?;
        let chunk2 = encode_indexed_window_records_for_format_with_options(
            0,
            "chr1",
            &[rec_tail],
            OutputFormat::Bcf,
            1,
            BcfStringMap::default(),
            VariantIdMode::None,
            0,
        )?;

        let mut writer = CohortVcfWriter::create_with_metadata(
            &out_path,
            &contigs,
            &samples,
            OutputIndexFormat::Csi,
            4,
            &HeaderMetadata::default(),
        )?;
        writer.write_encoded_window("chr1", &chunk1)?;
        writer.write_encoded_window("chr1", &chunk2)?;
        writer.finish_with_index()?;

        let mut reader = bcf::io::Reader::new(File::open(&out_path)?);
        let _header = reader.read_header()?;
        let mut positions = Vec::new();
        let mut rec = bcf::Record::default();
        while reader.read_record(&mut rec)? > 0 {
            positions.push(usize::from(rec.variant_start().transpose()?.unwrap()));
        }
        assert_eq!(positions, vec![100, 50_000, 120_000]);

        let idx = LoadedIndex::load_for_vcf(&out_path)?;
        for target_pos in [100usize, 50_000, 120_000] {
            let chunks = idx.query_chunks("chr1", target_pos as u32, target_pos as u32)?;
            assert!(!chunks.is_empty());
            let mut seek_bcf = bcf::io::Reader::new(File::open(&out_path)?);
            let _ = seek_bcf.read_header()?;
            seek_bcf.get_mut().seek(chunks[0].start())?;
            let mut found = false;
            while seek_bcf.read_record(&mut rec)? > 0 {
                let p = usize::from(rec.variant_start().transpose()?.unwrap());
                if p == target_pos {
                    found = true;
                    break;
                }
                if p > target_pos {
                    break;
                }
            }
            assert!(found, "CSI seek missed pos {target_pos}");
        }

        Ok(())
    }

    #[test]
    fn test_build_cohort_provenance_lines_homogeneous_and_heterogeneous() {
        use crate::index::SampleCallerProvenance;

        let cfg = FilterConfig {
            min_qual: 20.0,
            min_sample_dp: 10,
            emit_rnc: true,
            extra_info: ExtraInfoFlags::MAF.with(ExtraInfoFlags::HWE),
            ..FilterConfig::default()
        };

        // 1) Empty provenance
        let lines_empty = build_cohort_provenance_lines(&[], &cfg);
        assert!(lines_empty[0].starts_with("##GLobster_version="));
        assert!(lines_empty[1].contains("min_sample_dp=10;min_sample_gq=0;rnc=true;info=MAF,HWE"));
        assert_eq!(lines_empty.len(), 2);

        // 2) Homogeneous provenance -> top-level ##DeepVariant_version and ##reference
        let p_hom = SampleCallerProvenance {
            entries: vec![
                ("DeepVariant_version".to_string(), "1.10.0".to_string()),
                ("reference".to_string(), "GRCh38.fa".to_string()),
            ],
        };
        let lines_hom = build_cohort_provenance_lines(&[p_hom.clone(), p_hom], &cfg);
        assert!(lines_hom.iter().any(|l| l == "##DeepVariant_version=1.10.0"));
        assert!(lines_hom.iter().any(|l| l == "##reference=GRCh38.fa"));
        assert!(!lines_hom.iter().any(|l| l.starts_with("##GLobster_input_profile=")));

        // 3) Heterogeneous provenance -> compact ##GLobster_input_profile summaries only (no ##META / ##SAMPLE)
        let p1 = SampleCallerProvenance {
            entries: vec![
                ("DeepVariant_version".to_string(), "1.9.0".to_string()),
                ("reference".to_string(), "ref\"A\\B.fa".to_string()),
            ],
        };
        let p2 = SampleCallerProvenance {
            entries: vec![("DeepVariant_version".to_string(), "1.10.0".to_string())],
        };
        let p_empty = SampleCallerProvenance::default();
        let sample_provs = [p1.clone(), p2, p1, p_empty];
        let lines_het = build_cohort_provenance_lines(&sample_provs, &cfg);
        assert!(!lines_het.iter().any(|l| l.starts_with("##DeepVariant_version=")));
        assert!(lines_het.iter().any(|l| {
            l == "##GLobster_input_profile=<ID=P1,Count=2,DeepVariant_version=\"1.9.0\",reference=\"ref\\\"A\\\\B.fa\">"
        }));
        assert!(lines_het.iter().any(|l| {
            l == "##GLobster_input_profile=<ID=P2,Count=1,DeepVariant_version=\"1.10.0\">"
        }));
        assert!(lines_het.iter().any(|l| {
            l == "##GLobster_input_profile=<ID=P3,Count=1,Caller=\"unknown\">"
        }));
        assert!(!lines_het.iter().any(|l| l.starts_with("##META=<ID=InputProfile")));
        assert!(!lines_het.iter().any(|l| l.starts_with("##SAMPLE=<ID=")));
    }

    #[test]
    fn test_conditional_rnc_and_rich_info_vcf_and_bcf_roundtrip() -> Result<()> {
        use crate::genotyper::{ExtraInfoFlags, NoCallReason, RichInfoFields};
        use noodles::bcf;
        use noodles::vcf;
        use noodles::vcf::variant::RecordBuf;
        use noodles::vcf::variant::record::Samples as _;
        use noodles::vcf::variant::record::samples::Sample as _;
        use noodles::vcf::variant::record::samples::series::Value as SampleVal;
        use noodles::vcf::variant::record_buf::info::field::{Value as InfoVal, value::Array as InfoArr};

        let dir = tempdir()?;
        let vcf_path = dir.path().join("rich_rnc.vcf.gz");
        let bcf_path = dir.path().join("rich_rnc.bcf");

        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(50_000),
        }];
        let sample_names = vec![
            "S1".to_string(),
            "S2".to_string(),
            "S3".to_string(),
            "S4".to_string(),
        ];
        let metadata = HeaderMetadata {
            extra_header_lines: vec![
                "##GLobster_version=0.8.0".to_string(),
                "##DeepVariant_version=1.10.0".to_string(),
            ],
            extra_info: ExtraInfoFlags::ALL,
            emit_rnc: true,
            local_alleles: false,
        };

        // Site 1: All samples called (no RNC emitted at this site), small HWE p-value & missing AB
        let mut r1_samples = SampleColumns::with_capacity(4, 1);
        r1_samples.set_rnc_enabled(true);
        r1_samples.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            ft: Some(FilterStatus::Pass),
            gq: Some(50),
            dp: Some(30),
            ad: vec![0, 30],
            vaf: vec![1.0],
            pl: vec![600, 60, 0],
            ..SampleGenotypeCall::default()
        });
        r1_samples.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
            ft: Some(FilterStatus::Pass),
            gq: Some(45),
            dp: Some(25),
            min_dp: Some(20),
            pl: vec![0, 45, 450],
            ..SampleGenotypeCall::default()
        });
        r1_samples.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
            ft: Some(FilterStatus::Pass),
            gq: Some(42),
            dp: Some(24),
            min_dp: Some(18),
            pl: vec![0, 42, 420],
            ..SampleGenotypeCall::default()
        });
        r1_samples.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::allele(1), GenotypeAllele::NONE],
            ft: Some(FilterStatus::Pass),
            gq: Some(40),
            dp: Some(20),
            ad: vec![0, 20],
            vaf: vec![1.0],
            pl: vec![400, 0],
            ..SampleGenotypeCall::default()
        });
        let rec1 = MergedSiteRecord {
            site: UnifiedSite {
                pos: 100,
                ref_allele: compact_slice![b'A'],
                alt_alleles: compact_slice![compact_slice![b'G']],
                uncalled_alts: compact_slice![],
                qual: 60.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 4,
            info_an: 7,
            info_ac: compact_slice![3],
            info_af: compact_slice![3.0 / 7.0],
            info_aq: compact_slice![600],
            info_dp: 99,
            rich_info: RichInfoFields {
                flags: ExtraInfoFlags::ALL,
                maf: Some(3.0 / 7.0),
                f_missing: Some(0.0),
                ac_hom: compact_slice![2],
                ac_het: compact_slice![0],
                ac_hemi: compact_slice![1],
                hwe: compact_slice![1e-12],
                exc_het: compact_slice![1.0],
                ab: compact_slice![None],
                pass_ac: compact_slice![3],
                hp: Some(0),
            },
            samples: r1_samples,
        };

        // Site 2: Multiallelic (K=2) + conditional RNC emitted ("..", "DD", "QQ", "Z")
        let mut r2_samples = SampleColumns::with_capacity(4, 2);
        r2_samples.set_rnc_enabled(true);
        r2_samples.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            ft: Some(FilterStatus::Pass),
            gq: Some(50),
            dp: Some(30),
            ad: vec![15, 15, 0],
            vaf: vec![0.5, 0.0],
            pl: vec![500, 0, 480, 600, 600, 600],
            rnc: [NoCallReason::None, NoCallReason::None],
            ..SampleGenotypeCall::default()
        });
        r2_samples.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            ft: Some(FilterStatus::LowQual),
            gq: Some(10),
            dp: Some(4),
            rnc: [NoCallReason::LowDepth, NoCallReason::LowDepth],
            ..SampleGenotypeCall::default()
        });
        r2_samples.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
            ft: Some(FilterStatus::LowQual),
            gq: Some(15),
            dp: Some(25),
            rnc: [NoCallReason::LowGq, NoCallReason::LowGq],
            ..SampleGenotypeCall::default()
        });
        r2_samples.push_ref(&SampleGenotypeCall {
            gt: [GenotypeAllele::MISSING, GenotypeAllele::NONE],
            rnc: [NoCallReason::ZeroPloidy, NoCallReason::None],
            ..SampleGenotypeCall::default()
        });
        let rec2 = MergedSiteRecord {
            site: UnifiedSite {
                pos: 200,
                ref_allele: compact_slice![b'C'],
                alt_alleles: compact_slice![compact_slice![b'T'], compact_slice![b'G']],
                uncalled_alts: compact_slice![],
                qual: 50.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: compact_slice![1, 0],
            info_af: compact_slice![0.5, 0.0],
            info_aq: compact_slice![500, 0],
            info_dp: 59,
            rich_info: RichInfoFields {
                flags: ExtraInfoFlags::ALL,
                maf: Some(0.5),
                f_missing: Some(0.75),
                ac_hom: compact_slice![0, 0],
                ac_het: compact_slice![1, 0],
                ac_hemi: compact_slice![0, 0],
                hwe: compact_slice![1.0, 0.25],
                exc_het: compact_slice![0.5, 0.75],
                ab: compact_slice![Some(0.5), None],
                pass_ac: compact_slice![1, 0],
                hp: Some(2),
            },
            samples: r2_samples,
        };

        let records = vec![rec1, rec2];
        let dict = BcfStringMap::new(ExtraInfoFlags::ALL, true);

            for (path, fmt) in [
                (&vcf_path, OutputFormat::VcfBgzf),
                (&bcf_path, OutputFormat::Bcf),
            ] {
                let mut writer = CohortVcfWriter::create_with_metadata(
                    path,
                    &contigs,
                    &sample_names,
                    OutputIndexFormat::Csi,
                    4,
                    &metadata,
                )?;
                let chunk = encode_indexed_window_records_for_format_with_options(
                    0,
                    "chr1",
                    &records,
                    fmt,
                    4,
                    dict,
                    VariantIdMode::None,
                    0,
                )?;
                writer.write_encoded_window("chr1", &chunk)?;
                writer.finish()?;
            }

        // Verify VCF text formatting & noodles::vcf roundtrip
        let vcf_file = File::open(&vcf_path)?;
        let mut bgzf_reader = bgzf::io::Reader::new(vcf_file);
        let mut vcf_text = String::new();
        bgzf_reader.read_to_string(&mut vcf_text)?;
        assert!(vcf_text.contains("##INFO=<ID=F_MISSING,Number=1,Type=Float,"));
        assert!(vcf_text.contains("##INFO=<ID=HWE,Number=A,Type=Float,"));
        assert!(vcf_text.contains("##INFO=<ID=ExcHet,Number=A,Type=Float,"));
        let data_lines: Vec<&str> = vcf_text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(data_lines.len(), 2);
        let cols1: Vec<&str> = data_lines[0].split('\t').collect();
        assert!(cols1[7].contains("HWE=1e-12"));
        assert!(cols1[7].contains("AB=."));
        assert_eq!(cols1[8], "GT:GQ:DP:MIN_DP:AD:VAF:PL:FT"); // no RNC at site 1
        let cols2: Vec<&str> = data_lines[1].split('\t').collect();
        assert!(cols2[7].contains("HWE=1,0.25"));
        assert!(cols2[7].contains("ExcHet=0.5,0.75"));
        assert_eq!(cols2[8], "GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:RNC");
        assert!(cols2[9].ends_with(":.."));
        assert!(cols2[10].ends_with(":DD"));
        assert!(cols2[11].ends_with(":QQ"));
        assert!(cols2[12].ends_with(":Z"));

        let mut vcf_reader = vcf::io::Reader::new(bgzf::io::Reader::new(File::open(&vcf_path)?));
        let vcf_header = vcf_reader.read_header()?;
        let vcf_recs: Vec<RecordBuf> = vcf_reader
            .record_bufs(&vcf_header)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(vcf_recs.len(), 2);

        // Verify BCF roundtrip via noodles::bcf
        let mut bcf_reader = bcf::io::Reader::new(File::open(&bcf_path)?);
        let bcf_header = bcf_reader.read_header()?;
        assert!(bcf_header.infos().contains_key("MAF"));
        assert!(bcf_header.infos().contains_key("HWE"));
        assert!(bcf_header.infos().contains_key("HP"));
        assert!(bcf_header.formats().contains_key("RNC"));

        let mut bcf_recs = Vec::new();
        for res in bcf_reader.records() {
            let r = res?;
            bcf_recs.push(RecordBuf::try_from_variant_record(&bcf_header, &r)?);
        }
        assert_eq!(bcf_recs.len(), 2);

        let bcf_r1_f_missing = bcf_recs[0].info().get("F_MISSING");
        match bcf_r1_f_missing {
            Some(Some(InfoVal::Float(v))) => assert!((*v - 0.0).abs() < 1e-6),
            other => panic!("unexpected BCF F_MISSING={other:?}"),
        }
        let bcf_r2_f_missing = bcf_recs[1].info().get("F_MISSING");
        match bcf_r2_f_missing {
            Some(Some(InfoVal::Float(v))) => assert!((*v - 0.75).abs() < 1e-6),
            other => panic!("unexpected BCF site 2 F_MISSING={other:?}"),
        }
        let bcf_r1_hwe = bcf_recs[0].info().get("HWE");
        match bcf_r1_hwe {
            Some(Some(InfoVal::Array(InfoArr::Float(vals)))) if vals.len() == 1 => {
                assert!((vals[0].unwrap() - 1e-12).abs() < 1e-15);
            }
            other => panic!("unexpected BCF HWE={other:?}"),
        }
        let bcf_r2_hwe = bcf_recs[1].info().get("HWE");
        match bcf_r2_hwe {
            Some(Some(InfoVal::Array(InfoArr::Float(vals)))) if vals.len() == 2 => {
                assert!((vals[0].unwrap() - 1.0).abs() < 1e-6);
                assert!((vals[1].unwrap() - 0.25).abs() < 1e-6);
            }
            other => panic!("unexpected BCF multiallelic HWE={other:?}"),
        }
        let bcf_r2_exchet = bcf_recs[1].info().get("ExcHet");
        match bcf_r2_exchet {
            Some(Some(InfoVal::Array(InfoArr::Float(vals)))) if vals.len() == 2 => {
                assert!((vals[0].unwrap() - 0.5).abs() < 1e-6);
                assert!((vals[1].unwrap() - 0.75).abs() < 1e-6);
            }
            other => panic!("unexpected BCF multiallelic ExcHet={other:?}"),
        }
        let bcf_r1_ab = bcf_recs[0].info().get("AB");
        match bcf_r1_ab {
            Some(None) => {}
            Some(Some(InfoVal::Array(InfoArr::Float(vals)))) if vals.as_slice() == [None] => {}
            other => panic!("unexpected BCF AB={other:?}"),
        }

        // Site 1 has no RNC format value; Site 2 has "..", "DD", "QQ", "Z"
        for s in bcf_recs[0].samples().iter() {
            assert!(s.get(&bcf_header, "RNC").is_none());
        }
        let r2_rncs: Vec<Option<String>> = bcf_recs[1]
            .samples()
            .iter()
            .map(|s| match s.get(&bcf_header, "RNC").and_then(|r| r.ok()).flatten() {
                Some(SampleVal::String(st)) => Some(st.into_owned()),
                _ => None,
            })
            .collect();
        assert_eq!(
            r2_rncs,
            vec![
                Some("..".to_string()),
                Some("DD".to_string()),
                Some("QQ".to_string()),
                Some("Z".to_string()),
            ]
        );

        Ok(())
    }

    #[test]
    fn test_format_variant_id_modes_and_roundtrip() -> Result<()> {
        use noodles::bcf;
        use noodles::vcf;
        use noodles::vcf::variant::RecordBuf;
        use noodles::vcf::variant::record::Ids as _;
        use crate::compact_slice;

        let snp = UnifiedSite {
            pos: 241,
            ref_allele: compact_slice![b'C'],
            alt_alleles: compact_slice![compact_slice![b'G']],
            uncalled_alts: compact_slice![],
            qual: 22.0,
        };
        let multi_snp = UnifiedSite {
            pos: 25_798,
            ref_allele: compact_slice![b'T'],
            alt_alleles: compact_slice![compact_slice![b'C'], compact_slice![b'A']],
            uncalled_alts: compact_slice![],
            qual: 27.0,
        };
        let multi_indel = UnifiedSite {
            pos: 41_128,
            ref_allele: b"CGAGAGA".as_slice().into(),
            alt_alleles: compact_slice![
                compact_slice![b'C'],
                b"CGAGA".as_slice().into(),
                b"CGAGAGAGA".as_slice().into(),
            ],
            uncalled_alts: compact_slice![],
            qual: 74.0,
        };
        let span_del = UnifiedSite {
            pos: 3002,
            ref_allele: compact_slice![b'C'],
            alt_alleles: compact_slice![compact_slice![b'A'], compact_slice![b'*']],
            uncalled_alts: compact_slice![],
            qual: 50.0,
        };
        let empty_alt = UnifiedSite {
            pos: 10,
            ref_allele: compact_slice![b'A'],
            alt_alleles: compact_slice![],
            uncalled_alts: compact_slice![],
            qual: 0.0,
        };

        let render = |contig: &str, site: &UnifiedSite, mode: VariantIdMode, seq: u64| {
            let mut out = Vec::new();
            format_variant_id(contig, site, mode, seq, &mut out);
            String::from_utf8(out).unwrap()
        };

        assert_eq!(render("25", &snp, VariantIdMode::None, 1), ".");
        assert_eq!(render("25", &snp, VariantIdMode::Allele, 0), "25_241_C_G");
        assert_eq!(
            render("25", &multi_snp, VariantIdMode::Allele, 0),
            "25_25798_T_C;25_25798_T_A"
        );
        assert_eq!(
            render("25", &multi_indel, VariantIdMode::Allele, 0),
            "25_41128_CGAGAGA_C;25_41128_CGA_C;25_41128_C_CGA"
        );
        assert_eq!(
            render("chr1", &span_del, VariantIdMode::Allele, 0),
            "chr1_3002_C_A;chr1_3002_C_*"
        );
        assert_eq!(render("25", &empty_alt, VariantIdMode::Allele, 0), ".");
        assert_eq!(render("25", &snp, VariantIdMode::Sequential, 42), "42");
        assert_eq!(render("25", &snp, VariantIdMode::Sequential, 0), ".");

        let h_snp = render("25", &snp, VariantIdMode::Hash, 0);
        let h_snp_2 = render("25", &snp, VariantIdMode::Hash, 99);
        let h_multi = render("25", &multi_snp, VariantIdMode::Hash, 0);
        assert_eq!(h_snp, h_snp_2);
        assert_eq!(h_snp.len(), 22);
        assert!(h_snp.starts_with("v_"));
        assert!(h_snp[2..].bytes().all(|b| b.is_ascii_lowercase() || b.is_ascii_digit()));
        assert_ne!(h_snp, h_multi);

        // Roundtrip Allele, Hash, Sequential, and None through both VCF.gz and BCF
        let dir = tempdir()?;
        let contigs = vec![ContigInfo {
            id: 0,
            name: "25".to_string(),
            length: Some(100_000),
        }];
        let samples = vec!["S1".to_string()];
        let dict = BcfStringMap::default();
        let make_rec = |site: UnifiedSite| MergedSiteRecord {
            site,
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: compact_slice![1],
            info_af: compact_slice![0.5],
            info_aq: compact_slice![30],
            info_dp: 20,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls(
                1,
                vec![SampleGenotypeCall {
                    gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                    phased: false,
                    ft: Some(FilterStatus::Pass),
                    gq: Some(30),
                    dp: Some(20),
                    min_dp: None,
                    laa: vec![],
                    ad: vec![10, 10],
                    vaf: vec![0.5],
                    pl: vec![30, 0, 300],
                    ps: None,
                    rnc: [NoCallReason::None; 2],
                }],
            ),
        };
        let recs = vec![make_rec(snp), make_rec(multi_indel)];

        for (mode, expected_ids) in [
            (VariantIdMode::None, vec![Vec::<String>::new(), Vec::<String>::new()]),
            (
                VariantIdMode::Allele,
                vec![
                    vec!["25_241_C_G".to_string()],
                    vec![
                        "25_41128_CGAGAGA_C".to_string(),
                        "25_41128_CGA_C".to_string(),
                        "25_41128_C_CGA".to_string(),
                    ],
                ],
            ),
            (
                VariantIdMode::Sequential,
                vec![vec!["10".to_string()], vec!["11".to_string()]],
            ),
            (VariantIdMode::Hash, vec![vec![h_snp.clone()], vec![render(
                "25",
                &recs[1].site,
                VariantIdMode::Hash,
                0,
            )]]),
        ] {
            let vcf_path = dir.path().join(format!("{}.vcf.gz", mode.as_cli_str()));
            let bcf_path = dir.path().join(format!("{}.bcf", mode.as_cli_str()));
            for (path, fmt) in [(&vcf_path, OutputFormat::VcfBgzf), (&bcf_path, OutputFormat::Bcf)] {
                let mut writer = CohortVcfWriter::create_with_metadata(
                    path,
                    &contigs,
                    &samples,
                    OutputIndexFormat::None,
                    4,
                    &HeaderMetadata::default(),
                )?;
                let chunk = encode_indexed_window_records_for_format_with_options(
                    0,
                    "25",
                    &recs,
                    fmt,
                    4,
                    dict,
                    mode,
                    10,
                )?;
                writer.write_encoded_window("25", &chunk)?;
                writer.finish()?;
            }

            let mut v_reader = vcf::io::Reader::new(bgzf::io::Reader::new(File::open(&vcf_path)?));
            let v_hdr = v_reader.read_header()?;
            let v_ids: Vec<Vec<String>> = v_reader
                .record_bufs(&v_hdr)
                .map(|r| r.unwrap().ids().iter().map(str::to_string).collect())
                .collect();
            assert_eq!(v_ids, expected_ids);

            let mut b_reader = bcf::io::Reader::new(File::open(&bcf_path)?);
            let b_hdr = b_reader.read_header()?;
            let b_ids: Vec<Vec<String>> = b_reader
                .records()
                .map(|r| {
                    let rb = RecordBuf::try_from_variant_record(&b_hdr, &r.unwrap()).unwrap();
                    rb.ids().iter().map(str::to_string).collect()
                })
                .collect();
            assert_eq!(b_ids, expected_ids);
        }

        Ok(())
    }

    #[test]
    fn test_bcf_gt_int16_roundtrip_above_62_alts() -> Result<()> {
        use crate::schema::AlleleBytes;
        use noodles::bcf;
        use noodles::vcf;
        use noodles::vcf::variant::RecordBuf;
        use noodles::vcf::variant::record::Samples as _;
        use noodles::vcf::variant::record::samples::Sample as _;
        use noodles::vcf::variant::record::samples::keys::key;
        use noodles::vcf::variant::record::samples::series::Value;
        use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;

        let decode_gt = |hdr: &vcf::Header, rb: &RecordBuf| -> Vec<String> {
            rb.samples()
                .iter()
                .map(|sample| {
                    let Some(Ok(Some(Value::Genotype(gt)))) = sample.get(hdr, key::GENOTYPE)
                    else {
                        panic!("missing GT");
                    };
                    let mut out = String::new();
                    for (i, res) in gt.iter().enumerate() {
                        let (allele, phasing) = res.unwrap();
                        if i > 0 {
                            out.push(match phasing {
                                Phasing::Phased => '|',
                                Phasing::Unphased => '/',
                            });
                        }
                        match allele {
                            Some(idx) => out.push_str(&idx.to_string()),
                            None => out.push('.'),
                        }
                    }
                    out
                })
                .collect()
        };

        let dir = tempdir()?;
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(100_000),
        }];
        let dict = BcfStringMap::default();

        // Test both 65 ALTs (crossing idx=63 Int8::MISSING/EOV boundary) and 130 ALTs (crossing idx=127/128 u8 wrap)
        // across diploid, phased, haploid-only, and mixed-ploidy records.
        for num_alts in [65usize, 130usize] {
            let mut alts = compact_slice![];
            for k in 1..=num_alts {
                let mut seq = vec![b'A'];
                seq.extend(std::iter::repeat_n(b'C', k));
                alts.push(AlleleBytes::from_slice(&seq));
            }
            let site = UnifiedSite {
                pos: 1000,
                ref_allele: AlleleBytes::from_slice(b"A"),
                alt_alleles: alts,
                uncalled_alts: compact_slice![],
                qual: 60.0,
            };

            let mut specs: Vec<([GenotypeAllele; 2], bool, &str)> = vec![
                ([GenotypeAllele::REF, GenotypeAllele::allele(62)], false, "0/62"),
                ([GenotypeAllele::REF, GenotypeAllele::allele(63)], false, "0/63"),
                ([GenotypeAllele::allele(62), GenotypeAllele::allele(63)], false, "62/63"),
                ([GenotypeAllele::REF, GenotypeAllele::allele(64)], true, "0|64"),
                ([GenotypeAllele::allele(63), GenotypeAllele::allele(65)], true, "63|65"),
                ([GenotypeAllele::allele(63), GenotypeAllele::NONE], true, "63"),
                ([GenotypeAllele::MISSING, GenotypeAllele::MISSING], false, "./."),
                ([GenotypeAllele::MISSING, GenotypeAllele::NONE], false, "."),
            ];
            if num_alts >= 130 {
                specs.push(([GenotypeAllele::REF, GenotypeAllele::allele(127)], false, "0/127"));
                specs.push(([GenotypeAllele::REF, GenotypeAllele::allele(128)], false, "0/128"));
                specs.push(([GenotypeAllele::allele(63), GenotypeAllele::allele(130)], true, "63|130"));
                specs.push(([GenotypeAllele::allele(130), GenotypeAllele::NONE], true, "130"));
            }

            let sample_names: Vec<String> = (0..specs.len()).map(|i| format!("S{i}")).collect();
            let calls: Vec<SampleGenotypeCall> = specs
                .iter()
                .map(|&(gt, phased, _)| SampleGenotypeCall {
                    gt,
                    phased,
                    ft: Some(FilterStatus::Pass),
                    gq: Some(30),
                    dp: Some(20),
                    min_dp: None,
                    laa: vec![],
                    ad: vec![],
                    vaf: vec![],
                    pl: vec![],
                    ps: None,
                    rnc: [NoCallReason::None; 2],
                })
                .collect();

            let mixed_rec = MergedSiteRecord {
                site: site.clone(),
                filter: SiteFilter::PASS,
                info_ns: calls.len() as u32,
                info_an: calls.len() as u32 * 2,
                info_ac: CompactSlice::from_elem(1, num_alts),
                info_af: CompactSlice::from_elem(0.01, num_alts),
                info_aq: CompactSlice::from_elem(30, num_alts),
                info_dp: 200,
                rich_info: RichInfoFields::default(),
                samples: SampleColumns::from_calls(calls.len(), calls),
            };

            let bcf_path = dir.path().join(format!("gt_int16_{num_alts}.bcf"));
            let mut writer = CohortVcfWriter::create_with_metadata(
                &bcf_path,
                &contigs,
                &sample_names,
                OutputIndexFormat::None,
                4,
                &HeaderMetadata::default(),
            )?;
            let chunk = encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                &[mixed_rec],
                OutputFormat::Bcf,
                4,
                dict,
                VariantIdMode::None,
                0,
            )?;
            writer.write_encoded_window("chr1", &chunk)?;
            writer.finish()?;

            let mut reader = bcf::io::Reader::new(File::open(&bcf_path)?);
            let hdr = reader.read_header()?;
            let raw = reader.records().next().unwrap()?;
            let rb = RecordBuf::try_from_variant_record(&hdr, &raw)?;
            let got = decode_gt(&hdr, &rb);
            let expected: Vec<String> = specs.iter().map(|s| s.2.to_string()).collect();
            assert_eq!(got, expected, "mixed-ploidy Int16 GT mismatch for {num_alts} ALTs");

            // Also verify haploid-only (max_ploidy == 1) Int16 GT path
            let hap_calls: Vec<SampleGenotypeCall> = vec![
                (GenotypeAllele::REF, "0"),
                (GenotypeAllele::allele(62), "62"),
                (GenotypeAllele::allele(63), "63"),
                (GenotypeAllele::allele(num_alts as u16), &num_alts.to_string()),
                (GenotypeAllele::MISSING, "."),
            ]
            .into_iter()
            .map(|(g0, _)| SampleGenotypeCall {
                gt: [g0, GenotypeAllele::NONE],
                phased: true,
                ft: Some(FilterStatus::Pass),
                gq: Some(30),
                dp: Some(20),
                min_dp: None,
                laa: vec![],
                ad: vec![],
                vaf: vec![],
                pl: vec![],
                ps: None,
                rnc: [NoCallReason::None; 2],
            })
            .collect();
            let hap_names: Vec<String> = (0..hap_calls.len()).map(|i| format!("H{i}")).collect();
            let hap_rec = MergedSiteRecord {
                site,
                filter: SiteFilter::PASS,
                info_ns: 4,
                info_an: 4,
                info_ac: CompactSlice::from_elem(1, num_alts),
                info_af: CompactSlice::from_elem(0.25, num_alts),
                info_aq: CompactSlice::from_elem(30, num_alts),
                info_dp: 80,
                rich_info: RichInfoFields::default(),
                samples: SampleColumns::from_calls(hap_calls.len(), hap_calls),
            };
            let hap_bcf = dir.path().join(format!("gt_int16_hap_{num_alts}.bcf"));
            let mut hwriter = CohortVcfWriter::create_with_metadata(
                &hap_bcf,
                &contigs,
                &hap_names,
                OutputIndexFormat::None,
                4,
                &HeaderMetadata::default(),
            )?;
            let hchunk = encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                &[hap_rec],
                OutputFormat::Bcf,
                4,
                dict,
                VariantIdMode::None,
                0,
            )?;
            hwriter.write_encoded_window("chr1", &hchunk)?;
            hwriter.finish()?;

            let mut hreader = bcf::io::Reader::new(File::open(&hap_bcf)?);
            let hhdr = hreader.read_header()?;
            let hraw = hreader.records().next().unwrap()?;
            let hrb = RecordBuf::try_from_variant_record(&hhdr, &hraw)?;
            let hgot = decode_gt(&hhdr, &hrb);
            assert_eq!(
                hgot,
                vec![
                    "0".to_string(),
                    "62".to_string(),
                    "63".to_string(),
                    num_alts.to_string(),
                    ".".to_string()
                ],
                "haploid-only Int16 GT mismatch for {num_alts} ALTs"
            );
        }

        Ok(())
    }

    #[test]
    fn test_local_alleles_vcf45_header_and_300_alt_bcf_roundtrip() -> Result<()> {
        use noodles::bcf;
        use noodles::bgzf;
        use noodles::vcf;
        use noodles::vcf::variant::RecordBuf;
        use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
        use noodles::vcf::variant::record_buf::samples::sample::value::{
            Array as SampleArray, Value as SampleValue,
        };
        use crate::schema::CompactSlice;

        let dir = tempdir()?;
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(1_000_000),
        }];
        let samples = vec![
            "S_REF".to_string(),
            "S_HET280".to_string(),
            "S_PHASED".to_string(),
            "S_HAP".to_string(),
            "S_MISS".to_string(),
        ];

        // 1. Default header stays VCFv4.2 with dense AD/VAF/PL and no LAA/LAD/LVAF/LPL
        let default_hdr = String::from_utf8(format_vcf_header_with_metadata(
            &contigs,
            &samples,
            &HeaderMetadata::default(),
        ))?;
        assert!(default_hdr.starts_with("##fileformat=VCFv4.2\n"));
        assert!(default_hdr.contains("##FORMAT=<ID=AD,Number=R"));
        assert!(!default_hdr.contains("##FORMAT=<ID=LAA"));

        // 2. Opt-in local_alleles header emits VCFv4.5 + LAA/LAD/LVAF/LPL
        let local_meta = HeaderMetadata {
            local_alleles: true,
            ..HeaderMetadata::default()
        };
        let local_hdr = String::from_utf8(format_vcf_header_with_metadata(
            &contigs,
            &samples,
            &local_meta,
        ))?;
        assert!(local_hdr.starts_with("##fileformat=VCFv4.5\n"));
        assert!(local_hdr.contains("##FORMAT=<ID=LAA,Number=.,Type=Integer"));
        assert!(local_hdr.contains("##FORMAT=<ID=LAD,Number=LR,Type=Integer"));
        assert!(local_hdr.contains("##FORMAT=<ID=LVAF,Number=LA,Type=Float"));
        assert!(local_hdr.contains("##FORMAT=<ID=LPL,Number=LG,Type=Integer"));
        assert!(!local_hdr.contains("##FORMAT=<ID=AD,Number=R"));

        // 3. Build a 300-ALT site + an all-empty LAA site to test >253 ALTs and stride==0 BCF guard
        let num_alts = 300usize;
        let alts: CompactSlice<crate::schema::AlleleBytes, 2> = (0..num_alts)
            .map(|i| format!("A{}", "C".repeat((i % 7) + 1) + &"T".repeat(i / 7)).into_bytes().into())
            .collect();
        let rec_300 = MergedSiteRecord {
            site: UnifiedSite {
                pos: 1000,
                ref_allele: compact_slice![b'A'],
                alt_alleles: alts,
                uncalled_alts: compact_slice![],
                qual: 90.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 4,
            info_an: 7,
            info_ac: {
                let mut ac = vec![0u32; num_alts];
                ac[4] = 1;
                ac[279] = 1;
                ac[298] = 1;
                ac[299] = 1;
                ac.into()
            },
            info_af: {
                let mut af = vec![0.0f32; num_alts];
                af[4] = 1.0 / 7.0;
                af[279] = 1.0 / 7.0;
                af[298] = 1.0 / 7.0;
                af[299] = 1.0 / 7.0;
                af.into()
            },
            info_aq: CompactSlice::from_elem(300u32, num_alts),
            info_dp: 100,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls_with_mode(
                num_alts,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(50),
                        dp: Some(30),
                        min_dp: Some(25),
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(280)],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(45),
                        dp: Some(30),
                        laa: vec![280],
                        ad: vec![15, 15],
                        vaf: vec![0.5],
                        pl: vec![400, 0, 420],
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(5), GenotypeAllele::allele(300)],
                        phased: true,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(55),
                        dp: Some(26),
                        laa: vec![5, 300],
                        ad: vec![0, 12, 14],
                        vaf: vec![0.4615, 0.5385],
                        pl: vec![900, 800, 600, 800, 0, 700],
                        ps: Some(500),
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(299), GenotypeAllele::NONE],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(40),
                        dp: Some(20),
                        laa: vec![299],
                        ad: vec![0, 20],
                        vaf: vec![1.0],
                        pl: vec![300, 0],
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall::default(),
                ],
                true,
            ),
        };

        // Site 2: all samples have empty LAA (exercises stride == 0 guard in BCF writer)
        let rec_all_empty_laa = MergedSiteRecord {
            site: UnifiedSite {
                pos: 2000,
                ref_allele: compact_slice![b'C'],
                alt_alleles: compact_slice![compact_slice![b'T']],
                uncalled_alts: compact_slice![],
                qual: 0.0,
            },
            filter: SiteFilter::PASS.with(SiteFilter::REF_CALL),
            info_ns: 4,
            info_an: 8,
            info_ac: compact_slice![0],
            info_af: compact_slice![0.0],
            info_aq: compact_slice![0],
            info_dp: 80,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls_with_mode(
                1,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(40),
                        dp: Some(20),
                        min_dp: Some(15),
                        ..SampleGenotypeCall::default()
                    };
                    5
                ],
                true,
            ),
        };

        let recs = vec![rec_300, rec_all_empty_laa];
        let vcf_path = dir.path().join("local300.vcf.gz");
        let bcf_path = dir.path().join("local300.bcf");
        let dict = BcfStringMap::new_with_local_alleles(ExtraInfoFlags::NONE, false, true);

        for (path, fmt) in [(&vcf_path, OutputFormat::VcfBgzf), (&bcf_path, OutputFormat::Bcf)] {
            let mut writer = CohortVcfWriter::create_with_metadata(
                path,
                &contigs,
                &samples,
                OutputIndexFormat::None,
                4,
                &local_meta,
            )?;
            let chunk = encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                &recs,
                fmt,
                4,
                dict,
                VariantIdMode::None,
                0,
            )?;
            writer.write_encoded_window("chr1", &chunk)?;
            writer.finish()?;
        }

        let mut raw_vcf_hdr = String::new();
        {
            let mut v_buf = std::io::BufReader::new(bgzf::io::Reader::new(File::open(&vcf_path)?));
            let mut line_buf = String::new();
            while v_buf.read_line(&mut line_buf)? > 0 {
                raw_vcf_hdr.push_str(&line_buf);
                let is_chrom = line_buf.starts_with("#CHROM\t");
                line_buf.clear();
                if is_chrom {
                    break;
                }
            }
        }
        assert!(raw_vcf_hdr.starts_with("##fileformat=VCFv4.5\n"));
        assert!(raw_vcf_hdr.contains("ID=LAD,Number=LR,"));
        let mut v_reader = vcf::io::Reader::new(bgzf::io::Reader::new(File::open(&vcf_path)?));
        let v_hdr = v_reader.read_header()?;
        let v_recs: Vec<RecordBuf> = v_reader
            .record_bufs(&v_hdr)
            .collect::<std::result::Result<Vec<_>, _>>()?;

        let mut b_reader = bcf::io::Reader::new(File::open(&bcf_path)?);
        let b_hdr = b_reader.read_header()?;
        for (label, hdr) in [("vcf.gz", &v_hdr), ("bcf", &b_hdr)] {
            assert_eq!(
                hdr.file_format(),
                vcf::header::FileFormat::new(4, 5),
                "{label} file format"
            );
            assert_eq!(
                hdr.formats().get("LAD").unwrap().number(),
                vcf::header::record::value::map::format::Number::LocalReferenceAlternateBases,
                "{label} LAD Number"
            );
            assert_eq!(
                hdr.formats().get("LVAF").unwrap().number(),
                vcf::header::record::value::map::format::Number::LocalAlternateBases,
                "{label} LVAF Number"
            );
            assert_eq!(
                hdr.formats().get("LPL").unwrap().number(),
                vcf::header::record::value::map::format::Number::LocalSamples,
                "{label} LPL Number"
            );
        }
        let b_recs: Vec<RecordBuf> = b_reader
            .record_bufs(&b_hdr)
            .collect::<std::result::Result<Vec<_>, _>>()?;

        let int_vec = |rb: &RecordBuf, s_idx: usize, key: &str| -> Vec<Option<i32>> {
            let sample = rb.samples().values().nth(s_idx).unwrap();
            match sample.get(key).and_then(|v| v) {
                Some(SampleValue::Integer(v)) => vec![Some(*v)],
                Some(SampleValue::Array(SampleArray::Integer(vals))) => vals.clone(),
                _ => vec![],
            }
        };

        for (label, parsed) in [("vcf.gz", &v_recs), ("bcf", &b_recs)] {
            assert_eq!(parsed.len(), 2, "{label}: expected 2 records");
            let r0 = &parsed[0];
            assert_eq!(r0.alternate_bases().as_ref().len(), num_alts);

            // Check S_REF (0/0 RefBlock)
            assert!(int_vec(r0, 0, "LAA").is_empty(), "{label} S_REF LAA");
            assert!(int_vec(r0, 0, "LAD").is_empty(), "{label} S_REF LAD");
            assert!(int_vec(r0, 0, "LPL").is_empty(), "{label} S_REF LPL");

            // Check S_HET280 (0/280)
            assert_eq!(int_vec(r0, 1, "LAA"), vec![Some(280)], "{label} S_HET280 LAA");
            assert_eq!(int_vec(r0, 1, "LAD"), vec![Some(15), Some(15)], "{label} S_HET280 LAD");
            assert_eq!(
                int_vec(r0, 1, "LPL"),
                vec![Some(400), Some(0), Some(420)],
                "{label} S_HET280 LPL"
            );

            // Check S_PHASED (5|300)
            let s2_gt = match r0.samples().values().nth(2).unwrap().get("GT").unwrap().unwrap() {
                SampleValue::Genotype(g) => g.as_ref().to_vec(),
                other => panic!("{label}: unexpected GT {other:?}"),
            };
            assert_eq!(s2_gt[0].position(), Some(5));
            assert_eq!(s2_gt[1].position(), Some(300));
            assert_eq!(s2_gt[1].phasing(), Phasing::Phased);
            assert_eq!(int_vec(r0, 2, "LAA"), vec![Some(5), Some(300)]);
            assert_eq!(int_vec(r0, 2, "LAD"), vec![Some(0), Some(12), Some(14)]);
            assert_eq!(int_vec(r0, 2, "PS"), vec![Some(500)]);

            // Check S_HAP (299)
            let s3_gt = match r0.samples().values().nth(3).unwrap().get("GT").unwrap().unwrap() {
                SampleValue::Genotype(g) => g.as_ref().to_vec(),
                other => panic!("{label}: unexpected GT {other:?}"),
            };
            assert_eq!(s3_gt.len(), 1);
            assert_eq!(s3_gt[0].position(), Some(299));
            assert_eq!(int_vec(r0, 3, "LAA"), vec![Some(299)]);
            assert_eq!(int_vec(r0, 3, "LPL"), vec![Some(300), Some(0)]);

            // Site 2: all-empty LAA parses cleanly
            let r1 = &parsed[1];
            assert!(int_vec(r1, 0, "LAA").is_empty(), "{label} site 2 LAA");
        }

        Ok(())
    }

    #[test]
    fn test_local_alleles_above_32767_alts_bcf_int32_laa_roundtrip() -> Result<()> {
        use noodles::bcf;
        use noodles::bgzf;
        use noodles::vcf;
        use noodles::vcf::variant::RecordBuf;
        use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
        use noodles::vcf::variant::record_buf::samples::sample::value::{
            Array as SampleArray, Value as SampleValue,
        };
        use crate::schema::CompactSlice;

        let dir = tempdir()?;
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(1_000_000),
        }];
        let samples = vec![
            "S_REF".to_string(),
            "S_32767".to_string(),
            "S_SENTINEL".to_string(),
            "S_35000".to_string(),
        ];
        let local_meta = HeaderMetadata {
            local_alleles: true,
            ..HeaderMetadata::default()
        };

        let num_alts = 35_000usize;
        let bases = *b"ACGT";
        let alts: CompactSlice<crate::schema::AlleleBytes, 2> = (0..num_alts)
            .map(|i| {
                let mut v = Vec::with_capacity(10);
                v.push(b'A');
                let mut n = i + 1;
                while n > 0 {
                    v.push(bases[n & 3]);
                    n >>= 2;
                }
                v.into()
            })
            .collect();

        let rec = MergedSiteRecord {
            site: UnifiedSite {
                pos: 1000,
                ref_allele: compact_slice![b'A'],
                alt_alleles: alts,
                uncalled_alts: compact_slice![],
                qual: 90.0,
            },
            filter: SiteFilter::PASS,
            info_ns: 4,
            info_an: 8,
            info_ac: {
                let mut ac = vec![0u32; num_alts];
                ac[32_766] = 1;
                ac[32_767] = 1;
                ac[32_768] = 1;
                ac[34_999] = 1;
                ac.into()
            },
            info_af: {
                let mut af = vec![0.0f32; num_alts];
                af[32_766] = 0.125;
                af[32_767] = 0.125;
                af[32_768] = 0.125;
                af[34_999] = 0.125;
                af.into()
            },
            info_aq: CompactSlice::from_elem(300u32, num_alts),
            info_dp: 100,
            rich_info: RichInfoFields::default(),
            samples: SampleColumns::from_calls_with_mode(
                num_alts,
                vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(50),
                        dp: Some(30),
                        min_dp: Some(25),
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(32_767)],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(45),
                        dp: Some(30),
                        laa: vec![32_767],
                        ad: vec![15, 15],
                        vaf: vec![0.5],
                        pl: vec![400, 0, 420],
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        // Exact u16 BCF sentinel values: 32768 (0x8000) and 32769 (0x8001).
                        gt: [
                            GenotypeAllele::allele(32_768),
                            GenotypeAllele::allele(32_769),
                        ],
                        phased: true,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(55),
                        dp: Some(26),
                        laa: vec![32_768, 32_769],
                        ad: vec![0, 12, 14],
                        vaf: vec![0.4615, 0.5385],
                        pl: vec![900, 800, 600, 800, 0, 700],
                        ps: Some(500),
                        ..SampleGenotypeCall::default()
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(35_000)],
                        ft: Some(FilterStatus::Pass),
                        gq: Some(40),
                        dp: Some(20),
                        laa: vec![35_000],
                        ad: vec![10, 10],
                        vaf: vec![0.5],
                        pl: vec![300, 0, 350],
                        ..SampleGenotypeCall::default()
                    },
                ],
                true,
            ),
        };

        let recs = [rec];
        let vcf_path = dir.path().join("local35k.vcf.gz");
        let bcf_path = dir.path().join("local35k.bcf");
        let dict = BcfStringMap::new_with_local_alleles(ExtraInfoFlags::NONE, false, true);

        for (path, fmt) in [(&vcf_path, OutputFormat::VcfBgzf), (&bcf_path, OutputFormat::Bcf)] {
            let mut writer = CohortVcfWriter::create_with_metadata(
                path,
                &contigs,
                &samples,
                OutputIndexFormat::None,
                4,
                &local_meta,
            )?;
            let chunk = encode_indexed_window_records_for_format_with_options(
                0,
                "chr1",
                &recs,
                fmt,
                4,
                dict,
                VariantIdMode::None,
                0,
            )?;
            writer.write_encoded_window("chr1", &chunk)?;
            writer.finish()?;
        }

        let mut v_reader = vcf::io::Reader::new(bgzf::io::Reader::new(File::open(&vcf_path)?));
        let v_hdr = v_reader.read_header()?;
        let v_recs: Vec<RecordBuf> = v_reader
            .record_bufs(&v_hdr)
            .collect::<std::result::Result<Vec<_>, _>>()?;

        let mut b_reader = bcf::io::Reader::new(File::open(&bcf_path)?);
        let b_hdr = b_reader.read_header()?;
        let b_recs: Vec<RecordBuf> = b_reader
            .record_bufs(&b_hdr)
            .collect::<std::result::Result<Vec<_>, _>>()?;

        let int_vec = |rb: &RecordBuf, s_idx: usize, key: &str| -> Vec<Option<i32>> {
            let sample = rb.samples().values().nth(s_idx).unwrap();
            match sample.get(key).and_then(|v| v) {
                Some(SampleValue::Integer(v)) => vec![Some(*v)],
                Some(SampleValue::Array(SampleArray::Integer(vals))) => vals.clone(),
                _ => vec![],
            }
        };

        for (label, parsed) in [("vcf.gz", &v_recs), ("bcf", &b_recs)] {
            assert_eq!(parsed.len(), 1, "{label}: expected 1 record");
            let r0 = &parsed[0];
            assert_eq!(r0.alternate_bases().as_ref().len(), num_alts);

            assert!(int_vec(r0, 0, "LAA").is_empty(), "{label} S_REF LAA");
            assert_eq!(int_vec(r0, 1, "LAA"), vec![Some(32_767)], "{label} S_32767 LAA");

            let s2_gt = match r0.samples().values().nth(2).unwrap().get("GT").unwrap().unwrap() {
                SampleValue::Genotype(g) => g.as_ref().to_vec(),
                other => panic!("{label}: unexpected GT {other:?}"),
            };
            assert_eq!(s2_gt[0].position(), Some(32_768), "{label} S_SENTINEL GT0");
            assert_eq!(s2_gt[1].position(), Some(32_769), "{label} S_SENTINEL GT1");
            assert_eq!(s2_gt[1].phasing(), Phasing::Phased);
            assert_eq!(
                int_vec(r0, 2, "LAA"),
                vec![Some(32_768), Some(32_769)],
                "{label} S_SENTINEL LAA"
            );

            let s3_gt = match r0.samples().values().nth(3).unwrap().get("GT").unwrap().unwrap() {
                SampleValue::Genotype(g) => g.as_ref().to_vec(),
                other => panic!("{label}: unexpected GT {other:?}"),
            };
            assert_eq!(s3_gt[0].position(), Some(0));
            assert_eq!(s3_gt[1].position(), Some(35_000), "{label} S_35000 GT1");
            assert_eq!(int_vec(r0, 3, "LAA"), vec![Some(35_000)], "{label} S_35000 LAA");
        }

        Ok(())
    }

    #[test]
    fn test_plan_output_cache_reclaim_export_multi_writer_policy() {
        const MIB: u64 = 1024 * 1024;
        let policy = OutputCachePolicy::export_multi_writer();
        assert!(plan_output_cache_reclaim_with_policy(3 * MIB, 0, 0, 0, policy).is_none());

        let p1 = plan_output_cache_reclaim_with_policy(24 * MIB, 0, 0, 0, policy).unwrap();
        assert_eq!(p1.evict_range, Some((0, 8 * MIB)));
        assert_eq!(p1.sweep_range, None);
        assert_eq!(p1.next_sync_offset, 24 * MIB);
        assert_eq!(p1.next_evict_offset, 8 * MIB);

        let p2 = plan_output_cache_reclaim_with_policy(
            80 * MIB,
            p1.next_sync_offset,
            p1.next_evict_offset,
            p1.next_sweep_offset,
            policy,
        )
        .unwrap();
        assert_eq!(p2.evict_range, Some((8 * MIB, 56 * MIB)));
        assert_eq!(p2.sweep_range, Some((0, 16 * MIB)));
        assert_eq!(p2.next_sweep_offset, 16 * MIB);
    }

    #[test]
    fn test_on_the_fly_csi_supports_contigs_above_512mb() -> Result<()> {
        use noodles::bcf;
        use noodles::csi::BinningIndex as _;

        let make_rec = |pos: u32| MergedSiteRecord {
            site: UnifiedSite {
                pos,
                ref_allele: compact_slice![b'C'],
                alt_alleles: compact_slice![compact_slice![b'T']],
                uncalled_alts: compact_slice![],
                qual: 40.0,
            },
            samples: SampleColumns::from_calls(
                1,
                vec![SampleGenotypeCall {
                    gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                    phased: false,
                    ft: Some(FilterStatus::Pass),
                    gq: Some(30),
                    dp: Some(20),
                    min_dp: None,
                    laa: vec![],
                    ad: vec![10, 10],
                    vaf: vec![0.5],
                    pl: vec![30, 0, 40],
                    ps: None,
                    rnc: [NoCallReason::None; 2],
                }],
            ),
            info_dp: 20,
            rich_info: RichInfoFields::default(),
            filter: SiteFilter::PASS,
            info_ns: 1,
            info_an: 2,
            info_ac: compact_slice![1],
            info_af: compact_slice![0.5],
            info_aq: CompactSlice::new(),
        };

        let dir = tempdir()?;
        let samples = vec!["S1".to_string()];
        let dict = BcfStringMap::default();
        let recs = vec![make_rec(1_000), make_rec(700_000_000)];

        // 1. Contigs <= 512 MiB keep default CSI (min_shift=14, depth=5)
        let small_path = dir.path().join("small.vcf.gz");
        let small_contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(250_000_000),
        }];
        let mut small_writer = CohortVcfWriter::create_with_metadata(
            &small_path,
            &small_contigs,
            &samples,
            OutputIndexFormat::Csi,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
            &HeaderMetadata::default(),
        )?;
        let small_chunk = encode_indexed_window_records_for_format_with_options(
            0,
            "chr1",
            &[make_rec(1_000)],
            OutputFormat::VcfBgzf,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
            dict,
            VariantIdMode::None,
            0,
        )?;
        small_writer.write_encoded_window("chr1", &small_chunk)?;
        let small_idx_path = small_writer.finish_with_index()?.expect("expected .csi");
        let small_idx = csi::fs::read(&small_idx_path)?;
        assert_eq!(small_idx.min_shift(), 14);
        assert_eq!(small_idx.depth(), 5);

        // 2. Contig > 2^29 bp (830,829,764 bp) succeeds with depth=6 for both .vcf.gz and .bcf
        let large_contigs = vec![ContigInfo {
            id: 0,
            name: "chr3B".to_string(),
            length: Some(830_829_764),
        }];
        for (file_name, fmt, req_idx) in [
            ("large.vcf.gz", OutputFormat::VcfBgzf, OutputIndexFormat::Csi),
            ("large.bcf", OutputFormat::Bcf, OutputIndexFormat::Tbi),
        ] {
            let out_path = dir.path().join(file_name);
            let mut writer = CohortVcfWriter::create_with_metadata(
                &out_path,
                &large_contigs,
                &samples,
                req_idx,
                DEFAULT_BGZF_COMPRESSION_LEVEL,
                &HeaderMetadata::default(),
            )?;
            let chunk = encode_indexed_window_records_for_format_with_options(
                0,
                "chr3B",
                &recs,
                fmt,
                DEFAULT_BGZF_COMPRESSION_LEVEL,
                dict,
                VariantIdMode::None,
                0,
            )?;
            writer.write_encoded_window("chr3B", &chunk)?;
            let idx_path = writer.finish_with_index()?.expect("expected .csi");
            let idx = csi::fs::read(&idx_path)?;
            assert_eq!(idx.min_shift(), 14, "{file_name} min_shift");
            assert_eq!(idx.depth(), 6, "{file_name} depth");

            let loaded_idx = LoadedIndex::load_for_vcf(&out_path)?;
            let chunks = loaded_idx.query_chunks("chr3B", 699_999_900, 700_000_100)?;
            assert!(!chunks.is_empty(), "{file_name} query_chunks at 700 Mb");
            if fmt == OutputFormat::VcfBgzf {
                let mut seek_reader = bgzf::io::Reader::new(File::open(&out_path)?);
                seek_reader.seek(chunks[0].start())?;
                let mut line = String::new();
                while seek_reader.read_line(&mut line)? > 0 {
                    if line.starts_with("chr3B\t700000000\t") {
                        break;
                    }
                    line.clear();
                }
                assert!(
                    line.starts_with("chr3B\t700000000\t"),
                    "expected chr3B:700000000, got: {line}"
                );
            } else {
                let mut reader = bcf::io::Reader::new(File::open(&out_path)?);
                let header = reader.read_header()?;
                reader.get_mut().seek(chunks[0].start())?;
                let mut found = false;
                for res in reader.record_bufs(&header) {
                    let rb = res?;
                    if rb.variant_start().map(usize::from) == Some(700_000_000) {
                        found = true;
                        break;
                    }
                }
                assert!(found, "expected BCF record at chr3B:700000000");
            }
        }

        // 3. Unknown contig length also chooses depth=6 so positions > 2^29 succeed
        let unknown_path = dir.path().join("unknown_len.vcf.gz");
        let unknown_contigs = vec![ContigInfo {
            id: 0,
            name: "chr3B".to_string(),
            length: None,
        }];
        let mut unknown_writer = CohortVcfWriter::create_with_metadata(
            &unknown_path,
            &unknown_contigs,
            &samples,
            OutputIndexFormat::Csi,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
            &HeaderMetadata::default(),
        )?;
        let unknown_chunk = encode_indexed_window_records_for_format_with_options(
            0,
            "chr3B",
            &[make_rec(700_000_000)],
            OutputFormat::VcfBgzf,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
            dict,
            VariantIdMode::None,
            0,
        )?;
        unknown_writer.write_encoded_window("chr3B", &unknown_chunk)?;
        let unknown_idx_path = unknown_writer.finish_with_index()?.expect("expected .csi");
        let unknown_idx = csi::fs::read(&unknown_idx_path)?;
        assert_eq!(unknown_idx.min_shift(), 14);
        assert_eq!(unknown_idx.depth(), 6);

        Ok(())
    }

    #[test]
    fn test_bcf_vcf42_haploid_and_missing_gt_record_buf_roundtrip() -> Result<()> {
        use noodles::bcf;
        use noodles::vcf;
        use noodles::vcf::variant::io::Write as _;

        let hap_call = |g0: GenotypeAllele, pl: Vec<u16>| SampleGenotypeCall {
            gt: [g0, GenotypeAllele::NONE],
            phased: false,
            ft: Some(FilterStatus::Pass),
            gq: Some(30),
            dp: Some(10),
            min_dp: None,
            laa: vec![],
            ad: vec![5, 5],
            vaf: vec![0.5],
            pl,
            ps: None,
            rnc: [NoCallReason::None; 2],
        };
        let dip_call = SampleGenotypeCall {
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            ft: Some(FilterStatus::Pass),
            gq: Some(40),
            dp: Some(20),
            min_dp: None,
            laa: vec![],
            ad: vec![10, 10],
            vaf: vec![0.5],
            pl: vec![40, 0, 50],
            ps: None,
            rnc: [NoCallReason::None; 2],
        };

        let recs = vec![
            MergedSiteRecord {
                site: UnifiedSite {
                    pos: 10,
                    ref_allele: compact_slice![b'G'],
                    alt_alleles: compact_slice![compact_slice![b'T']],
                    uncalled_alts: compact_slice![],
                    qual: 40.0,
                },
                samples: SampleColumns::from_calls(
                    1,
                    vec![
                        hap_call(GenotypeAllele::REF, vec![0, 30]),
                        hap_call(GenotypeAllele::allele(1), vec![30, 0]),
                        hap_call(GenotypeAllele::MISSING, vec![0, 0]),
                    ],
                ),
                info_dp: 30,
                rich_info: RichInfoFields::default(),
                filter: SiteFilter::PASS,
                info_ns: 2,
                info_an: 2,
                info_ac: compact_slice![1],
                info_af: compact_slice![0.5],
                info_aq: CompactSlice::new(),
            },
            MergedSiteRecord {
                site: UnifiedSite {
                    pos: 20,
                    ref_allele: compact_slice![b'A'],
                    alt_alleles: compact_slice![compact_slice![b'C']],
                    uncalled_alts: compact_slice![],
                    qual: 50.0,
                },
                samples: SampleColumns::from_calls(
                    1,
                    vec![
                        dip_call,
                        hap_call(GenotypeAllele::allele(1), vec![30, 0]),
                        hap_call(GenotypeAllele::MISSING, vec![0, 0]),
                    ],
                ),
                info_dp: 40,
                rich_info: RichInfoFields::default(),
                filter: SiteFilter::PASS,
                info_ns: 2,
                info_an: 3,
                info_ac: compact_slice![2],
                info_af: compact_slice![0.6667],
                info_aq: CompactSlice::new(),
            },
        ];

        let dir = tempdir()?;
        let bcf_path = dir.path().join("vcf42_haploid.bcf");
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chrY".to_string(),
            length: Some(100_000),
        }];
        let samples = vec!["S0".to_string(), "S1".to_string(), "S2".to_string()];
        let dict = BcfStringMap::default();

        let mut writer = CohortVcfWriter::create_with_metadata(
            &bcf_path,
            &contigs,
            &samples,
            OutputIndexFormat::None,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
            &HeaderMetadata::default(),
        )?;
        let chunk = encode_indexed_window_records_for_format_with_options(
            0,
            "chrY",
            &recs,
            OutputFormat::Bcf,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
            dict,
            VariantIdMode::None,
            0,
        )?;
        writer.write_encoded_window("chrY", &chunk)?;
        writer.finish()?;

        let mut reader = bcf::io::Reader::new(File::open(&bcf_path)?);
        let header = reader.read_header()?;
        assert_eq!(header.file_format(), vcf::header::FileFormat::new(4, 2));

        let mut rendered = Vec::new();
        {
            let mut vcf_writer = vcf::io::Writer::new(&mut rendered);
            for res in reader.record_bufs(&header) {
                vcf_writer.write_variant_record(&header, &res?)?;
            }
        }
        let text = String::from_utf8(rendered)?;
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 2);

        fn gts(line: &str) -> Vec<&str> {
            line.split('\t')
                .skip(9)
                .map(|s| s.split(':').next().unwrap())
                .collect()
        }
        assert_eq!(gts(lines[0]), vec!["0", "1", "."]);
        assert_eq!(gts(lines[1]), vec!["0/1", "1", "."]);
        Ok(())
    }
}
