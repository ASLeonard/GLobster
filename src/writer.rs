use std::cell::RefCell;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result, anyhow};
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
use rayon::prelude::*;

use crate::genotyper::{
    FilterConfig, FormatAggregator, MergedSiteRecord, SOA_FT_MISSING, SampleColumns, SiteFilter,
    for_each_genotyped_site_slice_indexed,
};
use crate::index::{ContigInfo, TargetInterval};
use crate::ploidy::ContigPloidyContext;
use crate::schema::{FilterStatus, GenotypeAllele, PackedWindowBuffer};
use crate::unifier::{UnifiedWindow, unify_window_sites_with_carriers};

/// Output file format for the merged population dataset, auto-detected from the file extension.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    /// Uncompressed VCF v4.5 text (`.vcf`).
    VcfText,
    /// BGZF-compressed VCF v4.5 text (`.vcf.gz` / `.bgz`).
    VcfBgzf,
    /// BGZF-compressed binary BCF v2.2 (`.bcf`).
    Bcf,
}

impl OutputFormat {
    /// Detects the output format from the file path extension (`.bcf`, `.vcf.gz`/`.bgz`, or `.vcf`).
    pub fn from_path(path: &Path) -> Self {
        let s = path.to_string_lossy();
        if s.ends_with(".bcf") {
            Self::Bcf
        } else if s.ends_with(".gz") || s.ends_with(".bgz") {
            Self::VcfBgzf
        } else {
            Self::VcfText
        }
    }

    /// Returns true if this format is block-compressed with BGZF (`.vcf.gz`, `.bgz`, or `.bcf`).
    #[inline]
    pub fn is_bgzf_compressed(self) -> bool {
        matches!(self, Self::VcfBgzf | Self::Bcf)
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
                    indexer: csi::binning_index::Indexer::<BinnedIndex>::default(),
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

/// Generates the complete population VCF v4.5 header bytes for the cohort.
pub fn format_vcf_header(contigs: &[ContigInfo], sample_names: &[String]) -> Vec<u8> {
    let mut out = Vec::with_capacity(2048 + sample_names.len() * 16);
    out.extend_from_slice(b"##fileformat=VCFv4.5\n");
    out.extend_from_slice(b"##source=GLobster\n");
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
    out.extend_from_slice(b"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    out.extend_from_slice(
        b"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">\n",
    );
    out.extend_from_slice(b"##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n");
    out.extend_from_slice(
        b"##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">\n",
    );
    out.extend_from_slice(
        b"##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read depth for each allele\">\n",
    );
    out.extend_from_slice(
        b"##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Variant allele fractions\">\n",
    );
    out.extend_from_slice(
        b"##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods rounded to the closest integer\">\n",
    );
    out.extend_from_slice(
        b"##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Sample genotype filter\">\n",
    );
    out.extend_from_slice(b"##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n");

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

/// Appends a single `MergedSiteRecord` in VCF 4.5 text format to `out`.
pub fn format_site_record(contig_name: &str, record: &MergedSiteRecord, out: &mut Vec<u8>) {
    let mut itoa_buf = itoa::Buffer::new();

    // CHROM
    out.extend_from_slice(contig_name.as_bytes());
    out.push(b'\t');

    // POS
    out.extend_from_slice(itoa_buf.format(record.site.pos).as_bytes());
    out.push(b'\t');

    // ID
    out.extend_from_slice(b".\t");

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
    out.push(b'\t');

    // FORMAT
    let has_ps = record.samples.has_ps;
    if has_ps {
        out.extend_from_slice(b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT:PS");
    } else {
        out.extend_from_slice(b"GT:GQ:DP:MIN_DP:AD:VAF:PL:FT");
    }

    // Sample columns
    for idx in 0..record.samples.len() {
        out.push(b'\t');
        format_sample_from_columns(&record.samples, idx, has_ps, out, &mut itoa_buf);
    }
    out.push(b'\n');
}

#[inline]
fn format_sample_from_columns(
    cols: &SampleColumns,
    idx: usize,
    has_ps: bool,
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
        && pl_len >= 1
    {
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
            return;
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

    // AD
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
    } else if pl.len() == 3 && pl[0] == 0 {
        out.extend_from_slice(b"0,");
        if pl[1] == 0 {
            out.push(b'0');
        } else {
            out.extend_from_slice(itoa_buf.format(pl[1]).as_bytes());
        }
        out.push(b',');
        if pl[2] == 0 {
            out.push(b'0');
        } else {
            out.extend_from_slice(itoa_buf.format(pl[2]).as_bytes());
        }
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
}

#[inline]
fn format_allele(a: GenotypeAllele, out: &mut Vec<u8>, itoa_buf: &mut itoa::Buffer) {
    match a.index() {
        Some(idx) => out.extend_from_slice(itoa_buf.format(idx).as_bytes()),
        None => out.push(b'.'),
    }
}

/// Formats all `MergedSiteRecord`s in a Micro-Window into uncompressed VCF text bytes.
pub fn format_window_records(contig_name: &str, records: &[MergedSiteRecord]) -> Vec<u8> {
    if records.is_empty() {
        return Vec::new();
    }
    let approx_line_len = 64 + records[0].samples.len() * 28;
    let mut out = Vec::with_capacity(records.len() * approx_line_len);
    for rec in records {
        format_site_record(contig_name, rec, &mut out);
    }
    out
}

/// BCF v2.2 string map dictionary indices matching the deterministic header order in [`format_vcf_header`]:
/// `0 = PASS`, `1 = RefCall`, `2 = LowQual`, `3 = LowDP`, `4 = LowCallRate`, `5 = Homopolymer`,
/// `6 = DP`, `7 = NS`, `8 = AN`, `9 = AC`, `10 = AF`, `11 = AQ`, `12 = UNCALLED`,
/// `13 = GT`, `14 = GQ`, `15 = MIN_DP`, `16 = AD`, `17 = VAF`, `18 = PL`, `19 = FT`, `20 = PS`.
const BCF_STR_PASS: u8 = 0;
const BCF_STR_REF_CALL: u8 = 1;
const BCF_STR_LOW_QUAL: u8 = 2;
const BCF_STR_LOW_DP: u8 = 3;
const BCF_STR_LOW_CALL_RATE: u8 = 4;
const BCF_STR_HOMOPOLYMER: u8 = 5;
const BCF_STR_DP: u8 = 6;
const BCF_STR_NS: u8 = 7;
const BCF_STR_AN: u8 = 8;
const BCF_STR_AC: u8 = 9;
const BCF_STR_AF: u8 = 10;
const BCF_STR_AQ: u8 = 11;
const BCF_STR_UNCALLED: u8 = 12;
const BCF_STR_GT: u8 = 13;
const BCF_STR_GQ: u8 = 14;
const BCF_STR_MIN_DP: u8 = 15;
const BCF_STR_AD: u8 = 16;
const BCF_STR_VAF: u8 = 17;
const BCF_STR_PL: u8 = 18;
const BCF_STR_FT: u8 = 19;
const BCF_STR_PS: u8 = 20;

const BCF_FLOAT_MISSING_BITS: u32 = 0x7f80_0001;
const BCF_FLOAT_EOV_BITS: u32 = 0x7f80_0002;

/// Generates the uncompressed BCF v2.2 binary header bytes (`b"BCF\x02\x02"`, `u32` length,
/// NUL-terminated ASCII VCF v4.5 header).
pub fn format_bcf_header(contigs: &[ContigInfo], sample_names: &[String]) -> Vec<u8> {
    let vcf_header = format_vcf_header(contigs, sample_names);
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
        for (&v, dst) in values.iter().zip(out[start..].chunks_exact_mut(2)) {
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
    } else {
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

/// Appends a single `MergedSiteRecord` in binary BCF v2.2 format to `out`.
pub fn format_bcf_site_record(contig_id: u16, record: &MergedSiteRecord, out: &mut Vec<u8>) {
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
    let n_info: u16 = 3
        + u16::from(!record.info_ac.is_empty())
        + u16::from(!record.info_af.is_empty())
        + u16::from(!record.info_aq.is_empty())
        + u16::from(!record.site.uncalled_alts.is_empty());
    let n_allele: u16 = (1 + record.site.alt_alleles.len()) as u16;
    out.extend_from_slice(&n_info.to_le_bytes());
    out.extend_from_slice(&n_allele.to_le_bytes());

    // 6. n_fmt_sample (u32: upper 8 bits = n_fmt, lower 24 bits = n_sample)
    let n_sample = record.samples.len() as u32;
    let has_ps = record.samples.has_ps;
    let n_fmt: u32 = if n_sample > 0 {
        8 + u32::from(has_ps)
    } else {
        0
    };
    let n_fmt_sample: u32 = (n_fmt << 24) | (n_sample & 0x00ff_ffff);
    out.extend_from_slice(&n_fmt_sample.to_le_bytes());

    // 7. ID (missing String = Type::String(0) -> 0x07)
    out.push(0x07);

    // 8. REF and ALT alleles
    write_bcf_typed_bytes(out, &record.site.ref_allele);
    for alt in &record.site.alt_alleles {
        write_bcf_typed_bytes(out, alt);
    }

    // 9. FILTER (`PASS` = index 0, or one or more failing filter indices)
    if record.filter.is_pass() {
        out.extend_from_slice(&[0x11, BCF_STR_PASS]);
    } else {
        let mut filter_ids = [0u8; 5];
        let mut n_filters = 0usize;
        for (flag, bcf_idx) in [
            (SiteFilter::REF_CALL, BCF_STR_REF_CALL),
            (SiteFilter::LOW_QUAL, BCF_STR_LOW_QUAL),
            (SiteFilter::LOW_DP, BCF_STR_LOW_DP),
            (SiteFilter::LOW_CALL_RATE, BCF_STR_LOW_CALL_RATE),
            (SiteFilter::HOMOPOLYMER, BCF_STR_HOMOPOLYMER),
        ] {
            if record.filter.contains(flag) {
                filter_ids[n_filters] = bcf_idx;
                n_filters += 1;
            }
        }
        write_bcf_type_descriptor(out, 1, n_filters);
        out.extend_from_slice(&filter_ids[..n_filters]);
    }

    // 10. INFO fields (`DP`, `NS`, `AN`, `AC`, `AF`)
    out.extend_from_slice(&[0x11, BCF_STR_DP]);
    write_bcf_scalar_int(out, record.info_dp as i32);

    out.extend_from_slice(&[0x11, BCF_STR_NS]);
    write_bcf_scalar_int(out, record.info_ns as i32);

    out.extend_from_slice(&[0x11, BCF_STR_AN]);
    write_bcf_scalar_int(out, record.info_an as i32);

    if !record.info_ac.is_empty() {
        out.extend_from_slice(&[0x11, BCF_STR_AC]);
        write_bcf_u32_array(out, &record.info_ac);
    }

    if !record.info_af.is_empty() {
        out.extend_from_slice(&[0x11, BCF_STR_AF]);
        write_bcf_type_descriptor(out, 5, record.info_af.len());
        for &af in &record.info_af {
            let rounded = round_clean_float(af);
            out.extend_from_slice(&rounded.to_le_bytes());
        }
    }

    if !record.info_aq.is_empty() {
        out.extend_from_slice(&[0x11, BCF_STR_AQ]);
        write_bcf_u32_array(out, &record.info_aq);
    }

    if !record.site.uncalled_alts.is_empty() {
        out.extend_from_slice(&[0x11, BCF_STR_UNCALLED]);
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

    let site_end = out.len();
    let l_shared = (site_end - site_start) as u32;

    // 11. Samples (FORMAT series: GT, GQ, DP, MIN_DP, AD, VAF, PL, FT[, PS])
    if !record.samples.is_empty() {
        let cols = &record.samples;

        // GT (Type::Int8(max_ploidy))
        // Per VCF v4.5 / BCF v2.2 (§ 6.3.3.9), the phasing bit (0x01) on allele 0 is explicit:
        // - Called haploid genotypes (`0`, `1`) carry bit 0 = 1; missing `.` is 0x00.
        // - Phased diploid genotypes (`a|b`) carry bit 0 = 1 on BOTH alleles (`a` and `b`).
        if cols.max_ploidy == 1 {
            out.extend_from_slice(&[0x11, BCF_STR_GT, 0x11]);
            out.reserve(cols.len());
            out.extend(cols.gt0.iter().map(|&g| match g.index() {
                Some(idx) => (((idx as u8).saturating_add(1)) << 1) | 0x01,
                None => 0,
            }));
        } else if cols.max_ploidy == 2 && !cols.any_haploid && !cols.any_phased {
            out.extend_from_slice(&[0x11, BCF_STR_GT, 0x21]);
            let start = out.len();
            out.resize(start + cols.len() * 2, 0);
            for ((&g0, &g1), dst) in cols
                .gt0
                .iter()
                .zip(cols.gt1.iter())
                .zip(out[start..].chunks_exact_mut(2))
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
            out.extend_from_slice(&[0x11, BCF_STR_GT, 0x21]);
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
        write_bcf_soa_i16_scalars(out, BCF_STR_GQ, &cols.gq, cols.max_gq);

        // DP (Number=1, Integer)
        write_bcf_soa_i32_scalars(out, BCF_STR_DP, &cols.dp, cols.max_dp);

        // MIN_DP (Number=1, Integer)
        write_bcf_soa_i32_scalars(out, BCF_STR_MIN_DP, &cols.min_dp, cols.max_min_dp);

        // AD (Number=R, Integer)
        out.extend_from_slice(&[0x11, BCF_STR_AD]);
        write_bcf_soa_u16_vectors(
            out,
            &cols.ad_data,
            cols.ad_stride,
            cols.max_ad_len,
            cols.len(),
            cols.max_ad as u16,
        );

        // VAF (Number=A, Float)
        out.extend_from_slice(&[0x11, BCF_STR_VAF]);
        let max_vaf_len = cols.max_vaf_len;
        write_bcf_type_descriptor(out, 5, max_vaf_len);
        let float_missing = BCF_FLOAT_MISSING_BITS.to_le_bytes();
        let float_eov = BCF_FLOAT_EOV_BITS.to_le_bytes();
        let vaf_stride = cols.vaf_stride;
        out.reserve(cols.len() * max_vaf_len * 4);
        if !cols.any_vaf {
            if max_vaf_len == 1 {
                let start = out.len();
                out.resize(start + cols.len() * 4, 0);
                for dst in out[start..].chunks_exact_mut(4) {
                    dst.copy_from_slice(&float_missing);
                }
            } else {
                for _ in 0..cols.len() {
                    out.extend_from_slice(&float_missing);
                    for _ in 1..max_vaf_len {
                        out.extend_from_slice(&float_eov);
                    }
                }
            }
        } else if max_vaf_len == 1 {
            let start = out.len();
            out.resize(start + cols.len() * 4, 0);
            for (i, dst) in out[start..].chunks_exact_mut(4).enumerate() {
                if cols.vaf_len[i] == 0 {
                    dst.copy_from_slice(&float_missing);
                } else {
                    let v = cols.vaf_data[i * vaf_stride];
                    let rounded = (v * 10000.0).round() / 10000.0;
                    dst.copy_from_slice(&rounded.to_le_bytes());
                }
            }
        } else {
            for i in 0..cols.len() {
                let len = cols.vaf_len[i] as usize;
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
        }

        // PL (Number=G, Integer)
        out.extend_from_slice(&[0x11, BCF_STR_PL]);
        write_bcf_soa_u16_vectors(
            out,
            &cols.pl_data,
            cols.pl_stride,
            cols.max_pl_len,
            cols.len(),
            cols.max_pl as u16,
        );

        // FT (Number=1, Type=String / raw_ty = 7)
        out.extend_from_slice(&[0x11, BCF_STR_FT]);
        let max_ft_len = cols.max_ft_len;
        write_bcf_type_descriptor(out, 7, max_ft_len);
        if max_ft_len > 0 && max_ft_len <= 8 {
            let start = out.len();
            out.resize(start + cols.len() * max_ft_len, 0);
            for (&ft_byte, dst) in cols.ft.iter().zip(out[start..].chunks_exact_mut(max_ft_len)) {
                let lut_idx = if ft_byte <= 4 { ft_byte as usize } else { 5 };
                dst.copy_from_slice(&FT_PADDED_LUT[lut_idx][..max_ft_len]);
            }
        } else if max_ft_len > 8 {
            out.reserve(cols.len() * max_ft_len);
            for &ft_byte in &cols.ft {
                if ft_byte == SOA_FT_MISSING {
                    out.push(b'.');
                    for _ in 1..max_ft_len {
                        out.push(0x00);
                    }
                } else {
                    let bytes = FilterStatus::from_u8(ft_byte).as_bytes();
                    out.extend_from_slice(bytes);
                    for _ in bytes.len()..max_ft_len {
                        out.push(0x00);
                    }
                }
            }
        }

        // PS (Number=1, Integer; emitted when at least one sample at this site has a phase set)
        if has_ps {
            write_bcf_soa_i32_scalars(out, BCF_STR_PS, &cols.ps, cols.max_ps);
        }
    }

    let samples_end = out.len();
    let l_indiv = (samples_end - site_end) as u32;
    out[header_pos..header_pos + 4].copy_from_slice(&l_shared.to_le_bytes());
    out[header_pos + 4..header_pos + 8].copy_from_slice(&l_indiv.to_le_bytes());
}

/// Default BGZF output compression level (`4` uses libdeflate's fast greedy mode while keeping
/// compressed BCF/VCF sizes close to level `6`).
pub const DEFAULT_BGZF_COMPRESSION_LEVEL: u8 = 4;

/// Validates and converts an integer BGZF compression level (`0..=12` with `libdeflate`).
pub fn bgzf_compression_level(level: u8) -> Result<bgzf::io::writer::CompressionLevel> {
    bgzf::io::writer::CompressionLevel::try_from(level).map_err(|_| {
        anyhow!(
            "invalid BGZF compression level {level} (expected 0..={})",
            bgzf::io::writer::CompressionLevel::BEST.get()
        )
    })
}

const BGZF_HEADER_SIZE: usize = 18;
const BGZF_TRAILER_SIZE: usize = 8;
const BGZF_MAX_BLOCK_INPUT: usize = 65_280;
const BGZF_STAGING_CAP: usize = BGZF_MAX_BLOCK_INPUT + 8192;

#[inline]
fn libdeflate_level(compression_level: u8) -> Result<libdeflater::CompressionLvl> {
    let _ = bgzf_compression_level(compression_level)?;
    libdeflater::CompressionLvl::new(compression_level as i32)
        .map_err(|_| anyhow!("invalid BGZF compression level {compression_level}"))
}

#[inline]
fn compress_bgzf_block_into(
    compressor: &mut libdeflater::Compressor,
    compress_buf: &mut Vec<u8>,
    data: &[u8],
    out: &mut Vec<u8>,
) -> Result<()> {
    if data.is_empty() {
        return Ok(());
    }
    let bound = compressor.deflate_compress_bound(data.len());
    if compress_buf.len() < bound {
        compress_buf.resize(bound, 0);
    }
    let clen = compressor
        .deflate_compress(data, &mut compress_buf[..bound])
        .map_err(|e| anyhow!("libdeflate deflate_compress failed: {e}"))?;
    let block_size = BGZF_HEADER_SIZE + clen + BGZF_TRAILER_SIZE;
    let bsize = u16::try_from(block_size - 1)
        .map_err(|e| anyhow!("BGZF block size overflow ({block_size} bytes): {e}"))?;
    let bsize_le = bsize.to_le_bytes();
    let crc_le = libdeflater::crc32(data).to_le_bytes();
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

/// Compresses raw VCF/BCF bytes into self-contained BGZF frames **without** a trailing 28-byte EOF block,
/// allowing buffers from parallel Micro-Windows to be concatenated directly via `write_all`.
pub fn compress_bgzf_chunk(uncompressed: &[u8]) -> Result<Vec<u8>> {
    compress_bgzf_chunk_with_level(uncompressed, DEFAULT_BGZF_COMPRESSION_LEVEL)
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
            compress_bgzf_block_into(&mut enc.compressor, &mut enc.compress_buf, block, &mut out)?;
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

/// Encodes and (for `.vcf.gz` / `.bcf`) BGZF-compresses a Micro-Window's `MergedSiteRecord`s on a
/// worker thread according to `output_format`, capturing each record's local BGZF virtual-position
/// span for on-the-fly `.tbi`/`.csi` indexing using [`DEFAULT_BGZF_COMPRESSION_LEVEL`].
pub fn encode_indexed_window_records_for_format(
    contig_id: u16,
    contig_name: &str,
    records: &[MergedSiteRecord],
    output_format: OutputFormat,
) -> Result<EncodedWindowChunk> {
    encode_indexed_window_records_for_format_with_level(
        contig_id,
        contig_name,
        records,
        output_format,
        DEFAULT_BGZF_COMPRESSION_LEVEL,
    )
}

/// Encodes and (for `.vcf.gz` / `.bcf`) BGZF-compresses a Micro-Window's `MergedSiteRecord`s on a
/// worker thread at `compression_level`.
pub fn encode_indexed_window_records_for_format_with_level(
    contig_id: u16,
    contig_name: &str,
    records: &[MergedSiteRecord],
    output_format: OutputFormat,
    compression_level: u8,
) -> Result<EncodedWindowChunk> {
    if records.is_empty() {
        let _ = bgzf_compression_level(compression_level)?;
        return Ok(EncodedWindowChunk::default());
    }

    match output_format {
        OutputFormat::VcfText => {
            let bytes = format_window_records(contig_name, records);
            Ok(EncodedWindowChunk {
                bytes,
                index_entries: Vec::new(),
            })
        }
        OutputFormat::VcfBgzf | OutputFormat::Bcf => {
            let is_bcf = output_format == OutputFormat::Bcf;
            let approx_rec_len = 64 + records[0].samples.len() * if is_bcf { 20 } else { 28 };
            let mut out = Vec::with_capacity(records.len() * approx_rec_len / 6 + 1024);
            let mut index_entries = Vec::with_capacity(records.len());

            with_direct_bgzf_encoder(compression_level, |enc| {
                for rec in records {
                    let (local_start_vpos, local_end_vpos) =
                        enc.write_record_and_vpos(&mut out, |buf| {
                            if is_bcf {
                                format_bcf_site_record(contig_id, rec, buf);
                            } else {
                                format_site_record(contig_name, rec, buf);
                            }
                        })?;
                    index_entries.push(WindowIndexEntry {
                        start_pos: rec.site.pos,
                        end_pos: rec.site.end_pos(),
                        local_start_vpos,
                        local_end_vpos,
                    });
                }
                enc.finish_chunk(&mut out)
            })?;

            shrink_excess_bgzf_capacity(&mut out);
            Ok(EncodedWindowChunk {
                bytes: out,
                index_entries,
            })
        }
    }
}

/// Formats and optionally BGZF-compresses a Micro-Window's `MergedSiteRecord`s on a worker thread,
/// capturing each record's local BGZF virtual-position span for on-the-fly `.tbi`/`.csi` indexing.
pub fn encode_indexed_window_records(
    contig_name: &str,
    records: &[MergedSiteRecord],
    bgzf_compress: bool,
) -> Result<EncodedWindowChunk> {
    let format = if bgzf_compress {
        OutputFormat::VcfBgzf
    } else {
        OutputFormat::VcfText
    };
    encode_indexed_window_records_for_format(0, contig_name, records, format)
}

pub(crate) const SITE_PAR_CHUNK_SIZE: usize = 256;

#[inline]
pub(crate) fn adaptive_site_par_chunk_size(num_samples: usize) -> usize {
    let raw = 2_097_152usize / (num_samples.max(1).saturating_mul(20));
    let aligned = (raw / 32).max(1) * 32;
    aligned.clamp(32, SITE_PAR_CHUNK_SIZE)
}

struct DirectBgzfEncoder {
    compressor: libdeflater::Compressor,
    level: u8,
    staging_buf: Vec<u8>,
    compress_buf: Vec<u8>,
}

impl DirectBgzfEncoder {
    fn new(compression_level: u8) -> Result<Self> {
        let lvl = libdeflate_level(compression_level)?;
        Ok(Self {
            compressor: libdeflater::Compressor::new(lvl),
            level: compression_level,
            staging_buf: Vec::with_capacity(BGZF_STAGING_CAP),
            compress_buf: vec![0u8; 65_536 + 64],
        })
    }

    #[inline]
    fn ensure_level(&mut self, compression_level: u8) -> Result<()> {
        if self.level != compression_level {
            let lvl = libdeflate_level(compression_level)?;
            self.compressor = libdeflater::Compressor::new(lvl);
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
                    &mut self.compressor,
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
                &mut self.compressor,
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
    let _ = libdeflate_level(compression_level)?;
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
) -> Result<(usize, EncodedWindowChunk)> {
    let slice_len = slice_end.saturating_sub(slice_start);

    match output_format {
        OutputFormat::VcfText => {
            let approx_line_len = 64 + sample_windows.len() * 28;
            let mut bytes = Vec::with_capacity(slice_len.max(1) * approx_line_len);
            let site_count = for_each_genotyped_site_slice_indexed(
                sample_windows,
                unified_window,
                slice_start,
                slice_end,
                window_end,
                contig_ploidy,
                filter_config,
                aggregator,
                |rec| {
                    format_site_record(contig_name, rec, &mut bytes);
                    Ok(())
                },
            )?;
            if site_count == 0 {
                return Ok((0, EncodedWindowChunk::default()));
            }
            Ok((
                site_count,
                EncodedWindowChunk {
                    bytes,
                    index_entries: Vec::new(),
                },
            ))
        }
        OutputFormat::VcfBgzf | OutputFormat::Bcf => {
            let is_bcf = output_format == OutputFormat::Bcf;
            let approx_rec_len = 64 + sample_windows.len() * if is_bcf { 20 } else { 28 };
            let mut index_entries = Vec::with_capacity(slice_len);
            let mut bytes = Vec::with_capacity(slice_len.max(1) * approx_rec_len / 6 + 1024);
            let site_count = with_direct_bgzf_encoder(compression_level, |enc| {
                let site_count = for_each_genotyped_site_slice_indexed(
                    sample_windows,
                    unified_window,
                    slice_start,
                    slice_end,
                    window_end,
                    contig_ploidy,
                    filter_config,
                    aggregator,
                    |rec| {
                        let (local_start_vpos, local_end_vpos) =
                            enc.write_record_and_vpos(&mut bytes, |buf| {
                                if is_bcf {
                                    format_bcf_site_record(contig_id, rec, buf);
                                } else {
                                    format_site_record(contig_name, rec, buf);
                                }
                            })?;
                        index_entries.push(WindowIndexEntry {
                            start_pos: rec.site.pos,
                            end_pos: rec.site.end_pos(),
                            local_start_vpos,
                            local_end_vpos,
                        });
                        Ok(())
                    },
                )?;
                if site_count == 0 {
                    return Ok(0);
                }
                enc.finish_chunk(&mut bytes)?;
                Ok(site_count)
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
    }
}

/// Streams genotyping and VCF/BCF2 encoding (plus optional BGZF compression & index coordinates)
/// for a single Micro-Window without allocating a `Vec<MergedSiteRecord>` across all window sites,
/// using [`DEFAULT_BGZF_COMPRESSION_LEVEL`].
#[allow(clippy::too_many_arguments)]
pub fn genotype_and_encode_window_for_format<A: FormatAggregator>(
    contig_id: u16,
    contig_name: &str,
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
    contig_ploidy: Option<&ContigPloidyContext>,
    filter_config: &FilterConfig,
    aggregator: &A,
    output_format: OutputFormat,
) -> Result<(usize, EncodedWindowChunk)> {
    genotype_and_encode_window_for_format_with_level(
        contig_id,
        contig_name,
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        contig_ploidy,
        filter_config,
        aggregator,
        output_format,
        DEFAULT_BGZF_COMPRESSION_LEVEL,
    )
}

/// Streams genotyping and VCF/BCF2 encoding (plus optional BGZF compression & index coordinates)
/// for a single Micro-Window at `compression_level`.
/// When a window contains many unified sites, parallelizes genotyping and BGZF encoding across
/// site slices so large cohorts with small batches saturate all worker threads.
#[allow(clippy::too_many_arguments)]
pub fn genotype_and_encode_window_for_format_with_level<A: FormatAggregator>(
    contig_id: u16,
    contig_name: &str,
    sample_windows: &[PackedWindowBuffer],
    window_start: u32,
    window_end: u32,
    target_intervals: Option<&[TargetInterval]>,
    contig_ploidy: Option<&ContigPloidyContext>,
    filter_config: &FilterConfig,
    aggregator: &A,
    output_format: OutputFormat,
    compression_level: u8,
) -> Result<(usize, EncodedWindowChunk)> {
    let _ = bgzf_compression_level(compression_level)?;
    let unified = unify_window_sites_with_carriers(
        sample_windows,
        window_start,
        window_end,
        target_intervals,
        contig_ploidy,
        filter_config.spanning_deletions,
    );
    let total = unified.sites.len();
    if total == 0 {
        return Ok((0, EncodedWindowChunk::default()));
    }

    let chunk_size = adaptive_site_par_chunk_size(sample_windows.len());
    if total <= chunk_size || rayon::current_num_threads() <= 1 {
        return encode_site_slice_indexed_for_format(
            contig_id,
            contig_name,
            sample_windows,
            &unified,
            0,
            total,
            window_end,
            contig_ploidy,
            filter_config,
            aggregator,
            output_format,
            compression_level,
        );
    }

    let num_chunks = total.div_ceil(chunk_size);
    let sub_chunks: Vec<(usize, EncodedWindowChunk)> = (0..num_chunks)
        .into_par_iter()
        .map(|chunk_idx| {
            let start = chunk_idx * chunk_size;
            let end = (start + chunk_size).min(total);
            encode_site_slice_indexed_for_format(
                contig_id,
                contig_name,
                sample_windows,
                &unified,
                start,
                end,
                window_end,
                contig_ploidy,
                filter_config,
                aggregator,
                output_format,
                compression_level,
            )
        })
        .collect::<Result<Vec<_>>>()?;

    let total_bytes: usize = sub_chunks.iter().map(|(_, c)| c.bytes.len()).sum();
    let total_entries: usize = sub_chunks.iter().map(|(_, c)| c.index_entries.len()).sum();
    let mut combined = EncodedWindowChunk {
        bytes: Vec::with_capacity(total_bytes),
        index_entries: Vec::with_capacity(total_entries),
    };
    let mut total_sites = 0usize;

    for (site_count, sub_chunk) in sub_chunks {
        total_sites += site_count;
        if sub_chunk.bytes.is_empty() {
            continue;
        }
        let base_offset = combined.bytes.len() as u64;
        for entry in sub_chunk.index_entries {
            combined.index_entries.push(WindowIndexEntry {
                start_pos: entry.start_pos,
                end_pos: entry.end_pos,
                local_start_vpos: shift_virtual_position(entry.local_start_vpos, base_offset)?,
                local_end_vpos: shift_virtual_position(entry.local_end_vpos, base_offset)?,
            });
        }
        combined.bytes.extend_from_slice(&sub_chunk.bytes);
    }

    Ok((total_sites, combined))
}

/// Formats and optionally BGZF-compresses a Micro-Window's `MergedSiteRecord`s on a worker thread.
pub fn encode_window_records(
    contig_name: &str,
    records: &[MergedSiteRecord],
    bgzf_compress: bool,
) -> Result<Vec<u8>> {
    Ok(encode_indexed_window_records(contig_name, records, bgzf_compress)?.bytes)
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
const OUTPUT_CACHE_RECLAIM_INTERVAL: u64 = 32 * 1024 * 1024;
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
const OUTPUT_CACHE_ALIGN: u64 = 4 * 1024 * 1024;
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
const OUTPUT_CACHE_EVICT_LAG: u64 = 256 * 1024 * 1024;
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
const OUTPUT_CACHE_SWEEP_LAG: u64 = 1536 * 1024 * 1024;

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
struct OutputReclaimPlan {
    sync_range: Option<(u64, u64)>,
    evict_range: Option<(u64, u64)>,
    sweep_range: Option<(u64, u64)>,
    next_sync_offset: u64,
    next_evict_offset: u64,
    next_sweep_offset: u64,
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
#[inline]
fn plan_output_cache_reclaim(
    kernel_written: u64,
    last_sync_offset: u64,
    last_evict_offset: u64,
    last_sweep_offset: u64,
    sync_file_range_enabled: bool,
) -> Option<OutputReclaimPlan> {
    if kernel_written.saturating_sub(last_sync_offset) < OUTPUT_CACHE_RECLAIM_INTERVAL {
        return None;
    }
    let sync_end = kernel_written & !(OUTPUT_CACHE_ALIGN - 1);
    if sync_end <= last_sync_offset {
        return None;
    }
    let sync_range = sync_file_range_enabled.then_some((last_sync_offset, sync_end - last_sync_offset));
    let evict_end = sync_end.saturating_sub(OUTPUT_CACHE_EVICT_LAG) & !(OUTPUT_CACHE_ALIGN - 1);
    let evict_range =
        (evict_end > last_evict_offset).then_some((last_evict_offset, evict_end - last_evict_offset));
    let sweep_end = sync_end.saturating_sub(OUTPUT_CACHE_SWEEP_LAG) & !(OUTPUT_CACHE_ALIGN - 1);
    let sweep_range =
        (sweep_end > last_sweep_offset).then_some((last_sweep_offset, sweep_end - last_sweep_offset));
    Some(OutputReclaimPlan {
        sync_range,
        evict_range,
        sweep_range,
        next_sync_offset: sync_end,
        next_evict_offset: evict_end.max(last_evict_offset),
        next_sweep_offset: sweep_end.max(last_sweep_offset),
    })
}

/// Sequential output writer that accepts pre-encoded (and optionally pre-compressed BGZF)
/// Micro-Window byte buffers in genomic order and builds a `.tbi` or `.csi` index on the fly.
pub struct CohortVcfWriter {
    inner: BufWriter<File>,
    output_format: OutputFormat,
    compressed_offset: u64,
    last_sync_offset: u64,
    last_evict_offset: u64,
    last_sweep_offset: u64,
    output_sync_file_range: bool,
    indexer: Option<OnTheFlyIndexer>,
}

impl CohortVcfWriter {
    /// Creates a new output VCF (`.vcf`), BGZF-compressed VCF (`.vcf.gz` / `.bgz`), or BCF2 (`.bcf`)
    /// file with default on-the-fly indexing enabled (`.tbi` for `.vcf.gz`, `.csi` for `.bcf`).
    pub fn create(
        output_path: &Path,
        contigs: &[ContigInfo],
        sample_names: &[String],
    ) -> Result<Self> {
        Self::create_with_index(output_path, contigs, sample_names, OutputIndexFormat::Tbi)
    }

    /// Creates a new output VCF (`.vcf`), BGZF-compressed VCF (`.vcf.gz` / `.bgz`), or BCF2 (`.bcf`)
    /// file and immediately writes the cohort header, configuring on-the-fly index generation
    /// using [`DEFAULT_BGZF_COMPRESSION_LEVEL`].
    pub fn create_with_index(
        output_path: &Path,
        contigs: &[ContigInfo],
        sample_names: &[String],
        index_format: OutputIndexFormat,
    ) -> Result<Self> {
        Self::create_with_options(
            output_path,
            contigs,
            sample_names,
            index_format,
            DEFAULT_BGZF_COMPRESSION_LEVEL,
        )
    }

    /// Creates a new output VCF (`.vcf`), BGZF-compressed VCF (`.vcf.gz` / `.bgz`), or BCF2 (`.bcf`)
    /// file and immediately writes the cohort header with configurable index format and BGZF compression level.
    pub fn create_with_options(
        output_path: &Path,
        contigs: &[ContigInfo],
        sample_names: &[String],
        index_format: OutputIndexFormat,
        compression_level: u8,
    ) -> Result<Self> {
        let _ = bgzf_compression_level(compression_level)?;
        let output_format = OutputFormat::from_path(output_path);

        let file = File::create(output_path)
            .with_context(|| format!("failed to create output file {}", output_path.display()))?;
        let mut inner = BufWriter::with_capacity(4 * 1024 * 1024, file);

        let compressed_offset = match output_format {
            OutputFormat::VcfText => {
                let header_bytes = format_vcf_header(contigs, sample_names);
                inner.write_all(&header_bytes)?;
                header_bytes.len() as u64
            }
            OutputFormat::VcfBgzf => {
                let header_bytes = format_vcf_header(contigs, sample_names);
                let compressed_header =
                    compress_bgzf_chunk_with_level(&header_bytes, compression_level)?;
                inner.write_all(&compressed_header)?;
                compressed_header.len() as u64
            }
            OutputFormat::Bcf => {
                let bcf_header = format_bcf_header(contigs, sample_names);
                let compressed_header =
                    compress_bgzf_chunk_with_level(&bcf_header, compression_level)?;
                inner.write_all(&compressed_header)?;
                compressed_header.len() as u64
            }
        };

        // BCF2 binary files cannot use Tabix (.tbi) line-based indexing; automatically use CSI (.bcf.csi)
        let effective_index_format = match (output_format, index_format) {
            (OutputFormat::VcfText, _) => OutputIndexFormat::None,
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
            output_sync_file_range: false,
            indexer,
        })
    }

    /// Configures whether output page cache reclamation initiates `sync_file_range(SYNC_FILE_RANGE_WRITE)`
    /// every 32 MiB on Linux (default `false`).
    #[inline]
    pub fn set_output_sync_file_range(&mut self, enabled: bool) {
        self.output_sync_file_range = enabled;
    }

    /// Initiates 4 MiB-aligned writeback (when enabled) on each newly written 32 MiB output chunk
    /// while evicting clean pages at a 256 MiB trailing cursor plus a secondary 1.5 GiB sweep cursor
    /// to catch late-flushed dirty pages.
    #[inline]
    fn maybe_reclaim_output_cache(&mut self) {
        #[cfg(target_os = "linux")]
        {
            let kernel_written = self
                .compressed_offset
                .saturating_sub(self.inner.buffer().len() as u64);
            let Some(plan) = plan_output_cache_reclaim(
                kernel_written,
                self.last_sync_offset,
                self.last_evict_offset,
                self.last_sweep_offset,
                self.output_sync_file_range,
            ) else {
                return;
            };
            use std::os::unix::io::AsRawFd;
            let fd = self.inner.get_ref().as_raw_fd();
            if let Some((offset, len)) = plan.sync_range {
                unsafe {
                    let _ = libc::sync_file_range(
                        fd,
                        offset as _,
                        len as _,
                        libc::SYNC_FILE_RANGE_WRITE,
                    );
                }
            }
            if let Some((offset, len)) = plan.evict_range {
                unsafe {
                    let _ = libc::posix_fadvise(
                        fd,
                        offset as libc::off_t,
                        len as libc::off_t,
                        libc::POSIX_FADV_DONTNEED,
                    );
                }
            }
            if let Some((offset, len)) = plan.sweep_range {
                unsafe {
                    let _ = libc::posix_fadvise(
                        fd,
                        offset as libc::off_t,
                        len as libc::off_t,
                        libc::POSIX_FADV_DONTNEED,
                    );
                }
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
                self.output_sync_file_range,
            );
        }
    }

    /// Returns the detected [`OutputFormat`] (`VcfText`, `VcfBgzf`, or `Bcf`) for this writer.
    #[inline]
    pub fn output_format(&self) -> OutputFormat {
        self.output_format
    }

    /// Returns whether this writer expects BGZF-compressed window chunks.
    #[inline]
    pub fn is_bgzf_compressed(&self) -> bool {
        self.output_format.is_bgzf_compressed()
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

    /// Appends a raw pre-encoded (or pre-compressed BGZF) window byte slice to the output stream.
    pub fn write_window_chunk(&mut self, chunk: &[u8]) -> Result<()> {
        if !chunk.is_empty() {
            self.inner.write_all(chunk)?;
            self.compressed_offset += chunk.len() as u64;
            self.maybe_reclaim_output_cache();
        }
        Ok(())
    }

    /// Appends the final 28-byte BGZF EOF marker (if BGZF-compressed), flushes the VCF/BCF file,
    /// and writes the on-the-fly `.tbi` or `.csi` index file if enabled.
    pub fn finish_with_index(mut self) -> Result<Option<PathBuf>> {
        if self.is_bgzf_compressed() {
            self.inner.write_all(&BGZF_EOF_BLOCK)?;
        }
        self.inner.flush()?;
        #[cfg(target_os = "linux")]
        {
            use std::os::unix::io::AsRawFd;
            unsafe {
                let _ = libc::posix_fadvise(
                    self.inner.get_ref().as_raw_fd(),
                    self.last_sweep_offset as libc::off_t,
                    0,
                    libc::POSIX_FADV_DONTNEED,
                );
            }
        }
        match self.indexer {
            Some(indexer) => Ok(Some(indexer.finish()?)),
            None => Ok(None),
        }
    }

    /// Appends the final 28-byte BGZF EOF marker (if BGZF-compressed), flushes the file,
    /// and writes any configured index file.
    pub fn finish(self) -> Result<()> {
        let _ = self.finish_with_index()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotyper::SampleGenotypeCall;
    use crate::index::LoadedIndex;
    use crate::schema::FilterStatus;
    use crate::unifier::UnifiedSite;
    use smallvec::smallvec;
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

            let mut writer =
                CohortVcfWriter::create_with_index(&out_path, &contigs, &samples, index_format)?;
            assert!(writer.is_bgzf_compressed());

            let rec1 = MergedSiteRecord {
                site: UnifiedSite {
                    pos: 100,
                    ref_allele: smallvec![b'A'],
                    alt_alleles: smallvec![smallvec![b'G']],
                    uncalled_alts: smallvec![],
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
                            ad: smallvec![15, 15],
                            vaf: smallvec![0.5],
                            pl: smallvec![45, 0, 50],
                            ps: None,
                        },
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                            phased: false,
                            ft: Some(FilterStatus::Pass),
                            gq: Some(50),
                            dp: Some(32),
                            min_dp: Some(28),
                            ad: smallvec![28, 0],
                            vaf: smallvec![],
                            pl: smallvec![0, 60, 600],
                            ps: None,
                        },
                    ],
                ),
                info_dp: 62,
                filter: SiteFilter::PASS,
                info_ns: 2,
                info_an: 4,
                info_ac: smallvec![1],
                info_af: smallvec![0.25],
                info_aq: smallvec![],
            };

            let rec2 = MergedSiteRecord {
                site: UnifiedSite {
                    pos: 50_000,
                    ref_allele: smallvec![b'C'],
                    alt_alleles: smallvec![smallvec![b'T']],
                    uncalled_alts: smallvec![smallvec![b'A']],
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
                            ad: smallvec![],
                            vaf: smallvec![],
                            pl: smallvec![],
                            ps: None,
                        },
                        SampleGenotypeCall {
                            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                            phased: true,
                            ft: Some(FilterStatus::LowQual),
                            gq: Some(60),
                            dp: Some(40),
                            min_dp: None,
                            ad: smallvec![0, 40],
                            vaf: smallvec![1.0],
                            pl: smallvec![800, 120, 0],
                            ps: Some(50_000),
                        },
                    ],
                ),
                info_dp: 40,
                filter: SiteFilter::LOW_QUAL.with(SiteFilter::LOW_CALL_RATE),
                info_ns: 1,
                info_an: 2,
                info_ac: smallvec![2],
                info_af: smallvec![1.0],
                info_aq: smallvec![],
            };

            // Compress two windows independently and concatenate them with on-the-fly indexing
            let chunk1 = encode_indexed_window_records("chr1", &[rec1], true)?;
            let chunk2 = encode_indexed_window_records("chr1", &[rec2], true)?;

            writer.write_encoded_window("chr1", &chunk1)?;
            writer.write_encoded_window("chr1", &chunk2)?;
            let idx_path = writer.finish_with_index()?.expect("expected index path");
            assert!(idx_path.exists());

            // 1. Decompress the entire concatenated BGZF file
            let mut reader = bgzf::io::Reader::new(File::open(&out_path)?);
            let mut decompressed = String::new();
            reader.read_to_string(&mut decompressed)?;

            assert!(decompressed.contains("##fileformat=VCFv4.5\n"));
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
        let mut writer = CohortVcfWriter::create(&out_path, &contigs, &samples)?;
        assert_eq!(writer.output_format(), OutputFormat::Bcf);
        assert!(writer.is_bgzf_compressed());

        let rec1 = MergedSiteRecord {
            site: UnifiedSite {
                pos: 100,
                ref_allele: smallvec![b'A'],
                alt_alleles: smallvec![smallvec![b'G']],
                uncalled_alts: smallvec![],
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
                        ad: smallvec![15, 15],
                        vaf: smallvec![0.5],
                        pl: smallvec![45, 0, 50],
                        ps: None,
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        phased: false,
                        ft: Some(FilterStatus::Pass),
                        gq: Some(50),
                        dp: Some(32),
                        min_dp: Some(28),
                        ad: smallvec![28, 0],
                        vaf: smallvec![],
                        pl: smallvec![0, 60, 600],
                        ps: None,
                    },
                ],
            ),
            info_dp: 62,
            filter: SiteFilter::PASS,
            info_ns: 2,
            info_an: 4,
            info_ac: smallvec![1],
            info_af: smallvec![0.25],
            info_aq: smallvec![45],
        };

        let rec2 = MergedSiteRecord {
            site: UnifiedSite {
                pos: 50_000,
                ref_allele: smallvec![b'C'],
                alt_alleles: smallvec![smallvec![b'T']],
                uncalled_alts: smallvec![smallvec![b'A']],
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
                        ad: smallvec![],
                        vaf: smallvec![],
                        pl: smallvec![],
                        ps: None,
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                        phased: true,
                        ft: Some(FilterStatus::LowQual),
                        gq: Some(60),
                        dp: Some(40),
                        min_dp: None,
                        ad: smallvec![0, 40],
                        vaf: smallvec![1.0],
                        pl: smallvec![800, 120, 0],
                        ps: Some(50_000),
                    },
                ],
            ),
            info_dp: 40,
            filter: SiteFilter::LOW_QUAL.with(SiteFilter::LOW_CALL_RATE),
            info_ns: 1,
            info_an: 2,
            info_ac: smallvec![2],
            info_af: smallvec![1.0],
            info_aq: smallvec![120],
        };

        let chunk1 =
            encode_indexed_window_records_for_format(0, "chr1", &[rec1], OutputFormat::Bcf)?;
        let chunk2 =
            encode_indexed_window_records_for_format(0, "chr1", &[rec2], OutputFormat::Bcf)?;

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
            let alt_bases = rec_buf.alternate_bases().as_ref().to_vec();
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
        assert!(bgzf_compression_level(13).is_err());

        let mut s0 = PackedWindowBuffer::new();
        s0.variants.push(VariantRecord {
            pos: 100,
            qual: 50.0,
            filter: FilterStatus::Pass,
            ref_allele: b"A".as_slice().into(),
            alt_alleles: smallvec![b"G".as_slice().into()],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 45,
            dp: 30,
            min_dp: None,
            ad: smallvec![15, 15, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![45, 0, 50, 99, 99, 990],
            ps: None,
        });
        s0.variants.push(VariantRecord {
            pos: 20_000,
            qual: 60.0,
            filter: FilterStatus::Pass,
            ref_allele: b"C".as_slice().into(),
            alt_alleles: smallvec![b"T".as_slice().into()],
            gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
            phased: false,
            gq: 60,
            dp: 40,
            min_dp: None,
            ad: smallvec![0, 40, 0],
            vaf: smallvec![1.0, 0.0],
            pl: smallvec![120, 40, 0, 120, 40, 120],
            ps: None,
        });
        s0.variants.push(VariantRecord {
            pos: 50_000,
            qual: 80.0,
            filter: FilterStatus::Pass,
            ref_allele: b"G".as_slice().into(),
            alt_alleles: smallvec![b"A".as_slice().into()],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 55,
            dp: 36,
            min_dp: None,
            ad: smallvec![18, 18, 0],
            vaf: smallvec![0.5, 0.0],
            pl: smallvec![55, 0, 60, 99, 99, 990],
            ps: None,
        });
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
        )?;
        assert_eq!((n0, n1, n2), (1, 1, 1));
        assert_eq!(c0.index_entries[0].local_start_vpos.compressed(), 0);
        assert_eq!(c1.index_entries[0].local_start_vpos.compressed(), 0);
        assert_eq!(c2.index_entries[0].local_start_vpos.compressed(), 0);
        assert_eq!(c0.index_entries[0].local_start_vpos.uncompressed(), 0);
        assert_eq!(c1.index_entries[0].local_start_vpos.uncompressed(), 0);
        assert_eq!(c2.index_entries[0].local_start_vpos.uncompressed(), 0);

        let out_path = dir.path().join("reused.bcf");
        let mut writer = CohortVcfWriter::create_with_options(
            &out_path,
            &contigs,
            &samples,
            OutputIndexFormat::Csi,
            1,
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
        assert_eq!(
            plan_output_cache_reclaim(31 * mib, 0, 0, 0, true),
            None
        );

        // 35 MiB written -> aligns down to 32 MiB, syncs [0, 32 MiB), no eviction yet (< 256 MiB)
        let p1 = plan_output_cache_reclaim(35 * mib, 0, 0, 0, true).unwrap();
        assert_eq!(p1.sync_range, Some((0, 32 * mib)));
        assert_eq!(p1.evict_range, None);
        assert_eq!(p1.sweep_range, None);
        assert_eq!(p1.next_sync_offset, 32 * mib);

        // At 265 MiB with sync_file_range disabled -> aligns to 264 MiB, evicts [0, 8 MiB)
        let p2 = plan_output_cache_reclaim(265 * mib, 224 * mib, 0, 0, false).unwrap();
        assert_eq!(p2.sync_range, None);
        assert_eq!(p2.evict_range, Some((0, 8 * mib)));
        assert_eq!(p2.sweep_range, None);
        assert_eq!(p2.next_sync_offset, 264 * mib);
        assert_eq!(p2.next_evict_offset, 8 * mib);

        // At 1600 MiB -> syncs [1568, 1600), evicts [1312, 1344), sweeps [32, 64)
        let p3 = plan_output_cache_reclaim(1600 * mib, 1568 * mib, 1312 * mib, 32 * mib, true)
            .unwrap();
        assert_eq!(p3.sync_range, Some((1568 * mib, 32 * mib)));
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
                    alt_alleles: smallvec![b"G".as_slice().into()],
                    uncalled_alts: smallvec![],
                    qual: 55.0,
                },
                samples: cols,
                info_dp: (num_samples as u32) * 28,
                filter: SiteFilter::PASS,
                info_ns: num_samples as u32,
                info_an: (num_samples as u32) * 2,
                info_ac: smallvec![1],
                info_af: smallvec![1.0 / (2 * num_samples) as f32],
                info_aq: smallvec![40],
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

        let chunk1 = encode_indexed_window_records_for_format_with_level(
            0,
            "chr1",
            &[rec_small, rec_big],
            OutputFormat::Bcf,
            4,
        )?;
        let chunk2 = encode_indexed_window_records_for_format_with_level(
            0,
            "chr1",
            &[rec_tail],
            OutputFormat::Bcf,
            1,
        )?;

        let mut writer = CohortVcfWriter::create_with_options(
            &out_path,
            &contigs,
            &samples,
            OutputIndexFormat::Csi,
            4,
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
}
