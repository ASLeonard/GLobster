use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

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

use crate::genotyper::{MergedSiteRecord, SampleGenotypeCall};
use crate::index::ContigInfo;
use crate::schema::GenotypeAllele;

/// Format for on-the-fly population VCF index generation alongside `.vcf.gz` / `.bgz` output.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OutputIndexFormat {
    /// Generate a Tabix (`.tbi`) index alongside `.vcf.gz` output (default).
    #[default]
    Tbi,
    /// Generate a Coordinate-Sorted Index (`.csi`) alongside `.vcf.gz` output (supports contigs > 512 Mb).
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
    },
}

impl OnTheFlyIndexer {
    fn new(output_vcf_path: &Path, format: OutputIndexFormat) -> Option<Self> {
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
                Some(Self::Csi {
                    path: PathBuf::from(os),
                    header: IndexHeaderBuilder::vcf().build(),
                    reference_sequence_names: ReferenceSequenceNames::new(),
                    indexer: csi::binning_index::Indexer::<BinnedIndex>::default(),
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
                ..
            } => {
                let (ref_seq_id, _) = reference_sequence_names
                    .insert_full(contig_name.as_bytes().to_vec().into());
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

/// Generates the complete population VCF v4.2 header bytes for the cohort.
pub fn format_vcf_header(contigs: &[ContigInfo], sample_names: &[String]) -> Vec<u8> {
    let mut out = Vec::with_capacity(2048 + sample_names.len() * 16);
    out.extend_from_slice(b"##fileformat=VCFv4.2\n");
    out.extend_from_slice(b"##source=GLobster\n");
    out.extend_from_slice(b"##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    out.extend_from_slice(
        b"##FILTER=<ID=RefCall,Description=\"Genotyping model thinks this site is reference.\">\n",
    );
    out.extend_from_slice(b"##FILTER=<ID=LowQual,Description=\"Low quality variant call.\">\n");
    out.extend_from_slice(
        b"##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total read depth across cohort\">\n",
    );
    out.extend_from_slice(
        b"##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">\n",
    );
    out.extend_from_slice(
        b"##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes for each ALT allele\">\n",
    );
    out.extend_from_slice(b"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    out.extend_from_slice(
        b"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">\n",
    );
    out.extend_from_slice(b"##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n");
    out.extend_from_slice(
        b"##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Read depth for each allele\">\n",
    );
    out.extend_from_slice(
        b"##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Variant allele fractions\">\n",
    );
    out.extend_from_slice(
        b"##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods rounded to the closest integer\">\n",
    );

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

/// Appends a single `MergedSiteRecord` in VCF 4.2 text format to `out`.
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

    // FILTER
    out.extend_from_slice(b"PASS\t");

    // INFO (DP;AN;AC)
    out.extend_from_slice(b"DP=");
    out.extend_from_slice(itoa_buf.format(record.info_dp).as_bytes());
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
    out.push(b'\t');

    // FORMAT
    out.extend_from_slice(b"GT:GQ:DP:AD:VAF:PL");

    // Sample columns
    for call in &record.samples {
        out.push(b'\t');
        format_sample_call(call, out, &mut itoa_buf);
    }
    out.push(b'\n');
}

#[inline]
fn format_sample_call(call: &SampleGenotypeCall, out: &mut Vec<u8>, itoa_buf: &mut itoa::Buffer) {
    // GT
    format_allele(call.gt[0], out, itoa_buf);
    out.push(if call.phased { b'|' } else { b'/' });
    format_allele(call.gt[1], out, itoa_buf);
    out.push(b':');

    // GQ
    match call.gq {
        Some(gq) => out.extend_from_slice(itoa_buf.format(gq).as_bytes()),
        None => out.push(b'.'),
    }
    out.push(b':');

    // DP
    match call.dp {
        Some(dp) => out.extend_from_slice(itoa_buf.format(dp).as_bytes()),
        None => out.push(b'.'),
    }
    out.push(b':');

    // AD
    if call.ad.is_empty() {
        out.push(b'.');
    } else {
        for (i, &val) in call.ad.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(itoa_buf.format(val).as_bytes());
        }
    }
    out.push(b':');

    // VAF
    if call.vaf.is_empty() {
        out.push(b'.');
    } else {
        let mut ryu_buf = ryu::Buffer::new();
        for (i, &val) in call.vaf.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            // Format cleanly (strip trailing ".0" if exact integer like 0.0 or 1.0, or round to 4 decimals)
            let rounded = (val * 10000.0).round() / 10000.0;
            let s = ryu_buf.format_finite(rounded);
            let s = s.strip_suffix(".0").unwrap_or(s);
            out.extend_from_slice(s.as_bytes());
        }
    }
    out.push(b':');

    // PL
    if call.pl.is_empty() {
        out.push(b'.');
    } else {
        for (i, &val) in call.pl.iter().enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(itoa_buf.format(val).as_bytes());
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

/// Compresses raw VCF bytes into self-contained BGZF frames **without** a trailing 28-byte EOF block,
/// allowing buffers from parallel Micro-Windows to be concatenated directly via `write_all`.
pub fn compress_bgzf_chunk(uncompressed: &[u8]) -> Result<Vec<u8>> {
    if uncompressed.is_empty() {
        return Ok(Vec::new());
    }
    let mut writer = bgzf::io::Writer::new(Vec::with_capacity(uncompressed.len() / 2 + 64));
    writer.write_all(uncompressed)?;
    writer.flush()?;
    Ok(writer.into_inner())
}

/// Formats and optionally BGZF-compresses a Micro-Window's `MergedSiteRecord`s on a worker thread,
/// capturing each record's local BGZF virtual-position span for on-the-fly `.tbi`/`.csi` indexing.
pub fn encode_indexed_window_records(
    contig_name: &str,
    records: &[MergedSiteRecord],
    bgzf_compress: bool,
) -> Result<EncodedWindowChunk> {
    if records.is_empty() {
        return Ok(EncodedWindowChunk::default());
    }

    if !bgzf_compress {
        let bytes = format_window_records(contig_name, records);
        return Ok(EncodedWindowChunk {
            bytes,
            index_entries: Vec::new(),
        });
    }

    let approx_line_len = 64 + records[0].samples.len() * 28;
    let mut writer =
        bgzf::io::Writer::new(Vec::with_capacity(records.len() * approx_line_len / 2 + 64));
    let mut line_buf = Vec::with_capacity(approx_line_len);
    let mut index_entries = Vec::with_capacity(records.len());

    for rec in records {
        let local_start_vpos = writer.virtual_position();
        line_buf.clear();
        format_site_record(contig_name, rec, &mut line_buf);
        writer.write_all(&line_buf)?;
        let local_end_vpos = writer.virtual_position();

        index_entries.push(WindowIndexEntry {
            start_pos: rec.site.pos,
            end_pos: rec.site.end_pos(),
            local_start_vpos,
            local_end_vpos,
        });
    }

    writer.flush()?;
    let bytes = writer.into_inner();
    Ok(EncodedWindowChunk {
        bytes,
        index_entries,
    })
}

/// Formats and optionally BGZF-compresses a Micro-Window's `MergedSiteRecord`s on a worker thread.
pub fn encode_window_records(
    contig_name: &str,
    records: &[MergedSiteRecord],
    bgzf_compress: bool,
) -> Result<Vec<u8>> {
    Ok(encode_indexed_window_records(contig_name, records, bgzf_compress)?.bytes)
}

/// Sequential output writer that accepts pre-encoded (and optionally pre-compressed BGZF)
/// Micro-Window byte buffers in genomic order and builds a `.tbi` or `.csi` index on the fly.
pub struct CohortVcfWriter {
    inner: BufWriter<File>,
    bgzf_compressed: bool,
    compressed_offset: u64,
    indexer: Option<OnTheFlyIndexer>,
}

impl CohortVcfWriter {
    /// Creates a new output VCF (`.vcf`) or BGZF-compressed VCF (`.vcf.gz` / `.bgz`) file with
    /// default on-the-fly Tabix (`.tbi`) indexing enabled for BGZF outputs.
    pub fn create(
        output_path: &Path,
        contigs: &[ContigInfo],
        sample_names: &[String],
    ) -> Result<Self> {
        Self::create_with_index(output_path, contigs, sample_names, OutputIndexFormat::Tbi)
    }

    /// Creates a new output VCF (`.vcf`) or BGZF-compressed VCF (`.vcf.gz` / `.bgz`) file and
    /// immediately writes the cohort VCF header, configuring on-the-fly index generation.
    pub fn create_with_index(
        output_path: &Path,
        contigs: &[ContigInfo],
        sample_names: &[String],
        index_format: OutputIndexFormat,
    ) -> Result<Self> {
        let path_str = output_path.to_string_lossy();
        let bgzf_compressed = path_str.ends_with(".gz") || path_str.ends_with(".bgz");

        let file = File::create(output_path)
            .with_context(|| format!("failed to create output file {}", output_path.display()))?;
        let mut inner = BufWriter::with_capacity(4 * 1024 * 1024, file);

        let header_bytes = format_vcf_header(contigs, sample_names);
        let compressed_offset = if bgzf_compressed {
            let compressed_header = compress_bgzf_chunk(&header_bytes)?;
            inner.write_all(&compressed_header)?;
            compressed_header.len() as u64
        } else {
            inner.write_all(&header_bytes)?;
            header_bytes.len() as u64
        };

        let indexer = if bgzf_compressed {
            OnTheFlyIndexer::new(output_path, index_format)
        } else {
            None
        };

        Ok(Self {
            inner,
            bgzf_compressed,
            compressed_offset,
            indexer,
        })
    }

    /// Returns whether this writer expects BGZF-compressed window chunks.
    #[inline]
    pub fn is_bgzf_compressed(&self) -> bool {
        self.bgzf_compressed
    }

    /// Appends a pre-encoded `EncodedWindowChunk` to the output stream and updates the on-the-fly
    /// `.tbi` or `.csi` index by shifting each record's local virtual position by `self.compressed_offset`.
    pub fn write_encoded_window(
        &mut self,
        contig_name: &str,
        chunk: &EncodedWindowChunk,
    ) -> Result<()> {
        if chunk.bytes.is_empty() {
            return Ok(());
        }
        let base_offset = self.compressed_offset;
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
        self.inner.write_all(&chunk.bytes)?;
        self.compressed_offset += chunk.bytes.len() as u64;
        Ok(())
    }

    /// Appends a raw pre-encoded (or pre-compressed BGZF) window byte slice to the output stream.
    pub fn write_window_chunk(&mut self, chunk: &[u8]) -> Result<()> {
        if !chunk.is_empty() {
            self.inner.write_all(chunk)?;
            self.compressed_offset += chunk.len() as u64;
        }
        Ok(())
    }

    /// Appends the final 28-byte BGZF EOF marker (if BGZF-compressed), flushes the VCF file,
    /// and writes the on-the-fly `.tbi` or `.csi` index file if enabled.
    pub fn finish_with_index(mut self) -> Result<Option<PathBuf>> {
        if self.bgzf_compressed {
            self.inner.write_all(&BGZF_EOF_BLOCK)?;
        }
        self.inner.flush()?;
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
    use crate::index::LoadedIndex;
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
                    qual: 50.0,
                },
                samples: vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
                        phased: false,
                        gq: Some(45),
                        dp: Some(30),
                        ad: smallvec![15, 15],
                        vaf: smallvec![0.5],
                        pl: smallvec![45, 0, 50],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::REF, GenotypeAllele::REF],
                        phased: false,
                        gq: Some(50),
                        dp: Some(28),
                        ad: smallvec![28, 0],
                        vaf: smallvec![],
                        pl: smallvec![0, 60, 600],
                    },
                ],
                info_dp: 58,
                info_an: 4,
                info_ac: smallvec![1],
            };

            let rec2 = MergedSiteRecord {
                site: UnifiedSite {
                    pos: 50_000,
                    ref_allele: smallvec![b'C'],
                    alt_alleles: smallvec![smallvec![b'T']],
                    qual: 80.0,
                },
                samples: vec![
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::MISSING, GenotypeAllele::MISSING],
                        phased: false,
                        gq: None,
                        dp: None,
                        ad: smallvec![],
                        vaf: smallvec![],
                        pl: smallvec![],
                    },
                    SampleGenotypeCall {
                        gt: [GenotypeAllele::allele(1), GenotypeAllele::allele(1)],
                        phased: true,
                        gq: Some(60),
                        dp: Some(40),
                        ad: smallvec![0, 40],
                        vaf: smallvec![1.0],
                        pl: smallvec![800, 120, 0],
                    },
                ],
                info_dp: 40,
                info_an: 2,
                info_ac: smallvec![2],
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

            assert!(decompressed.contains("##fileformat=VCFv4.2\n"));
            assert!(decompressed.contains("##contig=<ID=chr1,length=100000>\n"));
            assert!(decompressed.contains(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001\tHG002\n"
            ));
            assert!(decompressed.contains(
                "chr1\t100\t.\tA\tG\t50.0\tPASS\tDP=58;AN=4;AC=1\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15:0.5:45,0,50\t0/0:50:28:28,0:.:0,60,600\n"
            ));
            assert!(decompressed.contains(
                "chr1\t50000\t.\tC\tT\t80.0\tPASS\tDP=40;AN=2;AC=2\tGT:GQ:DP:AD:VAF:PL\t./.:.:.:.:.:.\t1|1:60:40:0,40:1:800,120,0\n"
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
}
