use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::ffi::OsString;
use std::fs::{self, File, OpenOptions};
use std::io::{BufWriter, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread::JoinHandle;
use std::time::Instant;

use anyhow::{Context, Result, anyhow, bail};
use rayon::prelude::*;

use crate::index::{
    ContigInfo, MacroRegion, SampleCallerProvenance, TargetInterval,
    expand_target_intervals_to_windows, overlaps_sorted_intervals,
};
use crate::parser::RegionWindowPacker;
use crate::schema::{
    AlleleBytes, AltIter, CompactSlice, FilterStatus, GenotypeAllele, PackedWindowBuffer,
    REF_FLAG_HAS_PS, RefBlock, SpilledVariantPayload, VariantRecord, VariantStorage,
    INLINE_BASES_CAP, INLINE_NO_ALT,
};

pub const GLST_FORMAT_NAME: &str = "ornatus";
pub const GLST_MAGIC: &[u8; 16] = b"GLST:ornatus\0\0\0\0";
pub const GLST_END_MAGIC: &[u8; 8] = b"ornatus!";
pub const DEFAULT_STORE_BATCH_SIZE: usize = 256;
pub const DEFAULT_STORE_COMPRESSION_LEVEL: u8 = 2;

const STORE_VERSION: u16 = 1;
const PREAMBLE_SIZE: usize = 32;
const TILE_PREFIX_SIZE: usize = 44;
const TRAILER_SIZE: usize = 32;

const FLAG_HAS_RAW_HEADERS: u8 = 1 << 0;
const FLAG_EXTERNAL_INDEX: u8 = 1 << 1;

pub const ASYNC_STORE_WRITER_QUEUE_DEPTH: usize = 6;
const STORE_READ_COALESCE_MAX_BYTES: u64 = 16 * 1024 * 1024;
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
const STORE_DEEP_SWEEP_INTERVAL: u64 = 1024 * 1024 * 1024;
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
const STORE_READ_COALESCE_GAP: u64 = 4096;
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
const STORE_PAGE_ALIGN: u64 = 4096;

#[inline]
pub fn recommended_store_writer_queue_depth(memory_budget_bytes: Option<u64>) -> usize {
    if memory_budget_bytes.is_some_and(|b| b < 16 * 1024 * 1024 * 1024) {
        2
    } else {
        ASYNC_STORE_WRITER_QUEUE_DEPTH
    }
}

#[inline]
pub fn recommended_store_prefetch_depth(memory_budget_bytes: Option<u64>) -> usize {
    match memory_budget_bytes {
        Some(b) if b < 8 * 1024 * 1024 * 1024 => 1,
        Some(b) if b < 16 * 1024 * 1024 * 1024 => 2,
        _ => 4,
    }
}

pub fn external_index_path(path: &Path) -> PathBuf {
    let mut os: OsString = path.as_os_str().to_os_string();
    os.push(".glidx");
    PathBuf::from(os)
}

pub fn same_file_path(a: &Path, b: &Path) -> bool {
    if a == b {
        return true;
    }
    match (fs::canonicalize(a), fs::canonicalize(b)) {
        (Ok(ca), Ok(cb)) => ca == cb,
        _ => false,
    }
}

#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StoreCodec {
    Raw = 0,
    Deflate = 1,
}

impl StoreCodec {
    fn from_u8(v: u8) -> Result<Self> {
        match v {
            0 => Ok(Self::Raw),
            1 => Ok(Self::Deflate),
            other => bail!("unsupported .glst codec id {other}"),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StoreOptions {
    pub batch_size: usize,
    pub compression_level: u8,
    pub include_raw_headers: bool,
    pub external_index: bool,
}

impl Default for StoreOptions {
    fn default() -> Self {
        Self {
            batch_size: DEFAULT_STORE_BATCH_SIZE,
            compression_level: DEFAULT_STORE_COMPRESSION_LEVEL,
            include_raw_headers: true,
            external_index: false,
        }
    }
}

impl StoreOptions {
    pub fn validate(&self) -> Result<()> {
        if self.batch_size == 0 {
            bail!("store batch_size must be >= 1");
        }
        if self.compression_level > 9 {
            bail!(
                "invalid store compression level {} (expected 0..=9)",
                self.compression_level
            );
        }
        Ok(())
    }

    fn codec(&self) -> StoreCodec {
        if self.compression_level == 0 {
            StoreCodec::Raw
        } else {
            StoreCodec::Deflate
        }
    }

    fn flags(&self) -> u8 {
        let mut flags = 0u8;
        if self.include_raw_headers {
            flags |= FLAG_HAS_RAW_HEADERS;
        }
        if self.external_index {
            flags |= FLAG_EXTERNAL_INDEX;
        }
        flags
    }
}

#[derive(Debug, Clone)]
pub struct StoreSampleInput {
    pub sample_name: String,
    pub provenance: SampleCallerProvenance,
    pub raw_header_lines: Option<Vec<String>>,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StoreWriteStats {
    pub batches_written: usize,
    pub tiles_written: usize,
    pub bytes_written: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TileIndexEntry {
    pub contig_id: u16,
    pub tile_id: u32,
    pub file_offset: u64,
    pub compressed_len: u32,
}

#[derive(Debug, Clone)]
pub struct BatchDirEntry {
    pub batch_id: u32,
    pub sample_offset: u32,
    pub num_samples: u32,
    pub codec: StoreCodec,
    pub flags: u8,
    pub header_offset: u64,
    pub header_comp_len: u32,
    pub header_raw_len: u32,
    pub header_crc32: u32,
    pub active_bitmap: Vec<u8>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SingleFileTileEntry {
    pub batch_id: u32,
    pub contig_id: u16,
    pub tile_id: u32,
    pub file_offset: u64,
    pub compressed_len: u32,
}

struct MasterDirectory {
    contigs: Vec<ContigInfo>,
    batches: Vec<BatchDirEntry>,
    tiles: Vec<SingleFileTileEntry>,
}

// ---------------------------------------------------------------------------
// Low-level varint / byte serialization helpers
// ---------------------------------------------------------------------------

#[inline(always)]
fn push_uleb128(out: &mut Vec<u8>, mut val: u64) {
    while val >= 0x80 {
        out.push(((val as u8) & 0x7F) | 0x80);
        val >>= 7;
    }
    out.push(val as u8);
}

#[inline(always)]
fn push_sleb128(out: &mut Vec<u8>, val: i64) {
    let zz = ((val << 1) ^ (val >> 63)) as u64;
    push_uleb128(out, zz);
}

#[inline(always)]
fn read_uleb128(buf: &[u8], pos: &mut usize) -> Result<u64> {
    let mut result = 0u64;
    let mut shift = 0u32;
    loop {
        if *pos >= buf.len() {
            bail!("unexpected EOF reading ULEB128");
        }
        let b = buf[*pos];
        *pos += 1;
        if shift >= 64 || (shift == 63 && b > 1) {
            bail!("ULEB128 overflow");
        }
        result |= u64::from(b & 0x7F) << shift;
        if (b & 0x80) == 0 {
            return Ok(result);
        }
        shift += 7;
    }
}

#[inline(always)]
fn read_sleb128(buf: &[u8], pos: &mut usize) -> Result<i64> {
    let zz = read_uleb128(buf, pos)?;
    Ok(((zz >> 1) as i64) ^ (-((zz & 1) as i64)))
}

#[inline(always)]
fn skip_uleb128(buf: &[u8], pos: &mut usize) -> Result<()> {
    let len = buf.len();
    let mut p = *pos;
    for _ in 0..10 {
        if p >= len {
            bail!("unexpected EOF skipping ULEB128");
        }
        let b = buf[p];
        p += 1;
        if (b & 0x80) == 0 {
            *pos = p;
            return Ok(());
        }
    }
    bail!("ULEB128 overflow while skipping");
}

#[inline(always)]
fn read_u16_le(buf: &[u8], pos: &mut usize) -> Result<u16> {
    if *pos + 2 > buf.len() {
        bail!("unexpected EOF reading u16");
    }
    let v = u16::from_le_bytes(buf[*pos..*pos + 2].try_into().unwrap());
    *pos += 2;
    Ok(v)
}

#[inline(always)]
fn read_u32_le(buf: &[u8], pos: &mut usize) -> Result<u32> {
    if *pos + 4 > buf.len() {
        bail!("unexpected EOF reading u32");
    }
    let v = u32::from_le_bytes(buf[*pos..*pos + 4].try_into().unwrap());
    *pos += 4;
    Ok(v)
}

#[inline(always)]
fn read_u64_le(buf: &[u8], pos: &mut usize) -> Result<u64> {
    if *pos + 8 > buf.len() {
        bail!("unexpected EOF reading u64");
    }
    let v = u64::from_le_bytes(buf[*pos..*pos + 8].try_into().unwrap());
    *pos += 8;
    Ok(v)
}

#[inline(always)]
fn read_bytes<'a>(buf: &'a [u8], pos: &mut usize, len: usize) -> Result<&'a [u8]> {
    if *pos + len > buf.len() {
        bail!("unexpected EOF reading {len} bytes");
    }
    let slice = &buf[*pos..*pos + len];
    *pos += len;
    Ok(slice)
}

#[inline(always)]
fn encode_gt_allele(a: GenotypeAllele) -> u64 {
    if a == GenotypeAllele::MISSING {
        0
    } else if a == GenotypeAllele::NONE {
        1
    } else {
        u64::from(a.0) + 2
    }
}

#[inline(always)]
fn decode_gt_allele(v: u64) -> Result<GenotypeAllele> {
    match v {
        0 => Ok(GenotypeAllele::MISSING),
        1 => Ok(GenotypeAllele::NONE),
        n => {
            let idx = n - 2;
            if idx >= u64::from(GenotypeAllele::NONE.0) {
                bail!("invalid genotype allele index {idx}");
            }
            Ok(GenotypeAllele::allele(idx as u16))
        }
    }
}

// ---------------------------------------------------------------------------
// sirocco DEFLATE compression / decompression helpers
// ---------------------------------------------------------------------------

thread_local! {
    static STORE_DEFLATE_ENCODER: RefCell<Option<sirocco::deflate::Encoder>> =
        const { RefCell::new(None) };
    static STORE_INFLATE_DECODER: RefCell<Box<sirocco::inflate::Decoder>> =
        RefCell::new(Box::new(sirocco::inflate::Decoder::new(
            sirocco::Format::Deflate,
        )));
}

fn compress_payload(data: &[u8], codec: StoreCodec, level: u8) -> Result<Vec<u8>> {
    if data.is_empty() || codec == StoreCodec::Raw {
        return Ok(data.to_vec());
    }
    let lvl = sirocco::deflate::Level::new(level.clamp(1, 9));
    let bound = sirocco::deflate::compress_bound(sirocco::Format::Deflate, data.len()).max(64);
    let mut out = vec![0u8; bound];
    let written = STORE_DEFLATE_ENCODER.with(|cell| -> Result<usize> {
        let mut slot = cell.borrow_mut();
        let mut enc = match slot.take() {
            Some(existing) if existing.level() == lvl => existing,
            Some(existing) => sirocco::deflate::Encoder::with_tables(
                sirocco::Format::Deflate,
                lvl,
                existing.into_tables(),
            ),
            None => sirocco::deflate::Encoder::new(sirocco::Format::Deflate, lvl),
        };
        let progress = enc.compress(data, &mut out, sirocco::deflate::Flush::Finish);
        let done = progress.done;
        let full = progress.full;
        let len = progress.output.len();
        if !done || full {
            enc.reset();
            *slot = Some(enc);
            bail!(
                "sirocco store deflate failed (done={done}, full={full}, raw_len={})",
                data.len()
            );
        }
        *slot = Some(enc);
        Ok(len)
    })?;
    out.truncate(written);
    Ok(out)
}

fn decompress_payload(data: &[u8], raw_len: usize, codec: StoreCodec) -> Result<Vec<u8>> {
    if raw_len == 0 {
        return Ok(Vec::new());
    }
    if codec == StoreCodec::Raw {
        if data.len() != raw_len {
            bail!(
                "raw payload length mismatch: expected {raw_len}, got {}",
                data.len()
            );
        }
        return Ok(data.to_vec());
    }
    let mut out = vec![0u8; raw_len];
    STORE_INFLATE_DECODER.with(|cell| -> Result<()> {
        let mut dec = cell.borrow_mut();
        let progress = match dec.decompress(data, &mut out, true) {
            Ok(p) => p,
            Err(e) => {
                dec.reset();
                bail!("sirocco store inflate failed: {e}");
            }
        };
        if !progress.done || progress.consumed != data.len() || progress.output.len() != raw_len {
            let done = progress.done;
            let consumed = progress.consumed;
            let produced = progress.output.len();
            dec.reset();
            bail!(
                "sirocco store inflate mismatch (done={done}, consumed={consumed}/{}, output={produced}/{raw_len})",
                data.len()
            );
        }
        Ok(())
    })?;
    Ok(out)
}

#[inline]
fn pread_exact(file: &File, offset: u64, buf: &mut [u8]) -> Result<()> {
    crate::index::pread_exact(file, offset, buf)
        .with_context(|| format!("pread failed at offset {offset} ({} bytes)", buf.len()))
}

// ---------------------------------------------------------------------------
// Note: global preamble and master directory handle cohort/wave indexing
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Batch header serialization (with deduplicated provenance & raw VCF headers)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct RawHeaderStore {
    templates: Vec<Vec<String>>,
    sample_refs: Vec<Option<(u32, Option<String>)>>,
}

#[derive(Debug, Clone)]
struct BatchHeaderData {
    contigs: Vec<ContigInfo>,
    provenance_profiles: Vec<SampleCallerProvenance>,
    sample_names: Vec<String>,
    sample_prov_ids: Vec<u32>,
    raw_headers: Option<RawHeaderStore>,
}

fn split_raw_header(lines: &[String]) -> (Vec<String>, Option<String>) {
    if let Some(last) = lines.last()
        && last.starts_with("#CHROM\t")
    {
        return (lines[..lines.len() - 1].to_vec(), Some(last.clone()));
    }
    (lines.to_vec(), None)
}

fn encode_batch_header(
    contigs: &[ContigInfo],
    samples: &[StoreSampleInput],
    include_raw_headers: bool,
) -> Vec<u8> {
    let mut out = Vec::with_capacity(8192);
    out.extend_from_slice(&(contigs.len() as u32).to_le_bytes());
    for c in contigs {
        out.extend_from_slice(&c.id.to_le_bytes());
        match c.length {
            Some(len) => {
                out.push(1);
                out.extend_from_slice(&len.to_le_bytes());
            }
            None => {
                out.push(0);
                out.extend_from_slice(&0u32.to_le_bytes());
            }
        }
        let nb = c.name.as_bytes();
        out.extend_from_slice(&(nb.len() as u16).to_le_bytes());
        out.extend_from_slice(nb);
    }

    let mut prov_map: HashMap<Vec<(String, String)>, u32> = HashMap::new();
    let mut prov_profiles: Vec<&SampleCallerProvenance> = Vec::new();
    let mut sample_prov_ids: Vec<u32> = Vec::with_capacity(samples.len());
    for s in samples {
        let id = if let Some(&existing) = prov_map.get(&s.provenance.entries) {
            existing
        } else {
            let id = prov_profiles.len() as u32;
            prov_map.insert(s.provenance.entries.clone(), id);
            prov_profiles.push(&s.provenance);
            id
        };
        sample_prov_ids.push(id);
    }

    out.extend_from_slice(&(prov_profiles.len() as u32).to_le_bytes());
    for p in &prov_profiles {
        out.extend_from_slice(&(p.entries.len() as u16).to_le_bytes());
        for (k, v) in &p.entries {
            let kb = k.as_bytes();
            let vb = v.as_bytes();
            out.extend_from_slice(&(kb.len() as u16).to_le_bytes());
            out.extend_from_slice(kb);
            out.extend_from_slice(&(vb.len() as u16).to_le_bytes());
            out.extend_from_slice(vb);
        }
    }

    out.extend_from_slice(&(samples.len() as u32).to_le_bytes());
    for (idx, s) in samples.iter().enumerate() {
        let nb = s.sample_name.as_bytes();
        out.extend_from_slice(&(nb.len() as u16).to_le_bytes());
        out.extend_from_slice(nb);
        out.extend_from_slice(&sample_prov_ids[idx].to_le_bytes());
    }

    if include_raw_headers {
        let mut template_map: HashMap<Vec<String>, u32> = HashMap::new();
        let mut templates: Vec<Vec<String>> = Vec::new();
        let mut sample_raw_refs: Vec<(bool, u32, Option<String>)> =
            Vec::with_capacity(samples.len());

        for s in samples {
            if let Some(lines) = &s.raw_header_lines {
                let (prefix, chrom_line) = split_raw_header(lines);
                let tid = if let Some(&existing) = template_map.get(&prefix) {
                    existing
                } else {
                    let id = templates.len() as u32;
                    template_map.insert(prefix.clone(), id);
                    templates.push(prefix);
                    id
                };
                sample_raw_refs.push((true, tid, chrom_line));
            } else {
                sample_raw_refs.push((false, 0, None));
            }
        }

        out.extend_from_slice(&(templates.len() as u32).to_le_bytes());
        for tmpl in &templates {
            out.extend_from_slice(&(tmpl.len() as u32).to_le_bytes());
            for line in tmpl {
                let lb = line.as_bytes();
                out.extend_from_slice(&(lb.len() as u32).to_le_bytes());
                out.extend_from_slice(lb);
            }
        }
        for (has_raw, tid, chrom_line) in sample_raw_refs {
            if !has_raw {
                out.push(0);
            } else {
                out.push(1);
                out.extend_from_slice(&tid.to_le_bytes());
                match chrom_line {
                    Some(cl) => {
                        out.push(1);
                        let cb = cl.as_bytes();
                        out.extend_from_slice(&(cb.len() as u32).to_le_bytes());
                        out.extend_from_slice(cb);
                    }
                    None => out.push(0),
                }
            }
        }
    }

    out
}

fn decode_batch_header(bytes: &[u8], has_raw_headers: bool) -> Result<BatchHeaderData> {
    let mut pos = 0usize;
    let num_contigs = read_u32_le(bytes, &mut pos)? as usize;
    let mut contigs = Vec::with_capacity(num_contigs);
    for _ in 0..num_contigs {
        let id = read_u16_le(bytes, &mut pos)?;
        let has_len = read_bytes(bytes, &mut pos, 1)?[0];
        let len_val = read_u32_le(bytes, &mut pos)?;
        let name_len = read_u16_le(bytes, &mut pos)? as usize;
        let name = std::str::from_utf8(read_bytes(bytes, &mut pos, name_len)?)?.to_string();
        contigs.push(ContigInfo {
            id,
            name,
            length: if has_len != 0 { Some(len_val) } else { None },
        });
    }

    let num_profiles = read_u32_le(bytes, &mut pos)? as usize;
    let mut provenance_profiles = Vec::with_capacity(num_profiles);
    for _ in 0..num_profiles {
        let n_entries = read_u16_le(bytes, &mut pos)? as usize;
        let mut prov = SampleCallerProvenance::default();
        for _ in 0..n_entries {
            let kl = read_u16_le(bytes, &mut pos)? as usize;
            let k = std::str::from_utf8(read_bytes(bytes, &mut pos, kl)?)?.to_string();
            let vl = read_u16_le(bytes, &mut pos)? as usize;
            let v = std::str::from_utf8(read_bytes(bytes, &mut pos, vl)?)?.to_string();
            prov.insert(k, v);
        }
        provenance_profiles.push(prov);
    }

    let num_samples = read_u32_le(bytes, &mut pos)? as usize;
    let mut sample_names = Vec::with_capacity(num_samples);
    let mut sample_prov_ids = Vec::with_capacity(num_samples);
    for _ in 0..num_samples {
        let nl = read_u16_le(bytes, &mut pos)? as usize;
        let name = std::str::from_utf8(read_bytes(bytes, &mut pos, nl)?)?.to_string();
        let prov_id = read_u32_le(bytes, &mut pos)?;
        sample_names.push(name);
        sample_prov_ids.push(prov_id);
    }

    let raw_headers = if has_raw_headers {
        let num_templates = read_u32_le(bytes, &mut pos)? as usize;
        let mut templates = Vec::with_capacity(num_templates);
        for _ in 0..num_templates {
            let line_count = read_u32_le(bytes, &mut pos)? as usize;
            let mut lines = Vec::with_capacity(line_count);
            for _ in 0..line_count {
                let ll = read_u32_le(bytes, &mut pos)? as usize;
                let line = std::str::from_utf8(read_bytes(bytes, &mut pos, ll)?)?.to_string();
                lines.push(line);
            }
            templates.push(lines);
        }

        let mut sample_refs = Vec::with_capacity(num_samples);
        let mut any_raw = false;
        for _ in 0..num_samples {
            let flag = read_bytes(bytes, &mut pos, 1)?[0];
            if flag == 0 {
                sample_refs.push(None);
            } else {
                any_raw = true;
                let tid = read_u32_le(bytes, &mut pos)?;
                if (tid as usize) >= templates.len() {
                    bail!("invalid raw header template id {tid}");
                }
                let has_chrom = read_bytes(bytes, &mut pos, 1)?[0];
                let chrom_line = if has_chrom != 0 {
                    let cl = read_u32_le(bytes, &mut pos)? as usize;
                    Some(std::str::from_utf8(read_bytes(bytes, &mut pos, cl)?)?.to_string())
                } else {
                    None
                };
                sample_refs.push(Some((tid, chrom_line)));
            }
        }
        if any_raw {
            Some(RawHeaderStore {
                templates,
                sample_refs,
            })
        } else {
            None
        }
    } else {
        None
    };

    Ok(BatchHeaderData {
        contigs,
        provenance_profiles,
        sample_names,
        sample_prov_ids,
        raw_headers,
    })
}

// ---------------------------------------------------------------------------
// Tile encoding & decoding
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct DictKeyRef<'a> {
    pos: u32,
    ref_allele: &'a [u8],
    alt_alleles: AltIter<'a>,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct DictKey {
    pos: u32,
    ref_allele: AlleleBytes,
    alt_alleles: CompactSlice<AlleleBytes, 1>,
}

struct EncodedTileBlob {
    contig_id: u16,
    tile_id: u32,
    bytes: Vec<u8>,
}

fn encode_tile_blob(
    contig_id: u16,
    tile_id: u32,
    tile_start: u32,
    samples_slice: &[&PackedWindowBuffer],
    codec: StoreCodec,
    level: u8,
) -> Result<Option<EncodedTileBlob>> {
    if samples_slice.iter().all(|b| b.is_empty()) {
        return Ok(None);
    }

    let mut meta_raw = Vec::with_capacity(samples_slice.len() * 3);
    let mut total_rb = 0usize;
    let mut total_var = 0usize;
    for buf in samples_slice {
        push_uleb128(&mut meta_raw, buf.ref_blocks.len() as u64);
        push_uleb128(&mut meta_raw, buf.variants.len() as u64);
        total_rb += buf.ref_blocks.len();
        total_var += buf.variants.len();
    }

    // Stream 1: RefBlock coordinates (gaps then lens)
    let mut gaps_buf = Vec::with_capacity(total_rb);
    let mut lens_buf = Vec::with_capacity(total_rb);
    // Stream 2: RefBlock values (sub-columnar)
    let mut min_dp_buf = Vec::with_capacity(total_rb);
    let mut dp_diff_buf = Vec::with_capacity(total_rb);
    let mut gq_buf = Vec::with_capacity(total_rb);
    let mut pl01_res_buf = Vec::with_capacity(total_rb);
    let mut pl11_buf = Vec::with_capacity(total_rb * 2);
    let mut flags_buf = Vec::with_capacity(total_rb);
    let mut filter_buf = Vec::with_capacity(total_rb);
    let mut pl00_exc: Vec<(usize, u16)> = Vec::new();
    let mut ps_vals: Vec<u32> = Vec::new();

    let mut global_rb_idx = 0usize;
    for buf in samples_slice {
        let mut prev_end = i64::from(tile_start) - 1;
        for rb in &buf.ref_blocks {
            let gap = i64::from(rb.start) - (prev_end + 1);
            push_sleb128(&mut gaps_buf, gap);
            let span_minus_one = rb.end.saturating_sub(rb.start);
            push_uleb128(&mut lens_buf, u64::from(span_minus_one));
            prev_end = i64::from(rb.end);

            push_uleb128(&mut min_dp_buf, u64::from(rb.min_dp));
            push_sleb128(&mut dp_diff_buf, i64::from(rb.dp) - i64::from(rb.min_dp));
            gq_buf.push(rb.gq);
            push_sleb128(&mut pl01_res_buf, i64::from(rb.pl_01) - i64::from(rb.gq));
            push_uleb128(&mut pl11_buf, u64::from(rb.pl_11));
            flags_buf.push(rb.flags);
            filter_buf.push(rb.filter);
            if rb.pl_00 != 0 {
                pl00_exc.push((global_rb_idx, rb.pl_00));
            }
            if (rb.flags & REF_FLAG_HAS_PS) != 0 {
                ps_vals.push(rb.ps);
            }
            global_rb_idx += 1;
        }
    }

    let mut rb_coord_raw = Vec::with_capacity(gaps_buf.len() + lens_buf.len() + 8);
    if total_rb > 0 {
        push_uleb128(&mut rb_coord_raw, gaps_buf.len() as u64);
        rb_coord_raw.extend_from_slice(&gaps_buf);
        rb_coord_raw.extend_from_slice(&lens_buf);
    }

    let mut rb_val_raw = Vec::with_capacity(
        min_dp_buf.len()
            + dp_diff_buf.len()
            + gq_buf.len()
            + pl01_res_buf.len()
            + pl11_buf.len()
            + flags_buf.len()
            + filter_buf.len()
            + pl00_exc.len() * 4
            + ps_vals.len() * 4
            + 16,
    );
    if total_rb > 0 {
        rb_val_raw.extend_from_slice(&min_dp_buf);
        rb_val_raw.extend_from_slice(&dp_diff_buf);
        rb_val_raw.extend_from_slice(&gq_buf);
        rb_val_raw.extend_from_slice(&pl01_res_buf);
        rb_val_raw.extend_from_slice(&pl11_buf);
        rb_val_raw.extend_from_slice(&flags_buf);
        rb_val_raw.extend_from_slice(&filter_buf);
        push_uleb128(&mut rb_val_raw, pl00_exc.len() as u64);
        let mut prev_exc = 0usize;
        for (idx, val) in pl00_exc {
            push_uleb128(&mut rb_val_raw, (idx - prev_exc) as u64);
            push_uleb128(&mut rb_val_raw, u64::from(val));
            prev_exc = idx;
        }
        for ps in ps_vals {
            rb_val_raw.extend_from_slice(&ps.to_le_bytes());
        }
    }

    // Stream 3: VariantRecords with per-tile allele dictionary
    let mut var_raw = Vec::with_capacity(total_var * 24 + 16);
    if total_var > 0 {
        let mut dict_keys: Vec<DictKeyRef<'_>> = Vec::with_capacity(total_var.min(4096));
        for buf in samples_slice {
            for v in &buf.variants {
                dict_keys.push(DictKeyRef {
                    pos: v.pos,
                    ref_allele: v.ref_bytes(),
                    alt_alleles: v.iter_alts(),
                });
            }
        }
        dict_keys.sort_unstable();
        dict_keys.dedup();

        let mut key_to_id: HashMap<DictKeyRef<'_>, u32> = HashMap::with_capacity(dict_keys.len());
        for (idx, &k) in dict_keys.iter().enumerate() {
            key_to_id.insert(k, idx as u32);
        }

        push_uleb128(&mut var_raw, dict_keys.len() as u64);
        let mut prev_pos = 0u32;
        for (idx, dk) in dict_keys.iter().enumerate() {
            if idx == 0 {
                push_sleb128(&mut var_raw, i64::from(dk.pos) - i64::from(tile_start));
            } else {
                push_uleb128(&mut var_raw, u64::from(dk.pos - prev_pos));
            }
            prev_pos = dk.pos;
            push_uleb128(&mut var_raw, dk.ref_allele.len() as u64);
            var_raw.extend_from_slice(dk.ref_allele);
            push_uleb128(&mut var_raw, dk.alt_alleles.len() as u64);
            for alt in dk.alt_alleles {
                push_uleb128(&mut var_raw, alt.len() as u64);
                var_raw.extend_from_slice(alt);
            }
        }

        for buf in samples_slice {
            for v in &buf.variants {
                let lookup = DictKeyRef {
                    pos: v.pos,
                    ref_allele: v.ref_bytes(),
                    alt_alleles: v.iter_alts(),
                };
                let dict_id = *key_to_id.get(&lookup).unwrap();
                push_uleb128(&mut var_raw, u64::from(dict_id));
                var_raw.extend_from_slice(&v.qual.to_bits().to_le_bytes());

                let mut meta = (v.filter as u8) & 0x07;
                if v.phased() {
                    meta |= 1 << 3;
                }
                if v.min_dp().is_some() {
                    meta |= 1 << 4;
                }
                if v.ps().is_some() {
                    meta |= 1 << 5;
                }
                if v.gt[1] == GenotypeAllele::NONE {
                    meta |= 1 << 6;
                }
                var_raw.push(meta);

                push_uleb128(&mut var_raw, encode_gt_allele(v.gt[0]));
                if (meta & (1 << 6)) == 0 {
                    push_uleb128(&mut var_raw, encode_gt_allele(v.gt[1]));
                }
                var_raw.push(v.gq);
                push_uleb128(&mut var_raw, u64::from(v.dp));
                if let Some(mdp) = v.min_dp() {
                    push_uleb128(&mut var_raw, u64::from(mdp));
                }
                if let Some(ps) = v.ps() {
                    var_raw.extend_from_slice(&ps.to_le_bytes());
                }
                push_uleb128(&mut var_raw, v.ad().len() as u64);
                for &ad in v.ad() {
                    push_uleb128(&mut var_raw, u64::from(ad));
                }
                push_uleb128(&mut var_raw, v.vaf().len() as u64);
                for &vaf in v.vaf() {
                    var_raw.extend_from_slice(&vaf.to_bits().to_le_bytes());
                }
                push_uleb128(&mut var_raw, v.pl().len() as u64);
                for &pl in v.pl() {
                    push_uleb128(&mut var_raw, u64::from(pl));
                }
            }
        }
    }

    let meta_comp = compress_payload(&meta_raw, codec, level)?;
    let rb_coord_comp = compress_payload(&rb_coord_raw, codec, level)?;
    let rb_val_comp = compress_payload(&rb_val_raw, codec, level)?;
    let var_comp = compress_payload(&var_raw, codec, level)?;

    let mut crc = crc32fast::Hasher::new();
    crc.update(&meta_comp);
    crc.update(&rb_coord_comp);
    crc.update(&rb_val_comp);
    crc.update(&var_comp);
    let tile_crc32 = crc.finalize();

    let payload_len = meta_comp.len() + rb_coord_comp.len() + rb_val_comp.len() + var_comp.len();
    let mut bytes = Vec::with_capacity(TILE_PREFIX_SIZE + payload_len);
    bytes.extend_from_slice(&contig_id.to_le_bytes());
    bytes.extend_from_slice(&0u16.to_le_bytes());
    bytes.extend_from_slice(&tile_id.to_le_bytes());
    bytes.extend_from_slice(&(meta_comp.len() as u32).to_le_bytes());
    bytes.extend_from_slice(&(meta_raw.len() as u32).to_le_bytes());
    bytes.extend_from_slice(&(rb_coord_comp.len() as u32).to_le_bytes());
    bytes.extend_from_slice(&(rb_coord_raw.len() as u32).to_le_bytes());
    bytes.extend_from_slice(&(rb_val_comp.len() as u32).to_le_bytes());
    bytes.extend_from_slice(&(rb_val_raw.len() as u32).to_le_bytes());
    bytes.extend_from_slice(&(var_comp.len() as u32).to_le_bytes());
    bytes.extend_from_slice(&(var_raw.len() as u32).to_le_bytes());
    bytes.extend_from_slice(&tile_crc32.to_le_bytes());
    bytes.extend_from_slice(&meta_comp);
    bytes.extend_from_slice(&rb_coord_comp);
    bytes.extend_from_slice(&rb_val_comp);
    bytes.extend_from_slice(&var_comp);

    Ok(Some(EncodedTileBlob {
        contig_id,
        tile_id,
        bytes,
    }))
}

struct RefBlockValCursors<'a> {
    rb_val_raw: &'a [u8],
    ps_bytes: &'a [u8],
    pl00_map: &'a [(usize, u16)],
    gq_start: usize,
    flags_start: usize,
    filter_start: usize,
    p_mindp: usize,
    p_dpdiff: usize,
    p_pl01res: usize,
    p_pl11: usize,
    ps_cursor: usize,
    exc_cursor: usize,
}

impl<'a> RefBlockValCursors<'a> {
    #[inline(always)]
    fn decode_at(&mut self, g: usize, start: u32, end: u32) -> Result<RefBlock> {
        let min_dp = read_uleb128(self.rb_val_raw, &mut self.p_mindp)? as u16;
        let dp_diff = read_sleb128(self.rb_val_raw, &mut self.p_dpdiff)?;
        let dp = (i64::from(min_dp) + dp_diff) as u16;
        let gq = self.rb_val_raw[self.gq_start + g];
        let pl01_res = read_sleb128(self.rb_val_raw, &mut self.p_pl01res)?;
        let pl_01 = (i64::from(gq) + pl01_res) as u16;
        let pl_11 = read_uleb128(self.rb_val_raw, &mut self.p_pl11)? as u16;
        let flags = self.rb_val_raw[self.flags_start + g];
        let filter = self.rb_val_raw[self.filter_start + g];
        while self.exc_cursor < self.pl00_map.len() && self.pl00_map[self.exc_cursor].0 < g {
            self.exc_cursor += 1;
        }
        let pl_00 =
            if self.exc_cursor < self.pl00_map.len() && self.pl00_map[self.exc_cursor].0 == g {
                let val = self.pl00_map[self.exc_cursor].1;
                self.exc_cursor += 1;
                val
            } else {
                0
            };
        let ps = if (flags & REF_FLAG_HAS_PS) != 0 {
            read_u32_le(self.ps_bytes, &mut self.ps_cursor)?
        } else {
            0
        };
        Ok(RefBlock {
            start,
            end,
            ps,
            dp,
            min_dp,
            pl_00,
            pl_01,
            pl_11,
            gq,
            flags,
            filter,
            reserved: [0; 3],
        })
    }

    #[inline(always)]
    fn skip_at(&mut self, g: usize) -> Result<()> {
        let flags = self.rb_val_raw[self.flags_start + g];
        skip_uleb128(self.rb_val_raw, &mut self.p_mindp)?;
        skip_uleb128(self.rb_val_raw, &mut self.p_dpdiff)?;
        skip_uleb128(self.rb_val_raw, &mut self.p_pl01res)?;
        skip_uleb128(self.rb_val_raw, &mut self.p_pl11)?;
        if (flags & REF_FLAG_HAS_PS) != 0 {
            self.ps_cursor += 4;
        }
        Ok(())
    }
}

fn decode_tile_blob(
    blob: &[u8],
    num_samples: usize,
    tile_start: u32,
    codec: StoreCodec,
    filter_intervals: Option<&[TargetInterval]>,
    selected_samples: Option<&[bool]>,
) -> Result<Vec<PackedWindowBuffer>> {
    if let Some(mask) = selected_samples
        && mask.len() != num_samples
    {
        bail!(
            "decode_tile_blob sample mask length {} != batch num_samples {num_samples}",
            mask.len()
        );
    }
    if blob.len() < TILE_PREFIX_SIZE {
        bail!("corrupt .glst tile: truncated prefix ({} bytes)", blob.len());
    }
    let meta_comp_len = u32::from_le_bytes(blob[8..12].try_into().unwrap()) as usize;
    let meta_raw_len = u32::from_le_bytes(blob[12..16].try_into().unwrap()) as usize;
    let rb_coord_comp_len = u32::from_le_bytes(blob[16..20].try_into().unwrap()) as usize;
    let rb_coord_raw_len = u32::from_le_bytes(blob[20..24].try_into().unwrap()) as usize;
    let rb_val_comp_len = u32::from_le_bytes(blob[24..28].try_into().unwrap()) as usize;
    let rb_val_raw_len = u32::from_le_bytes(blob[28..32].try_into().unwrap()) as usize;
    let var_comp_len = u32::from_le_bytes(blob[32..36].try_into().unwrap()) as usize;
    let var_raw_len = u32::from_le_bytes(blob[36..40].try_into().unwrap()) as usize;
    let expected_crc = u32::from_le_bytes(blob[40..44].try_into().unwrap());

    let expected_total =
        TILE_PREFIX_SIZE + meta_comp_len + rb_coord_comp_len + rb_val_comp_len + var_comp_len;
    if blob.len() != expected_total {
        bail!(
            "corrupt .glst tile: expected {expected_total} bytes, got {}",
            blob.len()
        );
    }

    let payload = &blob[TILE_PREFIX_SIZE..];
    if crc32fast::hash(payload) != expected_crc {
        bail!("corrupt .glst tile: CRC32 mismatch");
    }

    let mut off = 0usize;
    let meta_comp = &payload[off..off + meta_comp_len];
    off += meta_comp_len;
    let rb_coord_comp = &payload[off..off + rb_coord_comp_len];
    off += rb_coord_comp_len;
    let rb_val_comp = &payload[off..off + rb_val_comp_len];
    off += rb_val_comp_len;
    let var_comp = &payload[off..off + var_comp_len];

    let meta_raw = decompress_payload(meta_comp, meta_raw_len, codec)?;
    let mut m_pos = 0usize;
    let mut rb_counts = Vec::with_capacity(num_samples);
    let mut var_counts = Vec::with_capacity(num_samples);
    let mut total_rb = 0usize;
    let mut total_var = 0usize;
    let mut selected_rb_total = 0usize;
    let mut selected_var_total = 0usize;
    for s_idx in 0..num_samples {
        let rc = read_uleb128(&meta_raw, &mut m_pos)? as usize;
        let vc = read_uleb128(&meta_raw, &mut m_pos)? as usize;
        total_rb += rc;
        total_var += vc;
        if selected_samples.is_none_or(|m| m[s_idx]) {
            selected_rb_total += rc;
            selected_var_total += vc;
        }
        rb_counts.push(rc);
        var_counts.push(vc);
    }
    let last_selected_sample = match selected_samples {
        Some(mask) => mask.iter().rposition(|&keep| keep),
        None => num_samples.checked_sub(1),
    };

    let mut out = vec![PackedWindowBuffer::new(); num_samples];

    // Decode RefBlocks
    if total_rb > 0 && selected_rb_total > 0 {
        let rb_coord_raw = decompress_payload(rb_coord_comp, rb_coord_raw_len, codec)?;
        let rb_val_raw = decompress_payload(rb_val_comp, rb_val_raw_len, codec)?;

        let mut c_pos = 0usize;
        let gaps_byte_len = read_uleb128(&rb_coord_raw, &mut c_pos)? as usize;
        let gaps_slice = read_bytes(&rb_coord_raw, &mut c_pos, gaps_byte_len)?;
        let lens_slice = &rb_coord_raw[c_pos..];

        let mut g_pos = 0usize;
        let mut l_pos = 0usize;

        let use_sparse = filter_intervals.is_some() || selected_samples.is_some();
        let mut coords: Vec<(u32, u32)> = if use_sparse {
            Vec::new()
        } else {
            Vec::with_capacity(total_rb)
        };
        let mut wanted_indices: Vec<usize> = Vec::new();
        let mut wanted_coords: Vec<(u32, u32)> = Vec::new();
        let mut g_idx = 0usize;

        for (s_idx, &rc) in rb_counts.iter().enumerate() {
            if last_selected_sample.is_none_or(|last| s_idx > last) {
                break;
            }
            let sample_selected = selected_samples.is_none_or(|m| m[s_idx]);
            let mut prev_end = i64::from(tile_start) - 1;
            for _ in 0..rc {
                let gap = read_sleb128(gaps_slice, &mut g_pos)?;
                let span_m1 = read_uleb128(lens_slice, &mut l_pos)? as u32;
                let start = (prev_end + 1 + gap) as u32;
                let end = start.saturating_add(span_m1);
                prev_end = i64::from(end);
                if use_sparse {
                    if sample_selected
                        && filter_intervals
                            .is_none_or(|ivs| overlaps_sorted_intervals(ivs, start, end))
                    {
                        wanted_indices.push(g_idx);
                        wanted_coords.push((start, end));
                    }
                } else {
                    coords.push((start, end));
                }
                g_idx += 1;
            }
        }

        let decode_all_rb = !use_sparse;
        let wanted = wanted_indices;
        if decode_all_rb || !wanted.is_empty() {
            // Locate all sub-column starts inside rb_val_raw in one pass
            let mut v_pos = 0usize;
            let min_dp_start = v_pos;
            for _ in 0..total_rb {
                skip_uleb128(&rb_val_raw, &mut v_pos)?;
            }
            let dp_diff_start = v_pos;
            for _ in 0..total_rb {
                skip_uleb128(&rb_val_raw, &mut v_pos)?;
            }
            let gq_start = v_pos;
            v_pos += total_rb;
            if v_pos > rb_val_raw.len() {
                bail!("corrupt rb_val_raw: truncated gq array");
            }
            let pl01_res_start = v_pos;
            for _ in 0..total_rb {
                skip_uleb128(&rb_val_raw, &mut v_pos)?;
            }
            let pl11_start = v_pos;
            for _ in 0..total_rb {
                skip_uleb128(&rb_val_raw, &mut v_pos)?;
            }
            let flags_start = v_pos;
            let filter_start = flags_start + total_rb;
            v_pos = filter_start + total_rb;
            if v_pos > rb_val_raw.len() {
                bail!("corrupt rb_val_raw: truncated flags/filter arrays");
            }

            let exc_count = read_uleb128(&rb_val_raw, &mut v_pos)? as usize;
            let mut pl00_map: Vec<(usize, u16)> = Vec::with_capacity(exc_count);
            let mut prev_exc = 0usize;
            for _ in 0..exc_count {
                let delta = read_uleb128(&rb_val_raw, &mut v_pos)? as usize;
                let val = read_uleb128(&rb_val_raw, &mut v_pos)? as u16;
                let idx = prev_exc + delta;
                pl00_map.push((idx, val));
                prev_exc = idx;
            }
            let mut cursors = RefBlockValCursors {
                rb_val_raw: &rb_val_raw,
                ps_bytes: &rb_val_raw[v_pos..],
                pl00_map: &pl00_map,
                gq_start,
                flags_start,
                filter_start,
                p_mindp: min_dp_start,
                p_dpdiff: dp_diff_start,
                p_pl01res: pl01_res_start,
                p_pl11: pl11_start,
                ps_cursor: 0,
                exc_cursor: 0,
            };

            if decode_all_rb {
                let mut g = 0usize;
                for (s_idx, &rc) in rb_counts.iter().enumerate() {
                    let dst = &mut out[s_idx].ref_blocks;
                    dst.reserve(rc);
                    for _ in 0..rc {
                        let (start, end) = coords[g];
                        dst.push(cursors.decode_at(g, start, end)?);
                        g += 1;
                    }
                }
            } else {
                // Sparse filtered decode: skip unwanted indices without constructing RefBlocks
                let mut w_cursor = 0usize;
                let mut g = 0usize;
                for (s_idx, &rc) in rb_counts.iter().enumerate() {
                    if w_cursor >= wanted.len() {
                        break;
                    }
                    let sample_end = g + rc;
                    while g < sample_end {
                        if w_cursor < wanted.len() && wanted[w_cursor] == g {
                            let (start, end) = wanted_coords[w_cursor];
                            w_cursor += 1;
                            out[s_idx].ref_blocks.push(cursors.decode_at(g, start, end)?);
                        } else {
                            cursors.skip_at(g)?;
                        }
                        g += 1;
                    }
                }
            }
        }
    }

    // Decode VariantRecords
    if total_var > 0 && selected_var_total > 0 {
        let var_raw = decompress_payload(var_comp, var_raw_len, codec)?;
        let mut vp = 0usize;
        let dict_len = read_uleb128(&var_raw, &mut vp)? as usize;
        let mut dict: Vec<DictKey> = Vec::with_capacity(dict_len);
        let mut prev_pos = 0u32;
        for idx in 0..dict_len {
            let pos = if idx == 0 {
                let d = read_sleb128(&var_raw, &mut vp)?;
                (i64::from(tile_start) + d) as u32
            } else {
                let d = read_uleb128(&var_raw, &mut vp)? as u32;
                prev_pos.saturating_add(d)
            };
            prev_pos = pos;
            let ref_len = read_uleb128(&var_raw, &mut vp)? as usize;
            let ref_allele = AlleleBytes::from_slice(read_bytes(&var_raw, &mut vp, ref_len)?);
            let num_alts = read_uleb128(&var_raw, &mut vp)? as usize;
            let alt_alleles = CompactSlice::try_from_fn(num_alts, |_| {
                let alt_len = read_uleb128(&var_raw, &mut vp)? as usize;
                Ok::<AlleleBytes, anyhow::Error>(AlleleBytes::from_slice(read_bytes(
                    &var_raw, &mut vp, alt_len,
                )?))
            })?;
            dict.push(DictKey {
                pos,
                ref_allele,
                alt_alleles,
            });
        }

        let dict_wanted: Option<Vec<bool>> = filter_intervals.map(|ivs| {
            dict.iter()
                .map(|dk| {
                    let end = dk.pos + (dk.ref_allele.len() as u32).saturating_sub(1);
                    overlaps_sorted_intervals(ivs, dk.pos, end)
                })
                .collect()
        });
        if dict_wanted
            .as_ref()
            .is_some_and(|w| w.iter().all(|&keep| !keep))
        {
            return Ok(out);
        }

        for (s_idx, &vc) in var_counts.iter().enumerate() {
            if last_selected_sample.is_some_and(|last| s_idx > last) {
                break;
            }
            if vc == 0 {
                continue;
            }
            let sample_selected = selected_samples.is_none_or(|m| m[s_idx]);
            if sample_selected && dict_wanted.is_none() {
                out[s_idx].variants.reserve(vc);
            }
            for _ in 0..vc {
                let dict_id = read_uleb128(&var_raw, &mut vp)? as usize;
                let keep = sample_selected
                    && dict_wanted
                        .as_ref()
                        .is_none_or(|w| w.get(dict_id).copied().unwrap_or(false));
                if keep {
                    let qual = f32::from_bits(read_u32_le(&var_raw, &mut vp)?);
                    let meta = read_bytes(&var_raw, &mut vp, 1)?[0];
                    let gt0 = decode_gt_allele(read_uleb128(&var_raw, &mut vp)?)?;
                    let gt1 = if (meta & (1 << 6)) != 0 {
                        GenotypeAllele::NONE
                    } else {
                        decode_gt_allele(read_uleb128(&var_raw, &mut vp)?)?
                    };
                    let gq = read_bytes(&var_raw, &mut vp, 1)?[0];
                    let dp = read_uleb128(&var_raw, &mut vp)? as u16;
                    let min_dp = if (meta & (1 << 4)) != 0 {
                        Some(read_uleb128(&var_raw, &mut vp)? as u16)
                    } else {
                        None
                    };
                    let ps = if (meta & (1 << 5)) != 0 {
                        Some(read_u32_le(&var_raw, &mut vp)?)
                    } else {
                        None
                    };

                    let ad_len = read_uleb128(&var_raw, &mut vp)? as usize;
                    let mut ad_inline = [0u16; 3];
                    let ad_heap = if ad_len <= 3 {
                        for slot in &mut ad_inline[..ad_len] {
                            *slot = read_uleb128(&var_raw, &mut vp)? as u16;
                        }
                        None
                    } else {
                        Some(CompactSlice::<u16, 10>::try_from_fn(ad_len, |_| {
                            Ok::<u16, anyhow::Error>(read_uleb128(&var_raw, &mut vp)? as u16)
                        })?)
                    };
                    let vaf_len = read_uleb128(&var_raw, &mut vp)? as usize;
                    let mut vaf_inline = [0.0f32; 2];
                    let vaf_heap = if vaf_len <= 2 {
                        for slot in &mut vaf_inline[..vaf_len] {
                            *slot = f32::from_bits(read_u32_le(&var_raw, &mut vp)?);
                        }
                        None
                    } else {
                        Some(CompactSlice::<f32, 5>::try_from_fn(vaf_len, |_| {
                            Ok::<f32, anyhow::Error>(f32::from_bits(read_u32_le(&var_raw, &mut vp)?))
                        })?)
                    };
                    let pl_len = read_uleb128(&var_raw, &mut vp)? as usize;
                    let mut pl_inline = [0u16; 6];
                    let pl_heap = if pl_len <= 6 {
                        for slot in &mut pl_inline[..pl_len] {
                            *slot = read_uleb128(&var_raw, &mut vp)? as u16;
                        }
                        None
                    } else {
                        Some(CompactSlice::<u16, 15>::try_from_fn(pl_len, |_| {
                            Ok::<u16, anyhow::Error>(read_uleb128(&var_raw, &mut vp)? as u16)
                        })?)
                    };
                    let dk = dict
                        .get(dict_id)
                        .ok_or_else(|| anyhow!("invalid variant dict_id {dict_id}"))?;
                    let alt0_len = dk.alt_alleles.first().map_or(0, AlleleBytes::len);
                    let storage = if dk.alt_alleles.len() <= 1
                        && dk.ref_allele.len() + alt0_len <= INLINE_BASES_CAP
                        && ad_heap.is_none()
                        && vaf_heap.is_none()
                        && pl_heap.is_none()
                    {
                        let mut bases = [0u8; INLINE_BASES_CAP];
                        let rb = dk.ref_allele.as_slice();
                        bases[..rb.len()].copy_from_slice(rb);
                        let alt_len = if let Some(a0) = dk.alt_alleles.first() {
                            bases[rb.len()..rb.len() + a0.len()].copy_from_slice(a0.as_slice());
                            a0.len() as u8
                        } else {
                            INLINE_NO_ALT
                        };
                        VariantStorage::Inline {
                            vaf: vaf_inline,
                            pl: pl_inline,
                            ad: ad_inline,
                            bases,
                            ref_len: rb.len() as u8,
                            alt_len,
                            packed_lens: ((ad_len as u8) & 0x03)
                                | (((vaf_len as u8) & 0x03) << 2)
                                | (((pl_len as u8) & 0x07) << 4),
                        }
                    } else {
                        VariantStorage::Spill(Box::new(SpilledVariantPayload {
                            ref_allele: dk.ref_allele.clone(),
                            alt_alleles: CompactSlice::from_slice(dk.alt_alleles.as_slice()),
                            ad: ad_heap
                                .unwrap_or_else(|| CompactSlice::from_slice(&ad_inline[..ad_len])),
                            vaf: vaf_heap
                                .unwrap_or_else(|| CompactSlice::from_slice(&vaf_inline[..vaf_len])),
                            pl: pl_heap
                                .unwrap_or_else(|| CompactSlice::from_slice(&pl_inline[..pl_len])),
                        }))
                    };
                    out[s_idx].variants.push(VariantRecord::from_storage(
                        dk.pos,
                        qual,
                        FilterStatus::from_u8(meta & 0x07),
                        storage,
                        [gt0, gt1],
                        (meta & (1 << 3)) != 0,
                        gq,
                        dp,
                        min_dp,
                        ps,
                    ));
                } else {
                    if vp + 4 > var_raw.len() {
                        bail!("corrupt var_raw skipping qual");
                    }
                    vp += 4;
                    let meta = read_bytes(&var_raw, &mut vp, 1)?[0];
                    skip_uleb128(&var_raw, &mut vp)?; // gt0
                    if (meta & (1 << 6)) == 0 {
                        skip_uleb128(&var_raw, &mut vp)?; // gt1
                    }
                    if vp + 1 > var_raw.len() {
                        bail!("corrupt var_raw skipping gq");
                    }
                    vp += 1;
                    skip_uleb128(&var_raw, &mut vp)?; // dp
                    if (meta & (1 << 4)) != 0 {
                        skip_uleb128(&var_raw, &mut vp)?; // min_dp
                    }
                    if (meta & (1 << 5)) != 0 {
                        if vp + 4 > var_raw.len() {
                            bail!("corrupt var_raw skipping ps");
                        }
                        vp += 4;
                    }
                    let ad_len = read_uleb128(&var_raw, &mut vp)? as usize;
                    for _ in 0..ad_len {
                        skip_uleb128(&var_raw, &mut vp)?;
                    }
                    let vaf_len = read_uleb128(&var_raw, &mut vp)? as usize;
                    vp = vp.saturating_add(vaf_len * 4);
                    if vp > var_raw.len() {
                        bail!("corrupt var_raw skipping vaf array");
                    }
                    let pl_len = read_uleb128(&var_raw, &mut vp)? as usize;
                    for _ in 0..pl_len {
                        skip_uleb128(&var_raw, &mut vp)?;
                    }
                }
            }
        }
    }

    Ok(out)
}

// ---------------------------------------------------------------------------
// Master Directory encoding & decoding
// ---------------------------------------------------------------------------

fn encode_master_directory(dir: &MasterDirectory, codec: StoreCodec, level: u8) -> Result<Vec<u8>> {
    let mut raw = Vec::with_capacity(
        16 + dir.contigs.len() * 24 + dir.batches.len() * 48 + dir.tiles.len() * 22,
    );
    raw.extend_from_slice(&(dir.contigs.len() as u32).to_le_bytes());
    for c in &dir.contigs {
        raw.extend_from_slice(&c.id.to_le_bytes());
        match c.length {
            Some(len) => {
                raw.push(1);
                raw.extend_from_slice(&len.to_le_bytes());
            }
            None => {
                raw.push(0);
                raw.extend_from_slice(&0u32.to_le_bytes());
            }
        }
        let nb = c.name.as_bytes();
        raw.extend_from_slice(&(nb.len() as u16).to_le_bytes());
        raw.extend_from_slice(nb);
    }

    raw.extend_from_slice(&(dir.batches.len() as u32).to_le_bytes());
    for b in &dir.batches {
        raw.extend_from_slice(&b.batch_id.to_le_bytes());
        raw.extend_from_slice(&b.sample_offset.to_le_bytes());
        raw.extend_from_slice(&b.num_samples.to_le_bytes());
        raw.push(b.codec as u8);
        raw.push(b.flags);
        raw.extend_from_slice(&b.header_offset.to_le_bytes());
        raw.extend_from_slice(&b.header_comp_len.to_le_bytes());
        raw.extend_from_slice(&b.header_raw_len.to_le_bytes());
        raw.extend_from_slice(&b.header_crc32.to_le_bytes());
        raw.extend_from_slice(&(b.active_bitmap.len() as u32).to_le_bytes());
        raw.extend_from_slice(&b.active_bitmap);
    }

    raw.extend_from_slice(&(dir.tiles.len() as u32).to_le_bytes());
    for t in &dir.tiles {
        raw.extend_from_slice(&t.batch_id.to_le_bytes());
        raw.extend_from_slice(&t.contig_id.to_le_bytes());
        raw.extend_from_slice(&t.tile_id.to_le_bytes());
        raw.extend_from_slice(&t.file_offset.to_le_bytes());
        raw.extend_from_slice(&t.compressed_len.to_le_bytes());
    }

    let compressed = compress_payload(&raw, codec, level)?;
    let mut blob = Vec::with_capacity(5 + compressed.len());
    blob.push(codec as u8);
    blob.extend_from_slice(&(raw.len() as u32).to_le_bytes());
    blob.extend_from_slice(&compressed);
    Ok(blob)
}

fn decode_master_directory(blob: &[u8]) -> Result<MasterDirectory> {
    if blob.len() < 5 {
        bail!("corrupt .glst master directory: truncated envelope");
    }
    let codec = StoreCodec::from_u8(blob[0])?;
    let raw_len = u32::from_le_bytes(blob[1..5].try_into().unwrap()) as usize;
    let raw = decompress_payload(&blob[5..], raw_len, codec)?;
    let mut pos = 0usize;

    let num_contigs = read_u32_le(&raw, &mut pos)? as usize;
    let mut contigs = Vec::with_capacity(num_contigs);
    for _ in 0..num_contigs {
        let id = read_u16_le(&raw, &mut pos)?;
        let has_len = read_bytes(&raw, &mut pos, 1)?[0];
        let len_val = read_u32_le(&raw, &mut pos)?;
        let name_len = read_u16_le(&raw, &mut pos)? as usize;
        let name = std::str::from_utf8(read_bytes(&raw, &mut pos, name_len)?)?.to_string();
        contigs.push(ContigInfo {
            id,
            name,
            length: if has_len != 0 { Some(len_val) } else { None },
        });
    }

    let num_batches = read_u32_le(&raw, &mut pos)? as usize;
    let mut batches = Vec::with_capacity(num_batches);
    for _ in 0..num_batches {
        let batch_id = read_u32_le(&raw, &mut pos)?;
        let sample_offset = read_u32_le(&raw, &mut pos)?;
        let num_samples = read_u32_le(&raw, &mut pos)?;
        let b_codec = StoreCodec::from_u8(read_bytes(&raw, &mut pos, 1)?[0])?;
        let flags = read_bytes(&raw, &mut pos, 1)?[0];
        let header_offset = read_u64_le(&raw, &mut pos)?;
        let header_comp_len = read_u32_le(&raw, &mut pos)?;
        let header_raw_len = read_u32_le(&raw, &mut pos)?;
        let header_crc32 = read_u32_le(&raw, &mut pos)?;
        let bmp_len = read_u32_le(&raw, &mut pos)? as usize;
        let active_bitmap = read_bytes(&raw, &mut pos, bmp_len)?.to_vec();
        batches.push(BatchDirEntry {
            batch_id,
            sample_offset,
            num_samples,
            codec: b_codec,
            flags,
            header_offset,
            header_comp_len,
            header_raw_len,
            header_crc32,
            active_bitmap,
        });
    }

    let num_tiles = read_u32_le(&raw, &mut pos)? as usize;
    let mut tiles = Vec::with_capacity(num_tiles);
    for _ in 0..num_tiles {
        let batch_id = read_u32_le(&raw, &mut pos)?;
        let contig_id = read_u16_le(&raw, &mut pos)?;
        let tile_id = read_u32_le(&raw, &mut pos)?;
        let file_offset = read_u64_le(&raw, &mut pos)?;
        let compressed_len = read_u32_le(&raw, &mut pos)?;
        tiles.push(SingleFileTileEntry {
            batch_id,
            contig_id,
            tile_id,
            file_offset,
            compressed_len,
        });
    }

    if pos != raw.len() {
        bail!(
            "corrupt .glst master directory: trailing {} bytes after decode",
            raw.len() - pos
        );
    }

    Ok(MasterDirectory {
        contigs,
        batches,
        tiles,
    })
}

// ---------------------------------------------------------------------------
// StoreWriter, StoreTileEncoder & AsyncStoreWriter
// ---------------------------------------------------------------------------

/// Coalesces sorted `(offset, len)` byte spans and aligns each merged span strictly inward to
/// 4 KiB page boundaries so `POSIX_FADV_DONTNEED` never drops shared boundary pages.
#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
fn coalesce_evict_ranges(spans: &[(u64, u32)]) -> Vec<(u64, u64)> {
    let mut ranges: Vec<(u64, u64)> = Vec::new();
    let mut cur: Option<(u64, u64)> = None;
    for &(off, len) in spans {
        if len == 0 {
            continue;
        }
        let end = off.saturating_add(u64::from(len));
        match cur {
            Some((c_start, c_end)) if off <= c_end.saturating_add(STORE_READ_COALESCE_GAP) => {
                cur = Some((c_start, c_end.max(end)));
            }
            Some((c_start, c_end)) => {
                let a_start = (c_start + STORE_PAGE_ALIGN - 1) & !(STORE_PAGE_ALIGN - 1);
                let a_end = c_end & !(STORE_PAGE_ALIGN - 1);
                if a_end > a_start {
                    ranges.push((a_start, a_end - a_start));
                }
                cur = Some((off, end));
            }
            None => cur = Some((off, end)),
        }
    }
    if let Some((c_start, c_end)) = cur {
        let a_start = (c_start + STORE_PAGE_ALIGN - 1) & !(STORE_PAGE_ALIGN - 1);
        let a_end = c_end & !(STORE_PAGE_ALIGN - 1);
        if a_end > a_start {
            ranges.push((a_start, a_end - a_start));
        }
    }
    ranges
}

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
fn evict_read_tile_ranges(file: &File, spans: &[(u64, u32)]) {
    #[cfg(target_os = "linux")]
    {
        for (off, len) in coalesce_evict_ranges(spans) {
            crate::index::fadvise_dontneed_range(file, off, len);
        }
    }
    #[cfg(not(target_os = "linux"))]
    {
        let _ = (file, spans);
    }
}

pub struct EncodedTileBatch {
    tiles: Vec<(usize, Option<EncodedTileBlob>)>,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct StoreWriteBatchTiming {
    pub write_us: u64,
    pub reclaim_us: u64,
    pub bytes_written: u64,
}

impl StoreWriteBatchTiming {
    #[inline]
    pub fn total_us(self) -> u64 {
        self.write_us + self.reclaim_us
    }
}

#[derive(Clone)]
pub struct StoreTileEncoder {
    batch_ranges: Vec<(usize, usize)>, // (relative_sample_start, num_samples)
    codec: StoreCodec,
    compression_level: u8,
}

impl StoreTileEncoder {
    /// Parallel-compresses all tiles for `slots` aligned with `table` (`table[slot][s]`).
    pub fn encode_window_tiles(
        &self,
        slots: &[(u16, u32, u32)],
        table: &[Vec<PackedWindowBuffer>],
    ) -> Result<EncodedTileBatch> {
        self.encode_window_tiles_slice(slots, table, 0)
    }

    /// Parallel-compresses all tiles for `slots` reading sample slice starting at `sample_start`
    /// in each row of `table` without cloning `PackedWindowBuffer`s.
    pub fn encode_window_tiles_slice(
        &self,
        slots: &[(u16, u32, u32)],
        table: &[Vec<PackedWindowBuffer>],
        sample_start: usize,
    ) -> Result<EncodedTileBatch> {
        if slots.len() != table.len() {
            bail!(
                "write_window_tiles length mismatch: {} slots vs {} table rows",
                slots.len(),
                table.len()
            );
        }
        if self.batch_ranges.is_empty() || slots.is_empty() {
            return Ok(EncodedTileBatch { tiles: Vec::new() });
        }

        let needed_row_len = self
            .batch_ranges
            .iter()
            .map(|&(rel_s0, len)| sample_start + rel_s0 + len)
            .max()
            .unwrap_or(sample_start);
        for (slot_idx, row) in table.iter().enumerate() {
            if row.len() < needed_row_len {
                bail!(
                    "write_window_tiles row {} length {} < required {}",
                    slot_idx,
                    row.len(),
                    needed_row_len
                );
            }
        }

        // Interleave (slot_idx, b_idx) so tiles across batches in the same genomic window
        // sit adjacently on disk for sequential Macro-Region read locality.
        let jobs: Vec<(usize, usize, usize, usize)> = (0..slots.len())
            .flat_map(|slot_idx| {
                self.batch_ranges
                    .iter()
                    .enumerate()
                    .map(move |(b_idx, &(rel_s0, len))| {
                        let s0 = sample_start + rel_s0;
                        (b_idx, slot_idx, s0, s0 + len)
                    })
            })
            .collect();

        let codec = self.codec;
        let level = self.compression_level;
        let tiles: Vec<(usize, Option<EncodedTileBlob>)> = jobs
            .into_par_iter()
            .with_max_len(1)
            .map(|(b_idx, slot_idx, s0, s1)| -> Result<(usize, Option<EncodedTileBlob>)> {
                let (contig_id, tile_id, tile_start) = slots[slot_idx];
                let row = &table[slot_idx];
                let slice_refs: Vec<&PackedWindowBuffer> = row[s0..s1].iter().collect();
                let blob = encode_tile_blob(
                    contig_id,
                    tile_id,
                    tile_start,
                    &slice_refs,
                    codec,
                    level,
                )?;
                Ok((b_idx, blob))
            })
            .collect::<Result<Vec<_>>>()?;

        Ok(EncodedTileBatch { tiles })
    }
}

struct ActiveBatchState {
    batch_id: u32,
    sample_offset: u32,
    num_samples: u32,
    codec: StoreCodec,
    flags: u8,
    header_offset: u64,
    header_comp_len: u32,
    header_raw_len: u32,
    header_crc32: u32,
    active_bitmap: Vec<u8>,
}

pub struct StoreWriter {
    path: PathBuf,
    writer: BufWriter<File>,
    file_offset: u64,
    prev_trailer_offset: u64,
    wave_start_offset: u64,
    last_sync_offset: u64,
    last_evict_offset: u64,
    last_sweep_offset: u64,
    last_deep_sweep_offset: u64,
    options: StoreOptions,
    contigs: Vec<ContigInfo>,
    existing_batches: Vec<BatchDirEntry>,
    existing_tiles: Vec<SingleFileTileEntry>,
    new_batches: Vec<ActiveBatchState>,
    new_tiles: Vec<SingleFileTileEntry>,
    tiles_written: usize,
    bytes_written: u64,
    finished: bool,
}

impl StoreWriter {
    pub fn create(
        path: &Path,
        contigs: &[ContigInfo],
        samples: &[StoreSampleInput],
        tile_size: u32,
        options: StoreOptions,
    ) -> Result<Self> {
        options.validate()?;
        if tile_size == 0 {
            bail!("store tile_size must be >= 1");
        }
        if samples.is_empty() {
            bail!("cannot create .glst store with 0 samples");
        }
        if path.is_dir() {
            bail!(
                "store path {} is a directory; single-file .glst ({GLST_FORMAT_NAME}) requires a file path",
                path.display()
            );
        }
        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)
                .with_context(|| format!("failed creating parent directory {}", parent.display()))?;
        }
        if !options.external_index {
            let idx_path = external_index_path(path);
            if idx_path.exists() {
                let _ = fs::remove_file(&idx_path);
            }
        }

        let file = OpenOptions::new()
            .create(true)
            .truncate(true)
            .write(true)
            .open(path)
            .with_context(|| format!("failed creating .glst store {}", path.display()))?;
        let mut writer = BufWriter::with_capacity(4 * 1024 * 1024, file);

        let codec = options.codec();
        let flags = options.flags();
        let mut preamble = Vec::with_capacity(PREAMBLE_SIZE);
        preamble.extend_from_slice(GLST_MAGIC);
        preamble.extend_from_slice(&STORE_VERSION.to_le_bytes());
        preamble.push(codec as u8);
        preamble.push(flags);
        preamble.extend_from_slice(&tile_size.to_le_bytes());
        preamble.extend_from_slice(&(options.batch_size as u32).to_le_bytes());
        let preamble_crc = crc32fast::hash(&preamble);
        preamble.extend_from_slice(&preamble_crc.to_le_bytes());
        debug_assert_eq!(preamble.len(), PREAMBLE_SIZE);
        writer.write_all(&preamble)?;

        Self::init_wave(
            path.to_path_buf(),
            writer,
            PREAMBLE_SIZE as u64,
            PREAMBLE_SIZE as u64,
            0,
            contigs,
            samples,
            0,
            0,
            Vec::new(),
            Vec::new(),
            options,
        )
    }

    pub fn open_for_append(
        path: &Path,
        contigs: &[ContigInfo],
        new_samples: &[StoreSampleInput],
        tile_size: u32,
        options: StoreOptions,
    ) -> Result<Self> {
        options.validate()?;
        if new_samples.is_empty() {
            bail!("cannot append 0 samples to .glst store {}", path.display());
        }
        let existing = StoreReader::open(path)?;
        if existing.tile_size() != tile_size {
            bail!(
                "cannot append to store {} with tile_size={} (requested tile_size={})",
                path.display(),
                existing.tile_size(),
                tile_size
            );
        }

        let existing_set: HashSet<&str> = existing
            .sample_names()
            .iter()
            .map(|s| s.as_str())
            .collect();
        for s in new_samples {
            if existing_set.contains(s.sample_name.as_str()) {
                bail!(
                    "cannot append duplicate sample '{}' to store {}",
                    s.sample_name,
                    path.display()
                );
            }
        }

        let contig_names: HashSet<&str> = contigs.iter().map(|c| c.name.as_str()).collect();
        for c in existing.contigs() {
            if !contig_names.contains(c.name.as_str()) {
                bail!(
                    "existing store contig '{}' is missing from append contig table",
                    c.name
                );
            }
        }

        let old_file_len = existing.file_len();
        let prev_trailer_offset = old_file_len - TRAILER_SIZE as u64;
        let start_batch_id = existing.dir_batches.len() as u32;
        let start_sample_offset = existing.num_samples() as u32;
        let existing_batches = existing.dir_batches.clone();
        let existing_tiles = existing.collect_dir_tiles();

        let mut merged_options = options;
        merged_options.batch_size = existing.batch_size();
        merged_options.external_index = existing.external_index();

        let mut file = OpenOptions::new()
            .write(true)
            .open(path)
            .with_context(|| format!("failed opening .glst store {} for append", path.display()))?;
        file.seek(SeekFrom::Start(old_file_len))?;
        let writer = BufWriter::with_capacity(4 * 1024 * 1024, file);

        Self::init_wave(
            path.to_path_buf(),
            writer,
            old_file_len,
            0,
            prev_trailer_offset,
            contigs,
            new_samples,
            start_batch_id,
            start_sample_offset,
            existing_batches,
            existing_tiles,
            merged_options,
        )
    }

    pub fn copy_store(src: &Path, dst: &Path) -> Result<()> {
        if dst.is_dir() {
            bail!(
                "destination store path {} is a directory; single-file .glst ({GLST_FORMAT_NAME}) requires a file path",
                dst.display()
            );
        }
        let reader = StoreReader::open(src)?;
        if let Some(parent) = dst.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)
                .with_context(|| format!("failed creating parent directory {}", parent.display()))?;
        }
        fs::copy(src, dst).with_context(|| {
            format!(
                "failed copying .glst store {} to {}",
                src.display(),
                dst.display()
            )
        })?;
        let dst_idx = external_index_path(dst);
        if reader.external_index() {
            let src_idx = external_index_path(src);
            fs::copy(&src_idx, &dst_idx).with_context(|| {
                format!(
                    "failed copying external .glidx {} to {}",
                    src_idx.display(),
                    dst_idx.display()
                )
            })?;
        } else if dst_idx.exists() {
            let _ = fs::remove_file(&dst_idx);
        }
        Ok(())
    }

    pub fn clone_and_open_for_append(
        src: &Path,
        dst: &Path,
        contigs: &[ContigInfo],
        new_samples: &[StoreSampleInput],
        tile_size: u32,
        options: StoreOptions,
    ) -> Result<Self> {
        Self::copy_store(src, dst)?;
        Self::open_for_append(dst, contigs, new_samples, tile_size, options)
    }

    #[allow(clippy::too_many_arguments)]
    fn init_wave(
        path: PathBuf,
        mut writer: BufWriter<File>,
        mut file_offset: u64,
        initial_bytes_written: u64,
        prev_trailer_offset: u64,
        contigs: &[ContigInfo],
        samples: &[StoreSampleInput],
        start_batch_id: u32,
        start_sample_offset: u32,
        existing_batches: Vec<BatchDirEntry>,
        existing_tiles: Vec<SingleFileTileEntry>,
        options: StoreOptions,
    ) -> Result<Self> {
        let codec = options.codec();
        let flags = if options.include_raw_headers {
            FLAG_HAS_RAW_HEADERS
        } else {
            0
        };
        let max_cid = contigs.iter().map(|c| c.id as usize).max().unwrap_or(0);
        let bmp_bytes = contigs.len().max(max_cid + 1).div_ceil(8);
        let mut new_batches = Vec::new();
        let mut bytes_written = initial_bytes_written;

        let mut local_offset = 0usize;
        let mut batch_id = start_batch_id;
        while local_offset < samples.len() {
            let end = (local_offset + options.batch_size).min(samples.len());
            let slice = &samples[local_offset..end];

            let raw_hdr = encode_batch_header(contigs, slice, options.include_raw_headers);
            let header_crc32 = crc32fast::hash(&raw_hdr);
            let comp_hdr = compress_payload(&raw_hdr, codec, options.compression_level)?;
            let header_offset = file_offset;
            let header_comp_len = comp_hdr.len() as u32;
            let header_raw_len = raw_hdr.len() as u32;

            writer.write_all(&comp_hdr)?;
            file_offset += u64::from(header_comp_len);
            bytes_written += u64::from(header_comp_len);

            new_batches.push(ActiveBatchState {
                batch_id,
                sample_offset: start_sample_offset + local_offset as u32,
                num_samples: slice.len() as u32,
                codec,
                flags,
                header_offset,
                header_comp_len,
                header_raw_len,
                header_crc32,
                active_bitmap: vec![0u8; bmp_bytes],
            });
            local_offset = end;
            batch_id += 1;
        }

        let wave_start_offset = if prev_trailer_offset == 0 {
            0
        } else {
            (initial_file_offset_start(file_offset) + crate::writer::OUTPUT_CACHE_ALIGN - 1)
                & !(crate::writer::OUTPUT_CACHE_ALIGN - 1)
        };

        Ok(Self {
            path,
            writer,
            file_offset,
            prev_trailer_offset,
            wave_start_offset,
            last_sync_offset: wave_start_offset,
            last_evict_offset: wave_start_offset,
            last_sweep_offset: wave_start_offset,
            last_deep_sweep_offset: wave_start_offset,
            options,
            contigs: contigs.to_vec(),
            existing_batches,
            existing_tiles,
            new_batches,
            new_tiles: Vec::new(),
            tiles_written: 0,
            bytes_written,
            finished: false,
        })
    }

    pub fn tile_encoder(&self) -> StoreTileEncoder {
        let base_sample_offset = self
            .new_batches
            .first()
            .map_or(0usize, |b| b.sample_offset as usize);
        let batch_ranges = self
            .new_batches
            .iter()
            .map(|b| (b.sample_offset as usize - base_sample_offset, b.num_samples as usize))
            .collect();
        StoreTileEncoder {
            batch_ranges,
            codec: self.options.codec(),
            compression_level: self.options.compression_level,
        }
    }

    /// Evicts clean `.glst` output pages on Linux using the trailing 256 MiB / 1.5 GiB cursors
    /// plus a periodic non-blocking full-wave sweep every 1 GiB of advanced sweep cursor.
    #[inline]
    fn maybe_reclaim_output_cache(&mut self) {
        #[cfg(target_os = "linux")]
        {
            let kernel_written = self
                .file_offset
                .saturating_sub(self.writer.buffer().len() as u64);
            let Some(plan) = crate::writer::plan_output_cache_reclaim(
                kernel_written,
                self.last_sync_offset,
                self.last_evict_offset,
                self.last_sweep_offset,
            ) else {
                return;
            };
            if let Some((offset, len)) = plan.evict_range {
                crate::index::fadvise_dontneed_range(self.writer.get_ref(), offset, len);
            }
            if let Some((offset, len)) = plan.sweep_range {
                crate::index::fadvise_dontneed_range(self.writer.get_ref(), offset, len);
            }
            if plan
                .next_sweep_offset
                .saturating_sub(self.last_deep_sweep_offset)
                >= STORE_DEEP_SWEEP_INTERVAL
                && plan.next_sweep_offset > self.wave_start_offset
            {
                crate::index::fadvise_dontneed_range(
                    self.writer.get_ref(),
                    self.wave_start_offset,
                    plan.next_sweep_offset - self.wave_start_offset,
                );
                self.last_deep_sweep_offset = plan.next_sweep_offset;
            }
            self.last_sync_offset = plan.next_sync_offset;
            self.last_evict_offset = plan.next_evict_offset;
            self.last_sweep_offset = plan.next_sweep_offset;
        }
        #[cfg(not(target_os = "linux"))]
        {
            let _ = (
                self.wave_start_offset,
                self.last_sync_offset,
                self.last_evict_offset,
                self.last_sweep_offset,
                self.last_deep_sweep_offset,
            );
        }
    }

    /// Writes a pre-compressed `EncodedTileBatch` sequentially to disk and reclaims Linux page cache.
    pub fn write_encoded_batch(
        &mut self,
        batch: EncodedTileBatch,
    ) -> Result<StoreWriteBatchTiming> {
        let t_write = Instant::now();
        let mut batch_bytes = 0u64;
        for (b_idx, maybe_blob) in batch.tiles {
            if let Some(blob) = maybe_blob {
                let offset = self.file_offset;
                let comp_len = blob.bytes.len() as u32;
                self.writer.write_all(&blob.bytes)?;
                self.file_offset += u64::from(comp_len);
                self.bytes_written += u64::from(comp_len);
                batch_bytes += u64::from(comp_len);

                let batch_state = &mut self.new_batches[b_idx];
                let cid = blob.contig_id as usize;
                if cid / 8 >= batch_state.active_bitmap.len() {
                    batch_state.active_bitmap.resize(cid / 8 + 1, 0);
                }
                batch_state.active_bitmap[cid / 8] |= 1 << (cid % 8);
                self.new_tiles.push(SingleFileTileEntry {
                    batch_id: batch_state.batch_id,
                    contig_id: blob.contig_id,
                    tile_id: blob.tile_id,
                    file_offset: offset,
                    compressed_len: comp_len,
                });
                self.tiles_written += 1;
            }
        }
        let write_us = t_write.elapsed().as_micros() as u64;
        let t_reclaim = Instant::now();
        self.maybe_reclaim_output_cache();
        let reclaim_us = t_reclaim.elapsed().as_micros() as u64;
        Ok(StoreWriteBatchTiming {
            write_us,
            reclaim_us,
            bytes_written: batch_bytes,
        })
    }

    /// Encodes and appends tiles for a batch of windows (`slots` aligned with `table`).
    /// When appending, pass only the slice of `M` new samples per row.
    pub fn write_window_tiles(
        &mut self,
        slots: &[(u16, u32, u32)], // (contig_id, tile_id, tile_start)
        table: &[Vec<PackedWindowBuffer>],
    ) -> Result<()> {
        let encoded = self.tile_encoder().encode_window_tiles(slots, table)?;
        let _ = self.write_encoded_batch(encoded)?;
        Ok(())
    }

    pub fn finish(mut self) -> Result<StoreWriteStats> {
        let mut pending_tmp_idx: Option<PathBuf> = None;
        match self.finish_inner(&mut pending_tmp_idx) {
            Ok(stats) => Ok(stats),
            Err(e) => {
                if let Some(tmp_idx) = pending_tmp_idx {
                    let _ = fs::remove_file(tmp_idx);
                }
                self.abort();
                Err(e)
            }
        }
    }

    /// Aborts an uncommitted `.glst` write wave without writing a trailer.
    /// For in-place appends (`prev_trailer_offset > 0`), truncates the file back to the
    /// prior committed trailer boundary so the existing store remains valid.
    pub fn abort(self) {
        let path = self.path;
        let prev_trailer_offset = self.prev_trailer_offset;
        drop(self.writer);
        if prev_trailer_offset > 0 {
            let old_file_len = prev_trailer_offset + TRAILER_SIZE as u64;
            if let Ok(file) = OpenOptions::new().write(true).open(&path) {
                let _ = file.set_len(old_file_len);
                let _ = file.sync_all();
            }
        }
    }

    fn finish_inner(&mut self, pending_tmp_idx: &mut Option<PathBuf>) -> Result<StoreWriteStats> {
        if self.finished {
            return Ok(StoreWriteStats {
                batches_written: self.new_batches.len(),
                tiles_written: self.tiles_written,
                bytes_written: self.bytes_written,
            });
        }
        self.finished = true;

        let mut all_batches = self.existing_batches.clone();
        for b in &self.new_batches {
            all_batches.push(BatchDirEntry {
                batch_id: b.batch_id,
                sample_offset: b.sample_offset,
                num_samples: b.num_samples,
                codec: b.codec,
                flags: b.flags,
                header_offset: b.header_offset,
                header_comp_len: b.header_comp_len,
                header_raw_len: b.header_raw_len,
                header_crc32: b.header_crc32,
                active_bitmap: b.active_bitmap.clone(),
            });
        }

        let mut all_tiles = Vec::with_capacity(self.existing_tiles.len() + self.new_tiles.len());
        all_tiles.extend_from_slice(&self.existing_tiles);
        all_tiles.extend_from_slice(&self.new_tiles);
        all_tiles.sort_unstable_by_key(|t| (t.batch_id, t.contig_id, t.tile_id));

        let master_dir = MasterDirectory {
            contigs: self.contigs.clone(),
            batches: all_batches,
            tiles: all_tiles,
        };
        let dir_blob = encode_master_directory(
            &master_dir,
            self.options.codec(),
            self.options.compression_level,
        )?;
        let dir_crc32 = crc32fast::hash(&dir_blob);
        let dir_len = u32::try_from(dir_blob.len())
            .map_err(|_| anyhow!("master directory size {} exceeds u32", dir_blob.len()))?;

        let mut external_final_idx: Option<PathBuf> = None;
        let dir_offset = if self.options.external_index {
            let final_idx = external_index_path(&self.path);
            let mut tmp_os = final_idx.as_os_str().to_os_string();
            tmp_os.push(".tmp");
            let tmp_idx = PathBuf::from(tmp_os);
            {
                let mut f = File::create(&tmp_idx)
                    .with_context(|| format!("failed creating external index {}", tmp_idx.display()))?;
                f.write_all(&dir_blob)?;
                f.sync_all()?;
            }
            *pending_tmp_idx = Some(tmp_idx);
            external_final_idx = Some(final_idx);
            self.bytes_written += dir_blob.len() as u64;
            0u64
        } else {
            let off = self.file_offset;
            self.writer.write_all(&dir_blob)?;
            self.file_offset += dir_blob.len() as u64;
            self.bytes_written += dir_blob.len() as u64;
            off
        };

        let mut trailer = Vec::with_capacity(TRAILER_SIZE);
        trailer.extend_from_slice(&dir_offset.to_le_bytes());
        trailer.extend_from_slice(&dir_len.to_le_bytes());
        trailer.extend_from_slice(&dir_crc32.to_le_bytes());
        trailer.extend_from_slice(&self.prev_trailer_offset.to_le_bytes());
        trailer.extend_from_slice(GLST_END_MAGIC);
        debug_assert_eq!(trailer.len(), TRAILER_SIZE);

        self.writer.write_all(&trailer)?;
        self.writer.flush()?;
        self.writer.get_ref().sync_all()?;
        if let (Some(tmp_idx), Some(final_idx)) = (pending_tmp_idx.take(), external_final_idx) {
            fs::rename(&tmp_idx, &final_idx).with_context(|| {
                format!(
                    "failed renaming {} to {}",
                    tmp_idx.display(),
                    final_idx.display()
                )
            })?;
        }
        crate::index::fadvise_dontneed_to_eof(self.writer.get_ref(), self.wave_start_offset);
        self.file_offset += TRAILER_SIZE as u64;
        self.bytes_written += TRAILER_SIZE as u64;

        Ok(StoreWriteStats {
            batches_written: self.new_batches.len(),
            tiles_written: self.tiles_written,
            bytes_written: self.bytes_written,
        })
    }
}

#[inline]
fn initial_file_offset_start(offset: u64) -> u64 {
    offset
}

#[derive(Default)]
struct StoreWriterTimingAtomics {
    write_us: AtomicU64,
    reclaim_us: AtomicU64,
    bytes_written: AtomicU64,
    queued: AtomicUsize,
}

impl StoreWriterTimingAtomics {
    fn store(&self, timing: StoreWriteBatchTiming) {
        self.write_us.store(timing.write_us, Ordering::Relaxed);
        self.reclaim_us.store(timing.reclaim_us, Ordering::Relaxed);
        self.bytes_written
            .store(timing.bytes_written, Ordering::Relaxed);
    }

    fn load(&self) -> StoreWriteBatchTiming {
        StoreWriteBatchTiming {
            write_us: self.write_us.load(Ordering::Relaxed),
            reclaim_us: self.reclaim_us.load(Ordering::Relaxed),
            bytes_written: self.bytes_written.load(Ordering::Relaxed),
        }
    }

    fn inc_queued(&self) -> usize {
        self.queued.fetch_add(1, Ordering::Relaxed) + 1
    }

    fn dec_queued(&self) {
        self.queued.fetch_sub(1, Ordering::Relaxed);
    }
}

/// Dedicated background writer thread (`globster-stwr`) for streaming encoded `.glst` tiles to
/// disk and reclaiming Linux page cache concurrently with ingestion and genotyping.
pub struct AsyncStoreWriter {
    encoder: StoreTileEncoder,
    tx: Option<std::sync::mpsc::SyncSender<EncodedTileBatch>>,
    handle: Option<JoinHandle<Result<(StoreWriteStats, f64)>>>,
    committed: Arc<AtomicBool>,
    timings: Arc<StoreWriterTimingAtomics>,
}

impl AsyncStoreWriter {
    pub fn spawn(mut writer: StoreWriter, queue_depth: usize) -> Result<Self> {
        let encoder = writer.tile_encoder();
        let (tx, rx) = std::sync::mpsc::sync_channel::<EncodedTileBatch>(queue_depth.max(1));
        let timings = Arc::new(StoreWriterTimingAtomics::default());
        let timings_worker = Arc::clone(&timings);
        let committed = Arc::new(AtomicBool::new(false));
        let committed_worker = Arc::clone(&committed);
        let handle = std::thread::Builder::new()
            .name(String::from("globster-stwr"))
            .spawn(move || -> Result<(StoreWriteStats, f64)> {
                let mut total_secs = 0.0f64;
                while let Ok(batch) = rx.recv() {
                    timings_worker.dec_queued();
                    let t = Instant::now();
                    let bt = match writer.write_encoded_batch(batch) {
                        Ok(bt) => bt,
                        Err(e) => {
                            writer.abort();
                            return Err(e);
                        }
                    };
                    timings_worker.store(bt);
                    total_secs += t.elapsed().as_secs_f64();
                }
                if !committed_worker.load(Ordering::Acquire) {
                    writer.abort();
                    return Ok((StoreWriteStats::default(), total_secs));
                }
                let t_fin = Instant::now();
                let stats = writer.finish()?;
                total_secs += t_fin.elapsed().as_secs_f64();
                Ok((stats, total_secs))
            })
            .context("failed spawning background .glst writer thread")?;
        Ok(Self {
            encoder,
            tx: Some(tx),
            handle: Some(handle),
            committed,
            timings,
        })
    }

    #[inline]
    pub fn encoder(&self) -> &StoreTileEncoder {
        &self.encoder
    }

    pub fn send(
        &self,
        batch: EncodedTileBatch,
    ) -> Result<(bool, f64, usize, StoreWriteBatchTiming)> {
        let Some(ref tx) = self.tx else {
            return Ok((false, 0.0, 0, self.timings.load()));
        };
        let queued = self.timings.inc_queued();
        let t_wait = Instant::now();
        let ok = tx.send(batch).is_ok();
        let wait_secs = t_wait.elapsed().as_secs_f64();
        if !ok {
            self.timings.dec_queued();
        }
        Ok((ok, wait_secs, queued, self.timings.load()))
    }

    pub fn finish(mut self) -> Result<(StoreWriteStats, f64)> {
        self.committed.store(true, Ordering::Release);
        drop(self.tx.take());
        let handle = self
            .handle
            .take()
            .ok_or_else(|| anyhow!("AsyncStoreWriter already finished"))?;
        handle
            .join()
            .expect("background .glst writer thread panicked")
    }

    pub fn abort(mut self) -> Result<()> {
        drop(self.tx.take());
        if let Some(handle) = self.handle.take() {
            let _ = handle
                .join()
                .expect("background .glst writer thread panicked")?;
        }
        Ok(())
    }
}

impl Drop for AsyncStoreWriter {
    fn drop(&mut self) {
        drop(self.tx.take());
        if let Some(handle) = self.handle.take() {
            let _ = handle.join();
        }
    }
}

// ---------------------------------------------------------------------------
// StoreReader
// ---------------------------------------------------------------------------

struct CoalescedReadChunk {
    file_offset: u64,
    byte_len: usize,
    /// `(job_idx, offset_in_chunk, compressed_len)`
    slices: Vec<(usize, usize, usize)>,
}

pub struct PlannedRegionTiles {
    region: MacroRegion,
    window_size: u32,
    first_tile: u32,
    aligned_same_size: bool,
    jobs: Vec<(usize, u32, TileIndexEntry)>,
    chunks: Vec<CoalescedReadChunk>,
}

pub struct PrefetchedRegionTiles {
    plan: PlannedRegionTiles,
    chunk_bufs: Vec<Vec<u8>>,
    pub read_bytes: u64,
    pub read_calls: usize,
    pub pread_ns: u64,
}

struct OpenBatch {
    num_samples: usize,
    codec: StoreCodec,
    header: BatchHeaderData,
    tiles: Vec<TileIndexEntry>,
    contig_id_by_name: HashMap<String, u16>,
}

impl OpenBatch {
    fn find_tile(&self, contig_id: u16, tile_id: u32) -> Option<TileIndexEntry> {
        self.tiles
            .binary_search_by_key(&(contig_id, tile_id), |t| (t.contig_id, t.tile_id))
            .ok()
            .map(|idx| self.tiles[idx])
    }
}

pub struct StoreReader {
    path: PathBuf,
    file: Arc<File>,
    file_len: u64,
    tile_size: u32,
    batch_size: usize,
    external_index: bool,
    prev_trailer_offset: u64,
    contigs: Vec<ContigInfo>,
    batches: Vec<OpenBatch>,
    dir_batches: Vec<BatchDirEntry>,
    sample_names: Vec<String>,
    sample_provenance: Vec<SampleCallerProvenance>,
    sample_to_batch: Vec<(usize, usize)>, // global_sample_idx -> (batch_idx, local_sample_idx)
    sample_idx_by_name: HashMap<String, usize>,
    active_contig_names: HashSet<String>,
}

impl StoreReader {
    pub fn open(path: &Path) -> Result<Self> {
        if path.is_dir() {
            bail!(
                "cannot open directory {} as a single-file .glst ({GLST_FORMAT_NAME}) store",
                path.display()
            );
        }
        let file = File::open(path)
            .with_context(|| format!("failed opening .glst store {}", path.display()))?;
        let file_len = file.metadata()?.len();
        if file_len < (PREAMBLE_SIZE + TRAILER_SIZE) as u64 {
            bail!("corrupt .glst file {}: too small ({file_len} bytes)", path.display());
        }

        let mut preamble = [0u8; PREAMBLE_SIZE];
        pread_exact(&file, 0, &mut preamble)?;
        if &preamble[0..16] != GLST_MAGIC {
            if &preamble[0..5] == b"GLST:" {
                let raw_name = preamble[5..16]
                    .split_once(|&b| b == 0)
                    .map_or(&preamble[5..16], |(prefix, _)| prefix);
                let found = String::from_utf8_lossy(raw_name);
                bail!(
                    "incompatible .glst format '{}' in {} (expected '{}')",
                    found,
                    path.display(),
                    GLST_FORMAT_NAME
                );
            }
            bail!(
                "invalid .glst magic in {} (expected 'GLST:{}')",
                path.display(),
                GLST_FORMAT_NAME
            );
        }
        let preamble_crc = u32::from_le_bytes(preamble[28..32].try_into().unwrap());
        if crc32fast::hash(&preamble[0..28]) != preamble_crc {
            bail!("corrupt .glst preamble CRC32 in {}", path.display());
        }
        let version = u16::from_le_bytes(preamble[16..18].try_into().unwrap());
        if version != STORE_VERSION {
            bail!("unsupported .glst version {version} in {}", path.display());
        }
        let _default_codec = StoreCodec::from_u8(preamble[18])?;
        let global_flags = preamble[19];
        let tile_size = u32::from_le_bytes(preamble[20..24].try_into().unwrap());
        let batch_size = u32::from_le_bytes(preamble[24..28].try_into().unwrap()) as usize;
        if tile_size == 0 || batch_size == 0 {
            bail!(
                "corrupt .glst preamble in {}: tile_size or batch_size is 0",
                path.display()
            );
        }

        let mut trailer = [0u8; TRAILER_SIZE];
        pread_exact(&file, file_len - TRAILER_SIZE as u64, &mut trailer)?;
        if &trailer[24..32] != GLST_END_MAGIC {
            bail!(
                "corrupt .glst trailer magic in {} (expected 'ornatus!')",
                path.display()
            );
        }
        let dir_offset = u64::from_le_bytes(trailer[0..8].try_into().unwrap());
        let dir_len = u32::from_le_bytes(trailer[8..12].try_into().unwrap());
        let dir_crc = u32::from_le_bytes(trailer[12..16].try_into().unwrap());
        let prev_trailer_offset = u64::from_le_bytes(trailer[16..24].try_into().unwrap());
        if prev_trailer_offset != 0
            && (prev_trailer_offset < PREAMBLE_SIZE as u64
                || prev_trailer_offset >= file_len - TRAILER_SIZE as u64)
        {
            bail!(
                "corrupt .glst prev_trailer_offset {prev_trailer_offset} in {}",
                path.display()
            );
        }

        let external_index = (global_flags & FLAG_EXTERNAL_INDEX) != 0 || dir_offset == 0;
        let dir_bytes = if external_index {
            let idx_path = external_index_path(path);
            let bytes = fs::read(&idx_path).with_context(|| {
                format!("failed reading external index {}", idx_path.display())
            })?;
            if bytes.len() != dir_len as usize {
                bail!(
                    "external index {} length mismatch: expected {dir_len}, got {}",
                    idx_path.display(),
                    bytes.len()
                );
            }
            bytes
        } else {
            let end = dir_offset
                .checked_add(u64::from(dir_len))
                .ok_or_else(|| anyhow!("master directory offset overflow"))?;
            if dir_offset < PREAMBLE_SIZE as u64 || end > file_len - TRAILER_SIZE as u64 {
                bail!(
                    "corrupt .glst master directory bounds ({dir_offset}..{end}) in {}",
                    path.display()
                );
            }
            let mut buf = vec![0u8; dir_len as usize];
            pread_exact(&file, dir_offset, &mut buf)?;
            buf
        };
        if crc32fast::hash(&dir_bytes) != dir_crc {
            bail!("master directory CRC32 mismatch in {}", path.display());
        }

        let dir = decode_master_directory(&dir_bytes)?;
        let mut tiles_by_batch: Vec<Vec<TileIndexEntry>> = vec![Vec::new(); dir.batches.len()];
        for t in &dir.tiles {
            if t.file_offset < PREAMBLE_SIZE as u64
                || t.file_offset.saturating_add(u64::from(t.compressed_len))
                    > file_len - TRAILER_SIZE as u64
            {
                bail!(
                    "corrupt .glst tile offset {} in {}",
                    t.file_offset,
                    path.display()
                );
            }
            let b_idx = t.batch_id as usize;
            let slot = tiles_by_batch.get_mut(b_idx).ok_or_else(|| {
                anyhow!("corrupt .glst tile references invalid batch_id {}", t.batch_id)
            })?;
            slot.push(TileIndexEntry {
                contig_id: t.contig_id,
                tile_id: t.tile_id,
                file_offset: t.file_offset,
                compressed_len: t.compressed_len,
            });
        }
        for batch_tiles in &mut tiles_by_batch {
            batch_tiles.sort_unstable_by_key(|t| (t.contig_id, t.tile_id));
        }

        let mut batches = Vec::with_capacity(dir.batches.len());
        let mut sample_names = Vec::new();
        let mut sample_provenance = Vec::new();
        let mut sample_to_batch = Vec::new();
        let mut sample_idx_by_name = HashMap::new();
        let mut active_contig_names = HashSet::new();

        for (b_idx, b_entry) in dir.batches.iter().enumerate() {
            let hdr_end = b_entry
                .header_offset
                .checked_add(u64::from(b_entry.header_comp_len))
                .ok_or_else(|| anyhow!("batch header offset overflow"))?;
            if b_entry.header_offset < PREAMBLE_SIZE as u64
                || hdr_end > file_len - TRAILER_SIZE as u64
            {
                bail!(
                    "corrupt .glst batch {} header bounds in {}",
                    b_entry.batch_id,
                    path.display()
                );
            }
            let mut comp_hdr = vec![0u8; b_entry.header_comp_len as usize];
            pread_exact(&file, b_entry.header_offset, &mut comp_hdr)?;
            let raw_hdr = decompress_payload(
                &comp_hdr,
                b_entry.header_raw_len as usize,
                b_entry.codec,
            )?;
            if crc32fast::hash(&raw_hdr) != b_entry.header_crc32 {
                bail!(
                    "batch {} header CRC32 mismatch in {}",
                    b_entry.batch_id,
                    path.display()
                );
            }
            let has_raw_headers = (b_entry.flags & FLAG_HAS_RAW_HEADERS) != 0;
            let header = decode_batch_header(&raw_hdr, has_raw_headers)?;

            let mut contig_id_by_name = HashMap::with_capacity(header.contigs.len());
            for c in &header.contigs {
                contig_id_by_name.insert(c.name.clone(), c.id);
                let cid_idx = c.id as usize;
                if cid_idx / 8 < b_entry.active_bitmap.len()
                    && (b_entry.active_bitmap[cid_idx / 8] & (1 << (cid_idx % 8))) != 0
                {
                    active_contig_names.insert(c.name.clone());
                }
            }

            for (local_idx, name) in header.sample_names.iter().enumerate() {
                let global_idx = sample_names.len();
                let prov_id = header.sample_prov_ids[local_idx] as usize;
                let prov = header
                    .provenance_profiles
                    .get(prov_id)
                    .cloned()
                    .unwrap_or_default();
                sample_names.push(name.clone());
                sample_provenance.push(prov);
                sample_to_batch.push((b_idx, local_idx));
                sample_idx_by_name.insert(name.clone(), global_idx);
            }

            let tiles = std::mem::take(&mut tiles_by_batch[b_idx]);
            batches.push(OpenBatch {
                num_samples: b_entry.num_samples as usize,
                codec: b_entry.codec,
                header,
                tiles,
                contig_id_by_name,
            });
        }

        Ok(Self {
            path: path.to_path_buf(),
            file: Arc::new(file),
            file_len,
            tile_size,
            batch_size,
            external_index,
            prev_trailer_offset,
            contigs: dir.contigs,
            batches,
            dir_batches: dir.batches,
            sample_names,
            sample_provenance,
            sample_to_batch,
            sample_idx_by_name,
            active_contig_names,
        })
    }

    fn collect_dir_tiles(&self) -> Vec<SingleFileTileEntry> {
        let total: usize = self.batches.iter().map(|b| b.tiles.len()).sum();
        let mut out = Vec::with_capacity(total);
        for (b_idx, b) in self.batches.iter().enumerate() {
            let batch_id = self.dir_batches[b_idx].batch_id;
            for &t in &b.tiles {
                out.push(SingleFileTileEntry {
                    batch_id,
                    contig_id: t.contig_id,
                    tile_id: t.tile_id,
                    file_offset: t.file_offset,
                    compressed_len: t.compressed_len,
                });
            }
        }
        out
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn format_name(&self) -> &'static str {
        GLST_FORMAT_NAME
    }

    pub fn tile_size(&self) -> u32 {
        self.tile_size
    }

    pub fn batch_size(&self) -> usize {
        self.batch_size
    }

    pub fn external_index(&self) -> bool {
        self.external_index
    }

    pub fn prev_trailer_offset(&self) -> u64 {
        self.prev_trailer_offset
    }

    pub fn file_len(&self) -> u64 {
        self.file_len
    }

    pub fn num_samples(&self) -> usize {
        self.sample_names.len()
    }

    pub fn sample_names(&self) -> &[String] {
        &self.sample_names
    }

    pub fn contigs(&self) -> &[ContigInfo] {
        &self.contigs
    }

    pub fn sample_provenance(&self) -> &[SampleCallerProvenance] {
        &self.sample_provenance
    }

    pub fn sample_index(&self, name: &str) -> Option<usize> {
        self.sample_idx_by_name.get(name).copied()
    }

    pub fn num_batches(&self) -> usize {
        self.batches.len()
    }

    pub fn sample_batch_and_local(&self, global_sample_idx: usize) -> Option<(usize, usize)> {
        self.sample_to_batch.get(global_sample_idx).copied()
    }

    pub fn has_contig_data(&self, contig_name: &str) -> bool {
        self.active_contig_names.contains(contig_name)
    }

    pub fn export_sample_raw_header(&self, global_sample_idx: usize) -> Option<Vec<String>> {
        let &(b_idx, local_idx) = self.sample_to_batch.get(global_sample_idx)?;
        let store = self.batches[b_idx].header.raw_headers.as_ref()?;
        let (tid, chrom_line) = store.sample_refs.get(local_idx)?.as_ref()?;
        let mut lines = store.templates.get(*tid as usize)?.clone();
        if let Some(cl) = chrom_line {
            lines.push(cl.clone());
        }
        Some(lines)
    }

    /// Plans coalesced contiguous `.glst` tile read chunks for `region`.
    pub fn plan_region_tiles(
        &self,
        region: &MacroRegion,
        window_size: u32,
        sample_map: &[(usize, usize)],
    ) -> PlannedRegionTiles {
        let (start_win, end_win) = region.window_id_range();
        let num_windows = (end_win - start_win + 1) as usize;
        let tile_size = self.tile_size;
        let first_tile = (region.start - 1) / tile_size;
        let last_tile = (region.end - 1) / tile_size;
        let aligned_same_size = window_size == tile_size && ((region.start - 1) % tile_size == 0);
        if sample_map.is_empty() || num_windows == 0 {
            return PlannedRegionTiles {
                region: region.clone(),
                window_size,
                first_tile,
                aligned_same_size,
                jobs: Vec::new(),
                chunks: Vec::new(),
            };
        }

        let expanded_targets = region.target_intervals.as_deref().map(|ivs| {
            expand_target_intervals_to_windows(ivs, region.start, region.end, window_size)
        });
        let batch_to_slots = self.group_sample_map_by_batch(sample_map);
        let mut jobs: Vec<(usize, u32, TileIndexEntry)> = batch_to_slots
            .iter()
            .enumerate()
            .filter(|&(_, slots)| !slots.is_empty())
            .flat_map(|(b_idx, _)| {
                let batch = &self.batches[b_idx];
                let Some(&store_cid) = batch.contig_id_by_name.get(&region.contig_name) else {
                    return Vec::new();
                };
                (first_tile..=last_tile)
                    .filter_map(|t_id| {
                        let tile_start = t_id * tile_size + 1;
                        let tile_end = (t_id + 1) * tile_size;
                        if let Some(ref targets) = expanded_targets
                            && !overlaps_sorted_intervals(targets, tile_start, tile_end)
                        {
                            return None;
                        }
                        batch
                            .find_tile(store_cid, t_id)
                            .map(|entry| (b_idx, t_id, entry))
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        jobs.sort_unstable_by_key(|j| j.2.file_offset);

        let mut chunks: Vec<CoalescedReadChunk> = Vec::new();
        for (job_idx, &(_, _, entry)) in jobs.iter().enumerate() {
            let len = entry.compressed_len as usize;
            if len == 0 {
                continue;
            }
            let off = entry.file_offset;
            let append_to_last = if let Some(last) = chunks.last() {
                off == last.file_offset + last.byte_len as u64
                    && (last.byte_len as u64 + len as u64) <= STORE_READ_COALESCE_MAX_BYTES
            } else {
                false
            };
            if append_to_last {
                let last = chunks.last_mut().unwrap();
                let rel_off = last.byte_len;
                last.byte_len += len;
                last.slices.push((job_idx, rel_off, len));
            } else {
                chunks.push(CoalescedReadChunk {
                    file_offset: off,
                    byte_len: len,
                    slices: vec![(job_idx, 0, len)],
                });
            }
        }

        PlannedRegionTiles {
            region: region.clone(),
            window_size,
            first_tile,
            aligned_same_size,
            jobs,
            chunks,
        }
    }

    /// Executes coalesced parallel `pread` calls for `plan` (optionally on `io_pool`)
    /// and evicts clean interior 4 KiB read pages on Linux.
    pub fn read_planned_region_tiles(
        &self,
        plan: PlannedRegionTiles,
        io_pool: Option<&rayon::ThreadPool>,
    ) -> Result<PrefetchedRegionTiles> {
        if plan.chunks.is_empty() {
            return Ok(PrefetchedRegionTiles {
                plan,
                chunk_bufs: Vec::new(),
                read_bytes: 0,
                read_calls: 0,
                pread_ns: 0,
            });
        }

        let pread_ns = AtomicU64::new(0);
        let read_all = || -> Result<Vec<Vec<u8>>> {
            plan.chunks
                .par_iter()
                .with_max_len(1)
                .map(|chunk| {
                    let mut buf = vec![0u8; chunk.byte_len];
                    let t_pread = Instant::now();
                    pread_exact(&self.file, chunk.file_offset, &mut buf)?;
                    pread_ns.fetch_add(t_pread.elapsed().as_nanos() as u64, Ordering::Relaxed);
                    Ok(buf)
                })
                .collect()
        };
        let chunk_bufs = match io_pool {
            Some(pool) => pool.install(read_all)?,
            None => read_all()?,
        };

        #[cfg(target_os = "linux")]
        {
            let evict_spans: Vec<(u64, u32)> = plan
                .jobs
                .iter()
                .map(|j| (j.2.file_offset, j.2.compressed_len))
                .collect();
            evict_read_tile_ranges(&self.file, &evict_spans);
        }

        let read_bytes: u64 = plan.chunks.iter().map(|c| c.byte_len as u64).sum();
        let read_calls = plan.chunks.len();
        Ok(PrefetchedRegionTiles {
            plan,
            chunk_bufs,
            read_bytes,
            read_calls,
            pread_ns: pread_ns.load(Ordering::Relaxed),
        })
    }

    /// Parallel-decodes `prefetched` tiles directly into caller-owned `table_slice`
    /// (`table_slice[w_idx][out_s]`).
    pub fn decode_prefetched_into_table(
        &self,
        prefetched: PrefetchedRegionTiles,
        sample_map: &[(usize, usize)],
        table_slice: &mut [Vec<PackedWindowBuffer>],
    ) -> Result<()> {
        let PrefetchedRegionTiles {
            plan, chunk_bufs, ..
        } = prefetched;
        let (start_win, end_win) = plan.region.window_id_range();
        let num_windows = (end_win - start_win + 1) as usize;
        if sample_map.is_empty() || num_windows == 0 || plan.jobs.is_empty() {
            return Ok(());
        }
        if table_slice.len() < num_windows {
            bail!(
                "decode_prefetched_into_table slice len {} < region windows {}",
                table_slice.len(),
                num_windows
            );
        }

        let tile_size = self.tile_size;
        let first_tile = plan.first_tile;
        let aligned_same_size = plan.aligned_same_size;
        let window_size = plan.window_size;
        let region = plan.region;
        let batch_to_slots = self.group_sample_map_by_batch(sample_map);
        let batch_masks = self.build_batch_sample_masks(&batch_to_slots);

        let decoded_tiles = self.decode_planned_tiles(
            plan.jobs,
            &plan.chunks,
            &chunk_bufs,
            &batch_masks,
            None,
        )?;
        drop(chunk_bufs);

        if aligned_same_size {
            for (b_idx, tile_id, mut bufs) in decoded_tiles {
                let w_idx = (tile_id - first_tile) as usize;
                let (w_start, w_end) = region.window_bounds(start_win + w_idx as u32);
                for &(local_s, out_s) in &batch_to_slots[b_idx] {
                    let mut buf = std::mem::take(&mut bufs[local_s]);
                    if w_end < tile_id * tile_size + tile_size {
                        buf.ref_blocks
                            .retain(|rb| rb.start <= w_end && rb.end >= w_start);
                        for rb in &mut buf.ref_blocks {
                            rb.start = rb.start.max(w_start);
                            rb.end = rb.end.min(w_end);
                        }
                        buf.variants
                            .retain(|v| v.pos <= w_end && v.end_pos() >= w_start);
                    }
                    table_slice[w_idx][out_s] = buf;
                }
            }
            return Ok(());
        }

        // General re-windowing path (window_size != tile_size or unaligned region.start)
        let mut per_batch_tiles: Vec<Vec<(u32, Vec<PackedWindowBuffer>)>> =
            vec![Vec::new(); self.batches.len()];
        for (b_idx, tile_id, bufs) in decoded_tiles {
            per_batch_tiles[b_idx].push((tile_id, bufs));
        }
        for batch_tiles in &mut per_batch_tiles {
            batch_tiles.sort_by_key(|(t_id, _)| *t_id);
        }

        for (b_idx, slots) in batch_to_slots.iter().enumerate() {
            if slots.is_empty() || per_batch_tiles[b_idx].is_empty() {
                continue;
            }
            let tiles = &per_batch_tiles[b_idx];
            for &(local_s, out_s) in slots {
                for (w_id, win_buf) in
                    pack_tile_stream_deduped(tiles, local_s, tile_size, &region, window_size)
                {
                    if w_id >= start_win && w_id <= end_win {
                        table_slice[(w_id - start_win) as usize][out_s] = win_buf;
                    }
                }
            }
        }

        Ok(())
    }

    /// Reads all windows in `region` (with caller-requested `window_size`) for `sample_map`
    /// (`(store_sample_idx, output_slot)` pairs) into `out[w_idx][output_slot]`.
    pub fn read_macro_region_windows(
        &self,
        region: &MacroRegion,
        window_size: u32,
        sample_map: &[(usize, usize)],
        total_out_samples: usize,
    ) -> Result<Vec<Vec<PackedWindowBuffer>>> {
        let (start_win, end_win) = region.window_id_range();
        let num_windows = (end_win - start_win + 1) as usize;
        let mut out: Vec<Vec<PackedWindowBuffer>> = (0..num_windows)
            .map(|_| vec![PackedWindowBuffer::new(); total_out_samples])
            .collect();
        if sample_map.is_empty() || num_windows == 0 {
            return Ok(out);
        }

        let plan = self.plan_region_tiles(region, window_size, sample_map);
        let prefetched = self.read_planned_region_tiles(plan, None)?;
        self.decode_prefetched_into_table(prefetched, sample_map, &mut out)?;
        Ok(out)
    }

    /// Reads only tiles overlapping non-empty `per_window_dirty` intervals in `region`,
    /// returning `dirty_existing[w_idx][out_s]` aligned with `region.window_id_range()`.
    pub fn read_dirty_intervals(
        &self,
        region: &MacroRegion,
        window_size: u32,
        per_window_dirty: &[Vec<TargetInterval>],
        sample_map: &[(usize, usize)],
        total_out_samples: usize,
    ) -> Result<Vec<Vec<PackedWindowBuffer>>> {
        let (start_win, end_win) = region.window_id_range();
        let num_windows = (end_win - start_win + 1) as usize;
        let mut dirty_existing: Vec<Vec<PackedWindowBuffer>> = (0..num_windows)
            .map(|w_idx| {
                if per_window_dirty.get(w_idx).is_some_and(|v| !v.is_empty()) {
                    vec![PackedWindowBuffer::new(); total_out_samples]
                } else {
                    Vec::new()
                }
            })
            .collect();
        if sample_map.is_empty() {
            return Ok(dirty_existing);
        }

        let mut all_dirty: Vec<TargetInterval> = per_window_dirty
            .iter()
            .flat_map(|v| v.iter().copied())
            .collect();
        if all_dirty.is_empty() {
            return Ok(dirty_existing);
        }
        crate::index::TargetRegions::coalesce_in_place(&mut all_dirty);

        let tile_size = self.tile_size;
        let first_tile = (region.start - 1) / tile_size;
        let last_tile = (region.end - 1) / tile_size;
        let aligned_same_size = window_size == tile_size && ((region.start - 1) % tile_size == 0);
        let batch_to_slots = self.group_sample_map_by_batch(sample_map);
        let batch_masks = self.build_batch_sample_masks(&batch_to_slots);

        let mut needed_tiles: Vec<(u32, Vec<TargetInterval>)> = Vec::new();
        for t_id in first_tile..=last_tile {
            let t_start = t_id * tile_size + 1;
            let t_end = (t_id + 1) * tile_size;
            let tile_ivs: Vec<TargetInterval> = all_dirty
                .iter()
                .filter(|iv| iv.overlaps(t_start, t_end))
                .map(|iv| TargetInterval::new(iv.start.max(t_start), iv.end.min(t_end)))
                .collect();
            if !tile_ivs.is_empty() {
                needed_tiles.push((t_id, tile_ivs));
            }
        }

        let mut jobs: Vec<(usize, u32, TileIndexEntry, Vec<TargetInterval>)> = batch_to_slots
            .iter()
            .enumerate()
            .filter(|&(_, slots)| !slots.is_empty())
            .flat_map(|(b_idx, _)| {
                let batch = &self.batches[b_idx];
                let Some(&store_cid) = batch.contig_id_by_name.get(&region.contig_name) else {
                    return Vec::new();
                };
                needed_tiles
                    .iter()
                    .filter_map(|(t_id, ivs)| {
                        batch
                            .find_tile(store_cid, *t_id)
                            .map(|entry| (b_idx, *t_id, entry, ivs.clone()))
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        jobs.sort_unstable_by_key(|j| j.2.file_offset);
        let evict_spans: Vec<(u64, u32)> = jobs
            .iter()
            .map(|j| (j.2.file_offset, j.2.compressed_len))
            .collect();

        let decoded: Vec<(usize, u32, Vec<PackedWindowBuffer>)> = jobs
            .into_par_iter()
            .with_max_len(1)
            .map(
                |(b_idx, tile_id, entry, ivs)| -> Result<(usize, u32, Vec<PackedWindowBuffer>)> {
                    let batch = &self.batches[b_idx];
                    let mut blob = vec![0u8; entry.compressed_len as usize];
                    pread_exact(&self.file, entry.file_offset, &mut blob)?;
                    let tile_start = tile_id * tile_size + 1;
                    let bufs = decode_tile_blob(
                        &blob,
                        batch.num_samples,
                        tile_start,
                        batch.codec,
                        Some(&ivs),
                        batch_masks[b_idx].as_deref(),
                    )?;
                    Ok((b_idx, tile_id, bufs))
                },
            )
            .collect::<Result<Vec<_>>>()?;
        evict_read_tile_ranges(&self.file, &evict_spans);

        if aligned_same_size {
            for (b_idx, tile_id, mut bufs) in decoded {
                let w_idx = (tile_id - first_tile) as usize;
                if dirty_existing[w_idx].is_empty() {
                    continue;
                }
                for &(local_s, out_s) in &batch_to_slots[b_idx] {
                    dirty_existing[w_idx][out_s] = std::mem::take(&mut bufs[local_s]);
                }
            }
            return Ok(dirty_existing);
        }

        // General re-windowing path for dirty intervals when window_size != tile_size
        let mut per_batch_tiles: Vec<Vec<(u32, Vec<PackedWindowBuffer>)>> =
            vec![Vec::new(); self.batches.len()];
        for (b_idx, tile_id, bufs) in decoded {
            per_batch_tiles[b_idx].push((tile_id, bufs));
        }
        for batch_tiles in &mut per_batch_tiles {
            batch_tiles.sort_by_key(|(t_id, _)| *t_id);
        }
        for (b_idx, slots) in batch_to_slots.iter().enumerate() {
            if slots.is_empty() || per_batch_tiles[b_idx].is_empty() {
                continue;
            }
            let tiles = &per_batch_tiles[b_idx];
            for &(local_s, out_s) in slots {
                for (w_id, win_buf) in
                    pack_tile_stream_deduped(tiles, local_s, tile_size, region, window_size)
                {
                    if w_id >= start_win && w_id <= end_win {
                        let w_idx = (w_id - start_win) as usize;
                        if !dirty_existing[w_idx].is_empty() {
                            dirty_existing[w_idx][out_s] = win_buf;
                        }
                    }
                }
            }
        }

        Ok(dirty_existing)
    }

    /// Reads and decodes native `.glst` tiles overlapping `region` for `sample_map`
    /// (`(store_sample_idx, out_slot)`), returning `(tile_id, per_out_sample_buffers)` in ascending
    /// `tile_id` order without re-windowing.
    pub fn read_region_tiles_selected(
        &self,
        region: &MacroRegion,
        sample_map: &[(usize, usize)],
        total_out_samples: usize,
    ) -> Result<Vec<(u32, Vec<PackedWindowBuffer>)>> {
        if sample_map.is_empty() || total_out_samples == 0 {
            return Ok(Vec::new());
        }
        let tile_size = self.tile_size;
        let plan = self.plan_region_tiles(region, tile_size, sample_map);
        if plan.jobs.is_empty() {
            return Ok(Vec::new());
        }
        let prefetched = self.read_planned_region_tiles(plan, None)?;
        let PrefetchedRegionTiles {
            plan, chunk_bufs, ..
        } = prefetched;

        let batch_to_slots = self.group_sample_map_by_batch(sample_map);
        let batch_masks = self.build_batch_sample_masks(&batch_to_slots);
        let decoded_tiles = self.decode_planned_tiles(
            plan.jobs,
            &plan.chunks,
            &chunk_bufs,
            &batch_masks,
            plan.region.target_intervals.as_deref(),
        )?;
        drop(chunk_bufs);

        let mut by_tile: BTreeMap<u32, Vec<PackedWindowBuffer>> = BTreeMap::new();
        for (b_idx, tile_id, mut bufs) in decoded_tiles {
            let out_slots = by_tile
                .entry(tile_id)
                .or_insert_with(|| vec![PackedWindowBuffer::new(); total_out_samples]);
            for &(local_s, out_s) in &batch_to_slots[b_idx] {
                out_slots[out_s] = std::mem::take(&mut bufs[local_s]);
            }
        }

        Ok(by_tile.into_iter().collect())
    }

    fn decode_planned_tiles(
        &self,
        jobs: Vec<(usize, u32, TileIndexEntry)>,
        chunks: &[CoalescedReadChunk],
        chunk_bufs: &[Vec<u8>],
        batch_masks: &[Option<Vec<bool>>],
        filter_intervals: Option<&[TargetInterval]>,
    ) -> Result<Vec<(usize, u32, Vec<PackedWindowBuffer>)>> {
        let mut job_slices = vec![(0usize, 0usize, 0usize); jobs.len()];
        for (chunk_idx, chunk) in chunks.iter().enumerate() {
            for &(job_idx, rel_off, len) in &chunk.slices {
                job_slices[job_idx] = (chunk_idx, rel_off, len);
            }
        }

        let tile_size = self.tile_size;
        jobs.into_par_iter()
            .with_max_len(1)
            .enumerate()
            .map(
                |(job_idx, (b_idx, tile_id, _entry))| -> Result<(usize, u32, Vec<PackedWindowBuffer>)> {
                    let (chunk_idx, rel_off, len) = job_slices[job_idx];
                    let blob = &chunk_bufs[chunk_idx][rel_off..rel_off + len];
                    let batch = &self.batches[b_idx];
                    let tile_start = tile_id * tile_size + 1;
                    let bufs = decode_tile_blob(
                        blob,
                        batch.num_samples,
                        tile_start,
                        batch.codec,
                        filter_intervals,
                        batch_masks[b_idx].as_deref(),
                    )?;
                    Ok((b_idx, tile_id, bufs))
                },
            )
            .collect()
    }

    fn build_batch_sample_masks(
        &self,
        batch_to_slots: &[Vec<(usize, usize)>],
    ) -> Vec<Option<Vec<bool>>> {
        batch_to_slots
            .iter()
            .enumerate()
            .map(|(b_idx, slots)| {
                let n = self.batches[b_idx].num_samples;
                if slots.is_empty() || slots.len() >= n {
                    None
                } else {
                    let mut mask = vec![false; n];
                    for &(local_s, _) in slots {
                        if local_s < n {
                            mask[local_s] = true;
                        }
                    }
                    Some(mask)
                }
            })
            .collect()
    }

    fn group_sample_map_by_batch(&self, sample_map: &[(usize, usize)]) -> Vec<Vec<(usize, usize)>> {
        let mut grouped = vec![Vec::new(); self.batches.len()];
        for &(store_s, out_s) in sample_map {
            if let Some(&(b_idx, local_s)) = self.sample_to_batch.get(store_s) {
                grouped[b_idx].push((local_s, out_s));
            }
        }
        grouped
    }
}

/// Re-packs decoded `.glst` tiles into caller windows, deduplicating tile-spanning variants
/// only when they were already emitted from an earlier tile present in `tiles`.
fn pack_tile_stream_deduped(
    tiles: &[(u32, Vec<PackedWindowBuffer>)],
    local_s: usize,
    tile_size: u32,
    region: &MacroRegion,
    window_size: u32,
) -> Vec<(u32, PackedWindowBuffer)> {
    let mut packer = RegionWindowPacker::new(region.start, region.end, window_size);
    let mut pushed_spanning: HashSet<(u32, u32)> = HashSet::new();
    for &(tile_id, ref bufs) in tiles {
        let tile_start = tile_id * tile_size + 1;
        let tile_end = (tile_id + 1) * tile_size;
        let buf = &bufs[local_s];
        for &rb in &buf.ref_blocks {
            packer.push_ref_block(rb);
        }
        for v in &buf.variants {
            if v.pos < tile_start && pushed_spanning.contains(&(v.pos, v.end_pos())) {
                continue;
            }
            if v.end_pos() > tile_end {
                pushed_spanning.insert((v.pos, v.end_pos()));
            }
            packer.push_variant(v.clone());
        }
    }
    packer.into_non_empty_windows()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compact_slice;
    use crate::schema::{REF_FLAG_HAPLOID, REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT, REF_FLAG_PHASED};

    fn make_sample_input(name: &str, dv_ver: &str, raw_headers: bool) -> StoreSampleInput {
        let mut prov = SampleCallerProvenance::default();
        prov.insert("DeepVariant_version".to_string(), dv_ver.to_string());
        prov.insert("reference".to_string(), "test.fa".to_string());
        let raw_header_lines = if raw_headers {
            Some(vec![
                "##fileformat=VCFv4.2".to_string(),
                format!("##DeepVariant_version={dv_ver}"),
                "##contig=<ID=chr1,length=500000>".to_string(),
                format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}"),
            ])
        } else {
            None
        };
        StoreSampleInput {
            sample_name: name.to_string(),
            provenance: prov,
            raw_header_lines,
        }
    }

    fn sample_window_fixture(seed: u32) -> PackedWindowBuffer {
        let mut buf = PackedWindowBuffer::new();
        buf.ref_blocks.push(RefBlock::new_with_pl00(
            1,
            500,
            32,
            28,
            0,
            60,
            900,
            60,
            REF_FLAG_HAS_GQ,
            FilterStatus::Pass,
            None,
        ));
        // Gap + non-zero pl_00 + PS + phased
        buf.ref_blocks.push(RefBlock::new_with_pl00(
            520,
            999,
            18,
            18,
            12,
            0,
            400,
            45,
            REF_FLAG_HAS_GQ | REF_FLAG_PHASED,
            FilterStatus::LowQual,
            Some(500 + seed),
        ));
        // Missing haploid RefBlock
        buf.ref_blocks.push(RefBlock::new(
            1000,
            1200,
            0,
            0,
            0,
            0,
            REF_FLAG_MISSING_GT | REF_FLAG_HAPLOID,
        ));

        buf.variants.push(VariantRecord::from_parts(501, 42.5, FilterStatus::Pass, AlleleBytes::from_slice(b"A"), compact_slice![AlleleBytes::from_slice(b"G")], CompactSlice::from_slice(&[14, 16, 0]), CompactSlice::from_slice(&[0.533]), CompactSlice::from_slice(&[45, 0, 50, 99, 99, 99]), [GenotypeAllele::allele(0), GenotypeAllele::allele(1)], true, 42, 30, None, Some(500 + seed)));
        // Haploid spanning-style deletion with missing alt & min_dp
        buf.variants.push(VariantRecord::from_parts(1005, 15.25, FilterStatus::RefCall, AlleleBytes::from_slice(b"ATG"), compact_slice![AlleleBytes::from_slice(b"A")], CompactSlice::from_slice(&[0, 12]), CompactSlice::from_slice(&[1.0]), CompactSlice::from_slice(&[120, 0, 99]), [GenotypeAllele::allele(1), GenotypeAllele::NONE], false, 15, 12, Some(10), None));
        buf
    }

    #[test]
    fn test_store_roundtrip_embedded_and_external_and_append() {
        for (external_index, include_raw_headers, compression_level) in [
            (false, true, 4),
            (true, true, 4),
            (false, false, 0),
            (false, true, 6),
        ] {
            let tmp = tempfile::tempdir().unwrap();
            let store_path = tmp.path().join("cohort.glst");
            let contigs = vec![
                ContigInfo {
                    id: 0,
                    name: "chr1".to_string(),
                    length: Some(250_000),
                },
                ContigInfo {
                    id: 1,
                    name: "chr2".to_string(),
                    length: Some(100_000),
                },
            ];
            let s_inputs = vec![
                make_sample_input("S0", "1.10.0", include_raw_headers),
                make_sample_input("S1", "1.10.0", include_raw_headers),
                make_sample_input("S2", "1.9.0", include_raw_headers),
            ];
            let opts = StoreOptions {
                batch_size: 2, // forces 2 logical batches inside single file
                compression_level,
                include_raw_headers,
                external_index,
            };

            let mut writer =
                StoreWriter::create(&store_path, &contigs, &s_inputs, 100_000, opts).unwrap();

            let row0 = vec![
                sample_window_fixture(1),
                sample_window_fixture(2),
                PackedWindowBuffer::new(),
            ];
            let mut row1 = vec![
                PackedWindowBuffer::new(),
                sample_window_fixture(3),
                sample_window_fixture(4),
            ];
            // Offset positions into window 1 (100_001..=200_000) and include spanning deletion starting before tile_start
            for buf in &mut row1 {
                for rb in &mut buf.ref_blocks {
                    rb.start += 100_000;
                    rb.end += 100_000;
                }
                for v in &mut buf.variants {
                    v.pos += 100_000;
                }
            }
            row1[2].variants.insert(
                0,
                VariantRecord::from_parts(99_998, 30.0, FilterStatus::Pass, AlleleBytes::from_slice(b"ACGTAC"), compact_slice![AlleleBytes::from_slice(b"A")], CompactSlice::from_slice(&[10, 10]), CompactSlice::from_slice(&[0.5]), CompactSlice::from_slice(&[30, 0, 30]), [GenotypeAllele::allele(0), GenotypeAllele::allele(1)], false, 30, 20, None, None),
            );

            writer
                .write_window_tiles(
                    &[(0, 0, 1), (0, 1, 100_001)],
                    &[row0.clone(), row1.clone()],
                )
                .unwrap();
            let stats = writer.finish().unwrap();
            assert_eq!(stats.batches_written, 2);
            assert!(store_path.is_file());
            assert_eq!(external_index_path(&store_path).exists(), external_index);

            let wave0_bytes = fs::read(&store_path).unwrap();
            assert_eq!(&wave0_bytes[0..16], GLST_MAGIC);
            assert_eq!(&wave0_bytes[wave0_bytes.len() - 8..], GLST_END_MAGIC);
            let reader0 = StoreReader::open(&store_path).unwrap();
            assert_eq!(reader0.format_name(), "ornatus");
            assert_eq!(reader0.prev_trailer_offset(), 0);
            drop(reader0);

            // Append S3 in-place (existing Wave 0 prefix bytes must remain untouched)
            let s3 = vec![make_sample_input("S3", "1.10.0", include_raw_headers)];
            let mut appender =
                StoreWriter::open_for_append(&store_path, &contigs, &s3, 100_000, opts).unwrap();
            let row0_new = vec![sample_window_fixture(9)];
            appender.write_window_tiles(&[(0, 0, 1)], &[row0_new.clone()]).unwrap();
            appender.finish().unwrap();

            let wave1_bytes = fs::read(&store_path).unwrap();
            assert_eq!(&wave1_bytes[..wave0_bytes.len()], &wave0_bytes[..]);

            let reader = StoreReader::open(&store_path).unwrap();
            assert_eq!(reader.format_name(), "ornatus");
            assert_eq!(
                reader.prev_trailer_offset(),
                wave0_bytes.len() as u64 - TRAILER_SIZE as u64
            );
            assert_eq!(reader.num_samples(), 4);
            assert_eq!(reader.sample_names(), &["S0", "S1", "S2", "S3"]);
            assert!(reader.has_contig_data("chr1"));
            assert!(!reader.has_contig_data("chr2"));
            if include_raw_headers {
                let hdr3 = reader.export_sample_raw_header(3).unwrap();
                assert!(hdr3.last().unwrap().ends_with("\tS3"));
            } else {
                assert!(reader.export_sample_raw_header(0).is_none());
            }

            let region = MacroRegion {
                contig_id: 0,
                contig_name: "chr1".to_string(),
                start: 1,
                end: 200_000,
                window_size: 100_000,
                target_intervals: None,
            };
            let smap: Vec<(usize, usize)> = (0..4).map(|i| (i, i)).collect();
            let loaded = reader
                .read_macro_region_windows(&region, 100_000, &smap, 4)
                .unwrap();
            assert_eq!(loaded[0][0], row0[0]);
            assert_eq!(loaded[0][1], row0[1]);
            assert_eq!(loaded[0][2], row0[2]);
            assert_eq!(loaded[0][3], row0_new[0]);
            assert_eq!(loaded[1][1], row1[1]);
            assert_eq!(loaded[1][2], row1[2]);

            // Dirty-interval filtered decode at pos 525..530 in win 0 only
            let per_win_dirty = vec![vec![TargetInterval::new(525, 530)], Vec::new()];
            let dirty = reader
                .read_dirty_intervals(&region, 100_000, &per_win_dirty, &smap, 4)
                .unwrap();
            assert_eq!(dirty[0][0].ref_blocks, vec![row0[0].ref_blocks[1]]);
            assert!(dirty[0][0].variants.is_empty());
            assert!(dirty[1].is_empty());

            // Sub-window re-tiling (100k -> 50k)
            let region_50k = MacroRegion {
                contig_id: 0,
                contig_name: "chr1".to_string(),
                start: 1,
                end: 200_000,
                window_size: 50_000,
                target_intervals: None,
            };
            let loaded_50k = reader
                .read_macro_region_windows(&region_50k, 50_000, &smap, 4)
                .unwrap();
            assert_eq!(loaded_50k.len(), 4);
            // Variant at 99_998 (ref len 6 -> ends 100_003) spans win 1 (50_001..100_000) and win 2 (100_001..150_000)
            assert_eq!(loaded_50k[1][2].variants.len(), 1);
            assert_eq!(loaded_50k[2][2].variants[0].pos, 99_998);

            // Larger window re-tiling (100k -> 200k) must deduplicate spanning variants across tiles
            let region_200k = MacroRegion {
                contig_id: 0,
                contig_name: "chr1".to_string(),
                start: 1,
                end: 200_000,
                window_size: 200_000,
                target_intervals: None,
            };
            let loaded_200k = reader
                .read_macro_region_windows(&region_200k, 200_000, &smap, 4)
                .unwrap();
            assert_eq!(loaded_200k.len(), 1);
            assert_eq!(
                loaded_200k[0][2]
                    .variants
                    .iter()
                    .filter(|v| v.pos == 99_998)
                    .count(),
                1
            );

            // Copy-to-new-file append: clone cohort.glst -> cohort_v2.glst and add S4
            let store_v2_path = tmp.path().join("cohort_v2.glst");
            let s4 = vec![make_sample_input("S4", "1.10.0", include_raw_headers)];
            let row0_s4 = vec![sample_window_fixture(17)];
            let mut clone_appender = StoreWriter::clone_and_open_for_append(
                &store_path,
                &store_v2_path,
                &contigs,
                &s4,
                100_000,
                opts,
            )
            .unwrap();
            clone_appender
                .write_window_tiles(&[(0, 0, 1)], &[row0_s4.clone()])
                .unwrap();
            clone_appender.finish().unwrap();

            assert_eq!(StoreReader::open(&store_path).unwrap().num_samples(), 4);
            let reader_v2 = StoreReader::open(&store_v2_path).unwrap();
            assert_eq!(reader_v2.num_samples(), 5);
            assert_eq!(reader_v2.sample_names(), &["S0", "S1", "S2", "S3", "S4"]);
            if include_raw_headers {
                let hdr4 = reader_v2.export_sample_raw_header(4).unwrap();
                assert!(hdr4.last().unwrap().ends_with("\tS4"));
            }
            let smap5: Vec<(usize, usize)> = (0..5).map(|i| (i, i)).collect();
            let loaded_v2 = reader_v2
                .read_macro_region_windows(&region, 100_000, &smap5, 5)
                .unwrap();
            assert_eq!(loaded_v2[0][0], row0[0]);
            assert_eq!(loaded_v2[0][3], row0_new[0]);
            assert_eq!(loaded_v2[0][4], row0_s4[0]);
        }
    }

    #[test]
    fn test_store_corrupt_crc_and_bad_magic_rejected() {
        let tmp = tempfile::tempdir().unwrap();
        let store_path = tmp.path().join("corrupt.glst");
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(100_000),
        }];
        let s_inputs = vec![make_sample_input("S0", "1.10.0", true)];
        let mut writer = StoreWriter::create(
            &store_path,
            &contigs,
            &s_inputs,
            100_000,
            StoreOptions::default(),
        )
        .unwrap();
        writer
            .write_window_tiles(&[(0, 0, 1)], &[vec![sample_window_fixture(1)]])
            .unwrap();
        writer.finish().unwrap();

        // Directory path must be rejected cleanly
        let dir_err = StoreReader::open(tmp.path()).err().unwrap().to_string();
        assert!(dir_err.contains("ornatus"));

        // Corrupt a byte inside the compressed batch header
        let orig = fs::read(&store_path).unwrap();
        let mut bad_crc = orig.clone();
        bad_crc[PREAMBLE_SIZE + 1] ^= 0xFF;
        fs::write(&store_path, &bad_crc).unwrap();
        assert!(StoreReader::open(&store_path).is_err());

        // Incompatible format magic tag (e.g., future "GLST:homarus") reports clear error
        let mut bad_magic = orig;
        bad_magic[..16].copy_from_slice(b"GLST:homarus\0\0\0\0");
        fs::write(&store_path, &bad_magic).unwrap();
        let err = StoreReader::open(&store_path).err().unwrap().to_string();
        assert!(err.contains("homarus") && err.contains("ornatus"));
    }

    #[test]
    fn test_async_store_writer_and_slice_encoder_parity() {
        let tmp = tempfile::tempdir().unwrap();
        let sync_path = tmp.path().join("sync.glst");
        let async_path = tmp.path().join("async.glst");
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(250_000),
        }];
        let s_inputs = vec![
            make_sample_input("S0", "1.10.0", true),
            make_sample_input("S1", "1.10.0", true),
            make_sample_input("S2", "1.10.0", true),
        ];
        let opts = StoreOptions {
            batch_size: 2,
            compression_level: 4,
            include_raw_headers: true,
            external_index: false,
        };

        let row0 = vec![
            sample_window_fixture(1),
            sample_window_fixture(2),
            sample_window_fixture(3),
        ];
        let mut sync_w = StoreWriter::create(&sync_path, &contigs, &s_inputs, 100_000, opts).unwrap();
        sync_w.write_window_tiles(&[(0, 0, 1)], &[row0.clone()]).unwrap();
        sync_w.finish().unwrap();

        // Also prepend a dummy column before S0..S2 to exercise encode_window_tiles_slice(.., sample_start = 1)
        let mut padded_row0 = vec![sample_window_fixture(99)];
        padded_row0.extend(row0.clone());
        let async_w = StoreWriter::create(&async_path, &contigs, &s_inputs, 100_000, opts).unwrap();
        let st = AsyncStoreWriter::spawn(async_w, ASYNC_STORE_WRITER_QUEUE_DEPTH).unwrap();
        let encoded = st
            .encoder()
            .encode_window_tiles_slice(&[(0, 0, 1)], &[padded_row0], 1)
            .unwrap();
        let (ok, _, _, _) = st.send(encoded).unwrap();
        assert!(ok);
        st.finish().unwrap();

        let r_sync = StoreReader::open(&sync_path).unwrap();
        let r_async = StoreReader::open(&async_path).unwrap();
        assert_eq!(r_sync.sample_names(), r_async.sample_names());
        assert_eq!(
            r_sync.export_sample_raw_header(1),
            r_async.export_sample_raw_header(1)
        );
        let region = MacroRegion {
            contig_id: 0,
            contig_name: "chr1".to_string(),
            start: 1,
            end: 100_000,
            window_size: 100_000,
            target_intervals: None,
        };
        let smap: Vec<(usize, usize)> = (0..3).map(|i| (i, i)).collect();
        assert_eq!(
            r_sync
                .read_macro_region_windows(&region, 100_000, &smap, 3)
                .unwrap(),
            r_async
                .read_macro_region_windows(&region, 100_000, &smap, 3)
                .unwrap()
        );
    }

    #[test]
    fn test_coalesce_evict_ranges_interior_4k_alignment() {
        // Empty and zero-len spans produce nothing
        assert!(coalesce_evict_ranges(&[]).is_empty());
        assert!(coalesce_evict_ranges(&[(100, 0), (500, 1000)]).is_empty());

        // Single small interior span (< 1 full page) aligns inward to empty
        assert!(coalesce_evict_ranges(&[(100, 5000)]).is_empty());

        // Contiguous/within-gap spans merge and evict only full interior 4 KiB pages
        let spans = vec![
            (100, 5000),  // 100..5100
            (6000, 7000), // gap 900 <= 4096 -> merges to 100..13000 -> interior 4096..12288
            (30_000, 1000), // separate, < 1 full interior page (32768 > 28672) -> dropped
            (40_000, 20_000), // 40000..60000 -> interior 40960..57344
        ];
        assert_eq!(
            coalesce_evict_ranges(&spans),
            vec![(4096, 8192), (40960, 16384)]
        );
    }

    #[test]
    fn test_coalesced_prefetch_and_decode_into_table_parity() {
        let tmp = tempfile::tempdir().unwrap();
        let store_path = tmp.path().join("prefetch.glst");
        let contigs = vec![
            ContigInfo {
                id: 0,
                name: "chr1".to_string(),
                length: Some(300_000),
            },
            ContigInfo {
                id: 1,
                name: "chr2".to_string(),
                length: Some(200_000),
            },
        ];
        let s_inputs = vec![
            make_sample_input("S0", "1.10.0", false),
            make_sample_input("S1", "1.10.0", false),
            make_sample_input("S2", "1.10.0", false),
        ];
        let opts = StoreOptions {
            batch_size: 2, // 2 contiguous interleaved batches per window
            compression_level: 2,
            include_raw_headers: false,
            external_index: false,
        };
        let mut w = StoreWriter::create(&store_path, &contigs, &s_inputs, 100_000, opts).unwrap();
        let row0 = vec![
            sample_window_fixture(1),
            sample_window_fixture(2),
            sample_window_fixture(3),
        ];
        let mut row1 = row0.clone();
        for buf in &mut row1 {
            for rb in &mut buf.ref_blocks {
                rb.start += 100_000;
                rb.end += 100_000;
            }
            for v in &mut buf.variants {
                v.pos += 100_000;
            }
        }
        w.write_window_tiles(
            &[(0, 0, 1), (0, 1, 100_001), (1, 0, 1)],
            &[row0.clone(), row1.clone(), row0.clone()],
        )
        .unwrap();
        w.finish().unwrap();

        let reader = StoreReader::open(&store_path).unwrap();
        let io_pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        let smap: Vec<(usize, usize)> = (0..3).map(|i| (i, i)).collect();

        for (win_sz, c_name, cid, end) in [
            (100_000, "chr1", 0u16, 200_000u32),
            (50_000, "chr1", 0u16, 200_000u32),
            (200_000, "chr1", 0u16, 200_000u32),
            (100_000, "chr2", 1u16, 100_000u32),
        ] {
            let reg = MacroRegion {
                contig_id: cid,
                contig_name: c_name.to_string(),
                start: 1,
                end,
                window_size: win_sz,
                target_intervals: None,
            };
            let plan = reader.plan_region_tiles(&reg, win_sz, &smap);
            assert!(
                !plan.chunks.is_empty() && plan.chunks.len() <= plan.jobs.len(),
                "expected contiguous coalescing (chunks={}, jobs={})",
                plan.chunks.len(),
                plan.jobs.len()
            );
            let pf = reader
                .read_planned_region_tiles(plan, Some(&io_pool))
                .unwrap();
            assert!(pf.read_bytes > 0);
            assert!(pf.read_calls > 0);
            assert!(pf.pread_ns > 0);
            let (sw, ew) = reg.window_id_range();
            let n_win = (ew - sw + 1) as usize;
            let mut table: Vec<Vec<PackedWindowBuffer>> = (0..n_win)
                .map(|_| vec![PackedWindowBuffer::new(); 4]) // 3 store + 1 extra sample slot
                .collect();
            reader
                .decode_prefetched_into_table(pf, &smap, &mut table)
                .unwrap();

            let expected = reader
                .read_macro_region_windows(&reg, win_sz, &smap, 3)
                .unwrap();
            for w_idx in 0..n_win {
                assert_eq!(&table[w_idx][..3], &expected[w_idx][..]);
            }
        }
    }

    #[test]
    fn test_recommended_store_prefetch_depth_tiers() {
        const GIB: u64 = 1024 * 1024 * 1024;
        assert_eq!(recommended_store_prefetch_depth(None), 4);
        assert_eq!(recommended_store_prefetch_depth(Some(4 * GIB)), 1);
        assert_eq!(recommended_store_prefetch_depth(Some(12 * GIB)), 2);
        assert_eq!(recommended_store_prefetch_depth(Some(32 * GIB)), 4);
    }

    #[test]
    fn test_async_store_writer_drop_aborts_and_truncates_inplace_append() {
        let tmp = tempfile::tempdir().unwrap();
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(200_000),
        }];
        let s0 = vec![make_sample_input("S0", "1.10.0", false)];
        let s1 = vec![make_sample_input("S1", "1.10.0", false)];
        let base_row = vec![sample_window_fixture(1)];

        for external_index in [false, true] {
            let store_path = tmp.path().join(format!("abort_{external_index}.glst"));
            let opts = StoreOptions {
                batch_size: 1,
                compression_level: 2,
                include_raw_headers: false,
                external_index,
            };
            let mut w =
                StoreWriter::create(&store_path, &contigs, &s0, 100_000, opts).unwrap();
            w.write_window_tiles(&[(0, 0, 1)], std::slice::from_ref(&base_row))
                .unwrap();
            w.finish().unwrap();

            let base_len = fs::metadata(&store_path).unwrap().len();
            let base_idx_bytes = if external_index {
                Some(fs::read(external_index_path(&store_path)).unwrap())
            } else {
                None
            };

            let appender =
                StoreWriter::open_for_append(&store_path, &contigs, &s1, 100_000, opts).unwrap();
            let async_wr = AsyncStoreWriter::spawn(appender, 2).unwrap();
            let batch = async_wr
                .encoder()
                .encode_window_tiles(&[(0, 0, 1)], std::slice::from_ref(&base_row))
                .unwrap();
            let (ok, _, _, _) = async_wr.send(batch).unwrap();
            assert!(ok);
            // Drop without finish(): must abort and truncate back to base_len without committing S1.
            drop(async_wr);

            assert_eq!(fs::metadata(&store_path).unwrap().len(), base_len);
            if let Some(orig_idx) = base_idx_bytes {
                assert_eq!(fs::read(external_index_path(&store_path)).unwrap(), orig_idx);
            }
            let r = StoreReader::open(&store_path).unwrap();
            assert_eq!(r.num_samples(), 1);
            assert_eq!(r.sample_names(), &["S0".to_string()]);
        }
    }

    #[test]
    fn test_tile_spanning_variant_preserved_when_prior_tile_skipped_and_rewindowed() {
        let tmp = tempfile::tempdir().unwrap();
        let store_path = tmp.path().join("spanning.glst");
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr20".to_string(),
            length: Some(300_000),
        }];
        let samples = vec![make_sample_input("HG002", "1.10.0", false)];

        // Large RefCall deletion starting at 98_000 in tile 0 and spanning through tile 1 into 202_000 (tile 2).
        let spanning_var = VariantRecord::from_parts(98_000, 0.0, FilterStatus::RefCall, AlleleBytes::from_slice(&vec![b'A'; 105_000]), compact_slice![AlleleBytes::from_slice(b"A")], compact_slice![25, 0], compact_slice![0.0], compact_slice![0, 30, 300, 30, 300, 300], [GenotypeAllele::allele(0), GenotypeAllele::allele(0)], false, 30, 25, Some(25), None);

        let mut packer = RegionWindowPacker::new(1, 300_000, 100_000);
        packer.push_variant(spanning_var.clone());
        let packed = packer.into_non_empty_windows();
        assert_eq!(packed.len(), 3, "variant should span tiles 0, 1, and 2");

        let mut w =
            StoreWriter::create(&store_path, &contigs, &samples, 100_000, StoreOptions::default())
                .unwrap();
        let slots: Vec<(u16, u32, u32)> = packed
            .iter()
            .map(|(w_id, _)| (0u16, *w_id, *w_id * 100_000 + 1))
            .collect();
        let rows: Vec<Vec<PackedWindowBuffer>> = packed.into_iter().map(|(_, b)| vec![b]).collect();
        w.write_window_tiles(&slots, &rows).unwrap();
        w.finish().unwrap();

        let reader = StoreReader::open(&store_path).unwrap();
        let smap = vec![(0usize, 0usize)];

        // 1. Full region re-windowed to 50 kb: spanning variant appears in window 1 (50_001..100_000) and stays deduped across windows 2..4 (via packer) without duplicating across tiles.
        let full_reg = MacroRegion {
            contig_id: 0,
            contig_name: "chr20".to_string(),
            start: 1,
            end: 300_000,
            window_size: 50_000,
            target_intervals: None,
        };
        let full_wins = reader
            .read_macro_region_windows(&full_reg, 50_000, &smap, 1)
            .unwrap();
        // Window idx 1 (50_001..100_000) through idx 4 (200_001..250_000) each carry 1 copy (from tile boundary split into 50kb windows)
        for w_idx in 1..=4 {
            assert_eq!(
                full_wins[w_idx][0].variants.len(),
                1,
                "expected 1 spanning variant in 50kb window {w_idx}"
            );
            assert_eq!(full_wins[w_idx][0].variants[0].pos, 98_000);
        }

        // 2. read_dirty_intervals with window_size=50_000 and dirty only in tile 1 (150_001..200_000, 50kb window 3):
        // Tile 0 is skipped (clean!), tile 1 is loaded; spanning variant MUST still be present in window 3!
        let dirty_wins = reader
            .read_dirty_intervals(
                &full_reg,
                50_000,
                &[Vec::new(), Vec::new(), Vec::new(), vec![TargetInterval::new(160_000, 160_000)], Vec::new(), Vec::new()],
                &smap,
                1,
            )
            .unwrap();
        assert_eq!(dirty_wins[3][0].variants.len(), 1);
        assert_eq!(dirty_wins[3][0].variants[0].pos, 98_000);

        // 3. decode_prefetched_into_table with target_intervals skipping tile 0 (tiles 1 & 2 loaded):
        // Must preserve spanning variant in windows covering tile 1 & 2 and NOT drop or duplicate it!
        let targeted_reg = MacroRegion {
            contig_id: 0,
            contig_name: "chr20".to_string(),
            start: 1,
            end: 300_000,
            window_size: 50_000,
            target_intervals: Some(vec![TargetInterval::new(160_000, 202_500)]),
        };
        let plan = reader.plan_region_tiles(&targeted_reg, 50_000, &smap);
        assert_eq!(plan.jobs.iter().filter(|j| j.1 == 0).count(), 0, "tile 0 should be skipped by -r");
        let pf = reader.read_planned_region_tiles(plan, None).unwrap();
        let mut table: Vec<Vec<PackedWindowBuffer>> = (0..6)
            .map(|_| vec![PackedWindowBuffer::new()])
            .collect();
        reader
            .decode_prefetched_into_table(pf, &smap, &mut table)
            .unwrap();
        for w_idx in 2..=4 {
            assert_eq!(
                table[w_idx][0].variants.len(),
                1,
                "targeted decode_prefetched_into_table window {w_idx} must contain exactly 1 spanning variant"
            );
            assert_eq!(table[w_idx][0].variants[0].pos, 98_000);
        }
    }

    #[test]
    fn test_read_region_tiles_selected_partial_batch_and_intervals() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("selected.glst");
        let contigs = vec![ContigInfo {
            id: 0,
            name: "chr1".to_string(),
            length: Some(300_000),
        }];
        let samples = vec![
            make_sample_input("S0", "1.10.0", false),
            make_sample_input("S1", "1.10.0", false),
            make_sample_input("S2", "1.10.0", false),
            make_sample_input("S3", "1.10.0", false),
        ];
        let mut w = StoreWriter::create(
            &path,
            &contigs,
            &samples,
            100_000,
            StoreOptions {
                batch_size: 4,
                compression_level: 2,
                include_raw_headers: false,
                external_index: false,
            },
        )
        .unwrap();

        let make_var = |pos: u32| VariantRecord::from_parts(pos, 45.0, FilterStatus::Pass, AlleleBytes::from_slice(b"A"), compact_slice![AlleleBytes::from_slice(b"G")], CompactSlice::from_slice(&[12, 13, 0]), CompactSlice::from_slice(&[0.52, 0.0]), CompactSlice::from_slice(&[300, 0, 290, 350, 340, 900]), [GenotypeAllele::allele(0), GenotypeAllele::allele(1)], false, 40, 25, Some(20), Some(pos));

        let mut b0 = PackedWindowBuffer::new();
        b0.ref_blocks
            .push(RefBlock::new_full(1, 5_000, 30, 25, 60, 600, 50, 0, FilterStatus::Pass, None));
        b0.variants.push(make_var(5_001));

        let mut b1 = PackedWindowBuffer::new();
        b1.ref_blocks
            .push(RefBlock::new_full(1, 10_000, 32, 26, 62, 620, 52, 0, FilterStatus::Pass, Some(1)));
        b1.variants.push(make_var(10_001));

        let mut b2 = PackedWindowBuffer::new();
        b2.ref_blocks
            .push(RefBlock::new_full(1, 20_000, 28, 22, 58, 580, 48, 0, FilterStatus::RefCall, None));
        b2.variants.push(make_var(20_001));

        let mut b3 = PackedWindowBuffer::new();
        b3.ref_blocks
            .push(RefBlock::new_full(1, 30_000, 35, 30, 70, 700, 55, 0, FilterStatus::Pass, None));
        b3.variants.push(make_var(30_001));

        w.write_window_tiles(
            &[(0, 0, 1)],
            &[vec![b0.clone(), b1.clone(), b2.clone(), b3.clone()]],
        )
        .unwrap();
        w.finish().unwrap();

        let reader = StoreReader::open(&path).unwrap();
        let full_reg = MacroRegion {
            contig_id: 0,
            contig_name: "chr1".to_string(),
            start: 1,
            end: 100_000,
            window_size: 100_000,
            target_intervals: None,
        };

        // Pick first (S0), middle (S1), and last (S3) in various combinations
        for subset in [vec![(0, 0)], vec![(1, 0)], vec![(3, 0)], vec![(0, 0), (3, 1)]] {
            let expected: [&PackedWindowBuffer; 4] = [&b0, &b1, &b2, &b3];
            let tiles = reader
                .read_region_tiles_selected(&full_reg, &subset, subset.len())
                .unwrap();
            assert_eq!(tiles.len(), 1);
            assert_eq!(tiles[0].0, 0);
            for &(store_s, slot) in &subset {
                assert_eq!(&tiles[0].1[slot], expected[store_s]);
            }
        }

        // With target_intervals filtering: S1 ref_block (1..=10_000) excluded, S2 ref_block (1..=20_000) kept
        let iv_reg = MacroRegion {
            contig_id: 0,
            contig_name: "chr1".to_string(),
            start: 1,
            end: 100_000,
            window_size: 100_000,
            target_intervals: Some(vec![TargetInterval::new(15_000, 25_000)]),
        };
        let iv_tiles = reader
            .read_region_tiles_selected(&iv_reg, &[(1, 0), (2, 1)], 2)
            .unwrap();
        assert_eq!(iv_tiles.len(), 1);
        assert!(iv_tiles[0].1[0].is_empty());
        assert_eq!(iv_tiles[0].1[1], b2);
    }

    #[test]
    fn test_store_payload_thread_local_codec_level_switch_and_error_recovery() {
        let payload: Vec<u8> = (0..16_384u32)
            .flat_map(|i| (i.wrapping_mul(2654435761) & 0xFF).to_le_bytes())
            .collect();

        for level in [1u8, 2, 6, 9, 1] {
            let compressed = compress_payload(&payload, StoreCodec::Deflate, level).unwrap();
            let decoded =
                decompress_payload(&compressed, payload.len(), StoreCodec::Deflate).unwrap();
            assert_eq!(decoded, payload, "level {level} round-trip mismatch");
        }

        // Feed truncated/corrupt bytes and verify decoder resets cleanly for subsequent tiles.
        let valid = compress_payload(&payload, StoreCodec::Deflate, 2).unwrap();
        let truncated = &valid[..valid.len() / 2];
        assert!(decompress_payload(truncated, payload.len(), StoreCodec::Deflate).is_err());
        assert!(
            decompress_payload(&[0xFF, 0xFF, 0xFF], payload.len(), StoreCodec::Deflate).is_err()
        );
        let recovered = decompress_payload(&valid, payload.len(), StoreCodec::Deflate).unwrap();
        assert_eq!(recovered, payload);
    }
}
