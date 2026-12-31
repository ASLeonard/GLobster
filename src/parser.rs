use crate::schema::{
    AlleleBytes, CompactSlice, CompactVec, FilterStatus, GenotypeAllele, PackedWindowBuffer,
    REF_FLAG_HAPLOID, REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT, REF_FLAG_PHASED, RefBlock, StackVec,
    VariantRecord, VariantStorage,
};
use anyhow::{Result, bail};

/// A single parsed line from a DeepVariant gVCF.
#[derive(Debug, Clone, PartialEq)]
pub enum ParsedGvcfRecord<'a> {
    RefBlock {
        chrom: &'a [u8],
        block: RefBlock,
    },
    Variant {
        chrom: &'a [u8],
        record: VariantRecord,
    },
}

/// Owned parsed payload plus consumed byte count returned by slow/generic stream parsing.
#[derive(Debug, Clone, PartialEq)]
pub enum StreamRecord {
    RefBlock(RefBlock, usize),
    Variant(VariantRecord, usize),
}

/// Dominant canonical reference-block `FORMAT` observed for a sample stream.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum RefFormatSchema {
    #[default]
    MedDp,
    MinDp,
    Dp,
}

/// Per-sample parser hint state preserved across streaming `read_region` calls.
#[derive(Debug, Clone, Copy, Default)]
pub struct SampleParserState {
    pub ref_format_hint: RefFormatSchema,
    pub allow_vcf: bool,
}

impl SampleParserState {
    #[inline]
    pub const fn with_allow_vcf(allow_vcf: bool) -> Self {
        Self {
            ref_format_hint: RefFormatSchema::MedDp,
            allow_vcf,
        }
    }
}

/// Compact `Copy` result returned by the inline streaming hot-path parser (`parse_fast_after_chrom_eol`).
/// Avoids returning large `VariantRecord` enums or triggering drop glue on every canonical ref block.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FastStreamParse {
    RefBlock {
        block: RefBlock,
        consumed: usize,
    },
    NeedSlowPath {
        pos: u32,
        after_pos_offset: usize,
        canonical_sample: Option<(u32, RefFormatSchema, usize)>,
    },
}

/// Fast ASCII integer parser for unsigned integers (`u32`).
/// Returns `None` if `bytes` is `.` or empty or contains non-digits.
#[inline]
pub fn parse_u32_fast(bytes: &[u8]) -> Option<u32> {
    if bytes.is_empty() || bytes == b"." {
        return None;
    }
    let mut val: u32 = 0;
    for &b in bytes {
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        val = val.saturating_mul(10).saturating_add(d as u32);
    }
    Some(val)
}

#[inline]
pub fn parse_u16_clamped(bytes: &[u8]) -> Option<u16> {
    parse_u32_fast(bytes).map(|v| v.min(u16::MAX as u32) as u16)
}

#[inline]
pub fn parse_u8_clamped(bytes: &[u8]) -> Option<u8> {
    parse_u32_fast(bytes).map(|v| v.min(u8::MAX as u32) as u8)
}

#[inline]
fn parse_gt_allele(bytes: &[u8]) -> GenotypeAllele {
    match parse_u32_fast(bytes) {
        Some(v) if v < GenotypeAllele::NONE.0 as u32 => GenotypeAllele(v as u16),
        _ => GenotypeAllele::MISSING,
    }
}

static POW10_F64: [f64; 13] = [
    1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12,
];

#[inline]
pub fn parse_f32_fast(bytes: &[u8]) -> Option<f32> {
    if bytes.is_empty() || bytes == b"." {
        return None;
    }
    if bytes.len() == 1 {
        let d = bytes[0].wrapping_sub(b'0');
        if d <= 9 {
            return Some(d as f32);
        }
        return None;
    }
    let mut int_part: u64 = 0;
    let mut frac_part: u64 = 0;
    let mut frac_digits: usize = 0;
    let mut in_frac = false;
    for &b in bytes {
        if b == b'.' {
            if in_frac {
                return None;
            }
            in_frac = true;
            continue;
        }
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return std::str::from_utf8(bytes).ok()?.parse::<f32>().ok();
        }
        if !in_frac {
            int_part = int_part.saturating_mul(10).saturating_add(d as u64);
        } else if frac_digits < 12 {
            frac_part = frac_part * 10 + d as u64;
            frac_digits += 1;
        }
    }
    Some(((int_part as f64) + (frac_part as f64) / POW10_F64[frac_digits]) as f32)
}

/// Parses a haploid (`0`, `1`, `.`) or diploid (`0/0`, `0/1`, `1|2`, `./.`) `GT` field.
/// For haploid genotypes, `gt[1]` is set to [`GenotypeAllele::NONE`].
/// Returns `([allele0, allele1], phased, is_missing)`.
#[inline]
pub fn parse_gt(bytes: &[u8]) -> ([GenotypeAllele; 2], bool, bool) {
    if bytes.len() == 1 {
        let b = bytes[0];
        if b == b'.' {
            return ([GenotypeAllele::MISSING, GenotypeAllele::NONE], false, true);
        }
        let d = b.wrapping_sub(b'0');
        if d <= 9 {
            return ([GenotypeAllele(u16::from(d)), GenotypeAllele::NONE], false, false);
        }
    }

    if bytes.len() == 3 {
        let sep = bytes[1];
        let phased = sep == b'|';
        if sep == b'/' || phased {
            let a0 = if bytes[0] == b'.' {
                GenotypeAllele::MISSING
            } else {
                GenotypeAllele(u16::from(bytes[0].wrapping_sub(b'0')))
            };
            let a1 = if bytes[2] == b'.' {
                GenotypeAllele::MISSING
            } else {
                GenotypeAllele(u16::from(bytes[2].wrapping_sub(b'0')))
            };
            let is_missing = a0.is_missing() || a1.is_missing();
            return ([a0, a1], phased, is_missing);
        }
    }

    // General multi-digit or haploid fallback
    let (sep_pos, phased) = match bytes.iter().position(|&b| b == b'/' || b == b'|') {
        Some(idx) => (idx, bytes[idx] == b'|'),
        None => {
            let a0 = parse_gt_allele(bytes);
            return ([a0, GenotypeAllele::NONE], false, a0.is_missing());
        }
    };
    let a0 = parse_gt_allele(&bytes[..sep_pos]);
    let a1 = parse_gt_allele(&bytes[sep_pos + 1..]);
    let is_missing = a0.is_missing() || a1.is_missing();
    ([a0, a1], phased, is_missing)
}

/// Fast SIMD byte search for `needle` in `haystack`.
#[inline(always)]
pub fn find_byte(haystack: &[u8], needle: u8) -> Option<usize> {
    memchr::memchr(needle, haystack)
}

#[inline(always)]
fn strip_cr(line: &[u8]) -> &[u8] {
    if !line.is_empty() && line[line.len() - 1] == b'\r' {
        &line[..line.len() - 1]
    } else {
        line
    }
}

#[inline]
fn next_tab_col<'a>(rem: &mut &'a [u8]) -> Option<&'a [u8]> {
    let bytes = *rem;
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'\t' {
            *rem = &bytes[i + 1..];
            return Some(&bytes[..i]);
        }
        i += 1;
    }
    None
}

#[inline]
fn next_delim_field<'a>(rem: &mut &'a [u8], delim: u8) -> Option<&'a [u8]> {
    let bytes = *rem;
    if bytes.is_empty() {
        return None;
    }
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == delim {
            *rem = &bytes[i + 1..];
            return Some(&bytes[..i]);
        }
        i += 1;
    }
    *rem = &[];
    Some(bytes)
}

#[cold]
#[inline(never)]
fn skip_invalid_delim_tail<'a>(
    rem: &mut &'a [u8],
    bytes: &'a [u8],
    start: usize,
    delim: u8,
) -> (bool, Option<u32>) {
    let mut i = start;
    while i < bytes.len() {
        if bytes[i] == delim {
            *rem = &bytes[i + 1..];
            return (true, None);
        }
        i += 1;
    }
    *rem = &[];
    (true, None)
}

#[cold]
#[inline(never)]
fn parse_u32_delim_slow(rem: &mut &[u8], delim: u8) -> (bool, Option<u32>) {
    let bytes = *rem;
    let len = bytes.len();
    if bytes[0] == b'.' && (len == 1 || bytes[1] == delim) {
        *rem = if len > 1 { &bytes[2..] } else { &[] };
        return (true, None);
    }
    skip_invalid_delim_tail(rem, bytes, 0, delim)
}

/// Parses an unsigned decimal integer from `rem` up to `delim` (or end-of-slice),
/// advancing `rem` past `delim`. Returns `None` for `.`, empty, or non-digit fields.
#[inline]
fn parse_u32_delim(rem: &mut &[u8], delim: u8) -> (bool, Option<u32>) {
    let bytes = *rem;
    let len = bytes.len();
    if len == 0 {
        return (false, None);
    }
    let first_d = bytes[0].wrapping_sub(b'0');
    if first_d <= 9 {
        let mut val: u64 = first_d as u64;
        let mut i = 1usize;
        while i < len {
            let b = bytes[i];
            if b == delim {
                *rem = &bytes[i + 1..];
                return (true, Some(val.min(u32::MAX as u64) as u32));
            }
            let d = b.wrapping_sub(b'0');
            if d <= 9 {
                if i < 18 {
                    val = val * 10 + d as u64;
                } else {
                    val = val.saturating_mul(10).saturating_add(d as u64);
                }
                i += 1;
            } else {
                return skip_invalid_delim_tail(rem, bytes, i + 1, delim);
            }
        }
        *rem = &[];
        return (true, Some(val.min(u32::MAX as u64) as u32));
    }
    parse_u32_delim_slow(rem, delim)
}

#[inline]
fn parse_u16_delim(rem: &mut &[u8], delim: u8) -> (bool, Option<u16>) {
    let (found, opt) = parse_u32_delim(rem, delim);
    (found, opt.map(|v| v.min(u16::MAX as u32) as u16))
}

#[inline]
fn parse_u8_delim(rem: &mut &[u8], delim: u8) -> (bool, Option<u8>) {
    let (found, opt) = parse_u32_delim(rem, delim);
    (found, opt.map(|v| v.min(u8::MAX as u32) as u8))
}

/// Parses 8 consecutive ASCII digits `'0'..='9'` packed in little-endian `chunk_le` into `0..=99_999_999`.
#[inline(always)]
fn parse_8_digits_swar(chunk_le: u64) -> Option<u64> {
    let lo = chunk_le.wrapping_sub(0x3030_3030_3030_3030);
    let hi = chunk_le.wrapping_add(0x4646_4646_4646_4646);
    if ((lo | hi) & 0x8080_8080_8080_8080) != 0 {
        return None;
    }
    let v = (lo.wrapping_mul(10).wrapping_add(lo >> 8)) & 0x00FF_00FF_00FF_00FF;
    let v = (v.wrapping_mul(100).wrapping_add(v >> 16)) & 0x0000_FFFF_0000_FFFF;
    Some((v.wrapping_mul(10_000).wrapping_add(v >> 32)) & 0x0000_0000_FFFF_FFFF)
}

/// Fast-path parser for a tab-terminated unsigned integer (`POS` / `END`) up to 17 digits.
/// Never reads past `b'\n'` and returns `None` on any non-canonical syntax.
#[inline(always)]
fn parse_u32_tab_fast(rem: &mut &[u8]) -> Option<u32> {
    let bytes = *rem;
    if bytes.is_empty() {
        return None;
    }
    if bytes.len() >= 10
        && let Some(v8) = parse_8_digits_swar(u64::from_le_bytes(bytes[0..8].try_into().unwrap()))
    {
        if bytes[8] == b'\t' {
            *rem = &bytes[9..];
            return Some(v8 as u32);
        }
        let d8 = bytes[8].wrapping_sub(b'0');
        if d8 <= 9 && bytes[9] == b'\t' {
            *rem = &bytes[10..];
            return Some((v8 * 10 + d8 as u64) as u32);
        }
    }
    let first_d = bytes[0].wrapping_sub(b'0');
    if first_d > 9 {
        return None;
    }
    let mut val: u64 = first_d as u64;
    let mut i = 1usize;
    let limit = bytes.len().min(18);
    while i < limit {
        let b = bytes[i];
        if b == b'\t' {
            *rem = &bytes[i + 1..];
            return Some(val.min(u32::MAX as u64) as u32);
        }
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        val = val * 10 + d as u64;
        i += 1;
    }
    None
}

#[cold]
#[inline(never)]
fn parse_pos_tab_eol_slow(rem: &mut &[u8]) -> Result<u32> {
    let bytes = *rem;
    let mut i = 0usize;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'\t' {
            let pos = parse_u32_fast(&bytes[..i])
                .ok_or_else(|| anyhow::anyhow!("Invalid POS in gVCF line"))?;
            *rem = &bytes[i + 1..];
            return Ok(pos);
        }
        if b == b'\n' {
            bail!("Invalid POS in gVCF line");
        }
        i += 1;
    }
    bail!("Invalid POS in gVCF line")
}

#[inline(always)]
fn parse_pos_tab_eol(rem: &mut &[u8]) -> Result<u32> {
    if let Some(pos) = parse_u32_tab_fast(rem) {
        return Ok(pos);
    }
    parse_pos_tab_eol_slow(rem)
}

/// Parses 1..=5 ASCII digits terminated by `delim`, saturating to `u16::MAX`.
/// Never crosses `b'\n'` and returns `None` on non-digits or longer numbers.
#[inline(always)]
fn parse_u16_delim_fast(rem: &mut &[u8], delim: u8) -> Option<u16> {
    let bytes = *rem;
    if bytes.is_empty() {
        return None;
    }
    let d0 = bytes[0].wrapping_sub(b'0');
    if d0 > 9 {
        return None;
    }
    let mut val: u32 = d0 as u32;
    let mut i = 1usize;
    let lim = bytes.len().min(6);
    while i < lim {
        let b = bytes[i];
        let d = b.wrapping_sub(b'0');
        if d <= 9 {
            val = val * 10 + d as u32;
            i += 1;
            continue;
        }
        if b == delim {
            *rem = &bytes[i + 1..];
            return Some(val.min(u16::MAX as u32) as u16);
        }
        return None;
    }
    None
}

/// Parses 1..=5 ASCII digits terminated by `\n` or `\r\n`, saturating to `u16::MAX`.
#[inline(always)]
fn parse_u16_eol_fast(bytes: &[u8]) -> Option<(u16, usize)> {
    let len = bytes.len();
    if len < 2 {
        return None;
    }
    let d0 = bytes[0].wrapping_sub(b'0');
    if d0 > 9 {
        return None;
    }
    let mut val: u32 = d0 as u32;
    let mut i = 1usize;
    let lim = len.min(6);
    while i < lim {
        let b = bytes[i];
        let d = b.wrapping_sub(b'0');
        if d <= 9 {
            val = val * 10 + d as u32;
            i += 1;
            continue;
        }
        if b == b'\n' {
            return Some((val.min(u16::MAX as u32) as u16, i + 1));
        }
        if b == b'\r' && i + 1 < len && bytes[i + 1] == b'\n' {
            return Some((val.min(u16::MAX as u32) as u16, i + 2));
        }
        return None;
    }
    None
}

/// Extracts `END=<u32>` from a VCF `INFO` column.
#[inline]
pub fn parse_info_end(info: &[u8], default_pos: u32) -> u32 {
    if info == b"." || info.is_empty() {
        return default_pos;
    }
    if let Some(rest) = info.strip_prefix(b"END=") {
        let mut r = rest;
        if let (_, Some(end)) = parse_u32_delim(&mut r, b';') {
            return end;
        }
    }
    for field in info.split(|&b| b == b';') {
        if let Some(rest) = field.strip_prefix(b"END=")
            && let Some(end) = parse_u32_fast(rest)
        {
            return end;
        }
    }
    default_pos
}

#[inline(always)]
fn eq_bytes_16(a: &[u8], pat: &[u8; 16]) -> bool {
    a.len() >= 16 && a[0..8] == pat[0..8] && a[8..16] == pat[8..16]
}

#[inline(always)]
fn eq_bytes_19(a: &[u8], pat: &[u8; 19]) -> bool {
    a.len() >= 19
        && a[0..8] == pat[0..8]
        && a[8..16] == pat[8..16]
        && a[11..19] == pat[11..19]
}

#[inline(always)]
fn eq_bytes_23(a: &[u8], pat: &[u8; 23]) -> bool {
    a.len() >= 23
        && a[0..8] == pat[0..8]
        && a[8..16] == pat[8..16]
        && a[15..23] == pat[15..23]
}

#[inline(always)]
fn is_canonical_ref_prefix(after_pos: &[u8]) -> bool {
    after_pos.len() >= 16
        && after_pos[0] == b'.'
        && after_pos[1] == b'\t'
        && after_pos[2] != b'\t'
        && after_pos[2] != b'\n'
        && after_pos[2] != b'\r'
        && after_pos[3] == b'\t'
        && after_pos[4..8] == *b"<*>\t"
        && after_pos[8..16] == *b"0\t.\tEND="
}

#[inline(always)]
fn match_canonical_ref_format(schema: RefFormatSchema, r: &[u8]) -> Option<&[u8]> {
    match schema {
        RefFormatSchema::MedDp if eq_bytes_23(r, b"GT:GQ:MIN_DP:MED_DP:PL\t") => Some(&r[23..]),
        RefFormatSchema::MinDp if eq_bytes_16(r, b"GT:GQ:MIN_DP:PL\t") => Some(&r[16..]),
        RefFormatSchema::Dp if eq_bytes_19(r, b"GT:DP:GQ:MIN_DP:PL\t") => Some(&r[19..]),
        _ => None,
    }
}

#[inline]
fn match_canonical_ref_format_any(r: &[u8]) -> Option<(RefFormatSchema, &[u8])> {
    for schema in [
        RefFormatSchema::MedDp,
        RefFormatSchema::MinDp,
        RefFormatSchema::Dp,
    ] {
        if let Some(rest) = match_canonical_ref_format(schema, r) {
            return Some((schema, rest));
        }
    }
    None
}

#[inline]
fn match_canonical_ref_block_after_pos_any(after_pos: &[u8]) -> Option<(u32, RefFormatSchema, &[u8])> {
    if is_canonical_ref_prefix(after_pos) {
        let mut r = &after_pos[16..];
        let end = parse_u32_tab_fast(&mut r)?;
        let (schema, sample_and_rest) = match_canonical_ref_format_any(r)?;
        return Some((end, schema, sample_and_rest));
    }
    None
}

enum ParsedPayload {
    RefBlock(RefBlock),
    Variant(VariantRecord),
}

#[inline]
fn parse_non_canonical_after_pos(
    pos: u32,
    mut rem: &[u8],
    allow_vcf: bool,
) -> Result<ParsedPayload> {
    let _id = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing ID"))?;
    let ref_allele = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing REF"))?;
    let alt_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing ALT"))?;
    let qual_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing QUAL"))?;
    let filter_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing FILTER"))?;
    let info_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing INFO"))?;
    let format_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing FORMAT"))?;
    let sample_col = rem;

    if alt_col == b"<*>" || alt_col == b"<NON_REF>" {
        let block = parse_ref_block(pos, filter_col, info_col, format_col, sample_col);
        return Ok(ParsedPayload::RefBlock(block));
    }

    if alt_col == b"." {
        if !allow_vcf {
            bail!(
                "non-gVCF record at pos {}: ALT is '.' without '<*>' or '<NON_REF>' (input appears to be a regular/all-sites VCF rather than a single-sample gVCF; pass gVCF inputs, use --pvcf for multi-sample population VCFs, or pass --allow-vcf to force merging non-gVCF inputs)",
                pos
            );
        }
        let mut block = parse_ref_block(pos, filter_col, info_col, format_col, sample_col);
        if ref_allele.len() > 1 {
            let ref_end = pos.saturating_add((ref_allele.len() - 1) as u32);
            if block.end == pos && !info_col.windows(4).any(|w| w == b"END=") {
                block.end = ref_end;
            }
        }
        if !block.is_missing()
            && block.pl_00 == 0
            && block.pl_01 == 0
            && block.pl_11 == 0
            && block.gq > 0
        {
            let gq_u16 = u16::from(block.gq);
            block.pl_01 = gq_u16;
            block.pl_11 = if block.is_haploid() {
                gq_u16
            } else {
                gq_u16.saturating_mul(10).min(990)
            };
        }
        return Ok(ParsedPayload::RefBlock(block));
    }

    let record = parse_variant_record(
        pos,
        ref_allele,
        alt_col,
        qual_col,
        filter_col,
        format_col,
        sample_col,
        allow_vcf,
    )?;
    Ok(ParsedPayload::Variant(record))
}

/// Parses a DeepVariant gVCF line when `CHROM\t` has already been stripped
/// (used at contig boundaries during streaming region reads).
#[inline]
pub fn parse_gvcf_line_after_chrom<'a>(
    chrom: &'a [u8],
    after_chrom: &'a [u8],
) -> Result<Option<ParsedGvcfRecord<'a>>> {
    parse_gvcf_line_after_chrom_with_options(chrom, after_chrom, false)
}

/// Parses a gVCF (or, when `allow_vcf` is true, regular VCF) line when `CHROM\t`
/// has already been stripped.
#[inline]
pub fn parse_gvcf_line_after_chrom_with_options<'a>(
    chrom: &'a [u8],
    after_chrom: &'a [u8],
    allow_vcf: bool,
) -> Result<Option<ParsedGvcfRecord<'a>>> {
    let mut rem = strip_cr(after_chrom);
    let pos = parse_u32_tab_fast(&mut rem)
        .or_else(|| parse_u32_delim(&mut rem, b'\t').1)
        .ok_or_else(|| anyhow::anyhow!("Invalid POS in gVCF line"))?;
    if let Some((end, schema, sample_col)) = match_canonical_ref_block_after_pos_any(rem) {
        let block =
            parse_ref_block_sample_for_schema(pos, end, FilterStatus::Pass, schema, sample_col);
        return Ok(Some(ParsedGvcfRecord::RefBlock { chrom, block }));
    }

    match parse_non_canonical_after_pos(pos, rem, allow_vcf)? {
        ParsedPayload::RefBlock(block) => Ok(Some(ParsedGvcfRecord::RefBlock { chrom, block })),
        ParsedPayload::Variant(record) => Ok(Some(ParsedGvcfRecord::Variant { chrom, record })),
    }
}

/// Inline single-pass hot-path parser for an un-split BGZF stream buffer positioned immediately
/// after `CHROM\t`. Requires a terminating `b'\n'` within `buf`.
///
/// Handles canonical `<*>` reference blocks matching `state.ref_format_hint` without heap/drop
/// overhead and hands non-canonical lines, variants, and rare sample tails to [`parse_slow_after_pos_eol`].
#[inline(always)]
pub fn parse_fast_after_chrom_eol(
    buf: &[u8],
    state: &SampleParserState,
) -> Result<FastStreamParse> {
    let mut rem = buf;
    let pos = parse_pos_tab_eol(&mut rem)?;
    let after_pos_offset = buf.len() - rem.len();
    if is_canonical_ref_prefix(rem) {
        let mut r = &rem[16..];
        if let Some(end) = parse_u32_tab_fast(&mut r) {
            let schema = state.ref_format_hint;
            if let Some(sample_and_rest) = match_canonical_ref_format(schema, r) {
                if let Some((block, sample_consumed)) = try_parse_ref_block_sample_eol(
                    pos,
                    end,
                    FilterStatus::Pass,
                    schema,
                    sample_and_rest,
                ) {
                    let consumed = (buf.len() - sample_and_rest.len()) + sample_consumed;
                    return Ok(FastStreamParse::RefBlock { block, consumed });
                }
                return Ok(FastStreamParse::NeedSlowPath {
                    pos,
                    after_pos_offset,
                    canonical_sample: Some((end, schema, buf.len() - sample_and_rest.len())),
                });
            }
        }
    }
    Ok(FastStreamParse::NeedSlowPath {
        pos,
        after_pos_offset,
        canonical_sample: None,
    })
}

/// Out-of-line slow/general path paired with [`parse_fast_after_chrom_eol`].
#[cold]
#[inline(never)]
pub fn parse_slow_after_pos_eol(
    buf: &[u8],
    pos: u32,
    after_pos_offset: usize,
    canonical_sample: Option<(u32, RefFormatSchema, usize)>,
    state: &mut SampleParserState,
) -> Result<StreamRecord> {
    if let Some((end, schema, sample_offset)) = canonical_sample {
        let sample_and_rest = &buf[sample_offset..];
        let nl = memchr::memchr(b'\n', sample_and_rest)
            .ok_or_else(|| anyhow::anyhow!("Incomplete gVCF line: missing newline"))?;
        let sample_col = strip_cr(&sample_and_rest[..nl]);
        let block =
            parse_ref_block_sample_for_schema(pos, end, FilterStatus::Pass, schema, sample_col);
        let consumed = sample_offset + nl + 1;
        return Ok(StreamRecord::RefBlock(block, consumed));
    }

    let rem = &buf[after_pos_offset..];
    let nl = memchr::memchr(b'\n', rem)
        .ok_or_else(|| anyhow::anyhow!("Incomplete gVCF line: missing newline"))?;
    let after_pos = strip_cr(&rem[..nl]);
    let consumed = after_pos_offset + nl + 1;

    if let Some((end, schema, sample_col)) = match_canonical_ref_block_after_pos_any(after_pos) {
        state.ref_format_hint = schema;
        let block =
            parse_ref_block_sample_for_schema(pos, end, FilterStatus::Pass, schema, sample_col);
        return Ok(StreamRecord::RefBlock(block, consumed));
    }

    match parse_non_canonical_after_pos(pos, after_pos, state.allow_vcf)? {
        ParsedPayload::RefBlock(block) => Ok(StreamRecord::RefBlock(block, consumed)),
        ParsedPayload::Variant(record) => Ok(StreamRecord::Variant(record, consumed)),
    }
}

/// Convenience single-call wrapper over [`parse_fast_after_chrom_eol`] and [`parse_slow_after_pos_eol`].
#[inline]
pub fn parse_record_after_chrom_eol(
    buf: &[u8],
    state: &mut SampleParserState,
) -> Result<StreamRecord> {
    match parse_fast_after_chrom_eol(buf, state)? {
        FastStreamParse::RefBlock { block, consumed } => {
            Ok(StreamRecord::RefBlock(block, consumed))
        }
        FastStreamParse::NeedSlowPath {
            pos,
            after_pos_offset,
            canonical_sample,
        } => parse_slow_after_pos_eol(buf, pos, after_pos_offset, canonical_sample, state),
    }
}

#[inline]
pub(crate) fn parse_filter_status(filter_col: &[u8]) -> FilterStatus {
    match filter_col {
        b"PASS" | b"." => FilterStatus::Pass,
        b"RefCall" => FilterStatus::RefCall,
        b"LowQual" => FilterStatus::LowQual,
        b"NoCall" => FilterStatus::NoCall,
        _ => FilterStatus::Other,
    }
}

#[inline]
fn parse_ref_block_gt_flags(gt_b: &[u8]) -> u8 {
    let (gt, phased, is_missing) = parse_gt(gt_b);
    let mut flags = 0u8;
    if is_missing {
        flags |= REF_FLAG_MISSING_GT;
    }
    if phased {
        flags |= REF_FLAG_PHASED;
    }
    if gt[1].is_none() {
        flags |= REF_FLAG_HAPLOID;
    }
    flags
}

#[cold]
#[inline(never)]
fn parse_ref_block_pl_slow(mut pl_b: &[u8], is_haploid: bool) -> (u16, u16, u16) {
    let mut vals: StackVec<u16, 4> = StackVec::new();
    parse_u16_list::<_, true>(&mut pl_b, &mut vals);
    let pl_00 = vals.first().copied().unwrap_or(0);
    let pl_01 = vals.get(1).copied().unwrap_or(0);
    let pl_11 = match vals.get(2).copied() {
        Some(v) => v,
        None if is_haploid => pl_01,
        None => 0,
    };
    (pl_00, pl_01, pl_11)
}

#[inline(always)]
fn parse_ref_block_pl_eol(bytes: &[u8]) -> Option<(u16, u16, u16, usize)> {
    if bytes.len() < 6 {
        return None;
    }
    let mut r = bytes;
    let pl_00 = if r[0] == b'0' && r[1] == b',' {
        r = &r[2..];
        0
    } else {
        parse_u16_delim_fast(&mut r, b',')?
    };
    let pl_01 = parse_u16_delim_fast(&mut r, b',')?;
    let (pl_11, end_consumed) = parse_u16_eol_fast(r)?;
    let consumed = (bytes.len() - r.len()) + end_consumed;
    Some((pl_00, pl_01, pl_11, consumed))
}

#[inline(always)]
fn consume_ref_block_gt_stream(rem: &mut &[u8]) -> Option<u8> {
    let b = *rem;
    if b.len() >= 4 && b[3] == b':' {
        if &b[..3] == b"0/0" {
            *rem = &b[4..];
            return Some(0);
        }
        if &b[..3] == b"./." {
            *rem = &b[4..];
            return Some(REF_FLAG_MISSING_GT);
        }
    }
    None
}

#[inline]
fn parse_ref_block_pl(pl_b: &[u8], is_haploid: bool) -> (u16, u16, u16) {
    if !is_haploid && pl_b.len() >= 5 {
        let mut r = pl_b;
        let pl_00_opt = if r[0] == b'0' && r[1] == b',' {
            r = &r[2..];
            Some(0)
        } else {
            parse_u16_delim_fast(&mut r, b',')
        };
        if let Some(pl_00) = pl_00_opt
            && let Some(pl_01) = parse_u16_delim_fast(&mut r, b',')
            && let Some(pl_11) = parse_u16_clamped(r)
        {
            return (pl_00, pl_01, pl_11);
        }
    }
    parse_ref_block_pl_slow(pl_b, is_haploid)
}

#[inline]
fn consume_ref_block_gt_flags(rem: &mut &[u8]) -> u8 {
    if let Some(flags) = consume_ref_block_gt_stream(rem) {
        return flags;
    }
    match next_delim_field(rem, b':') {
        Some(gt_b) => parse_ref_block_gt_flags(gt_b),
        None => 0,
    }
}

#[inline(always)]
fn try_parse_ref_block_sample_eol(
    pos: u32,
    end: u32,
    filter: FilterStatus,
    schema: RefFormatSchema,
    sample_and_rest: &[u8],
) -> Option<(RefBlock, usize)> {
    let mut r = sample_and_rest;
    let mut flags = consume_ref_block_gt_stream(&mut r)?;
    let (dp, min_dp, gq) = match schema {
        RefFormatSchema::MedDp => {
            let gq = parse_u16_delim_fast(&mut r, b':')?.min(u8::MAX as u16) as u8;
            flags |= REF_FLAG_HAS_GQ;
            let min_dp = parse_u16_delim_fast(&mut r, b':')?;
            let dp = parse_u16_delim_fast(&mut r, b':')?;
            (dp, min_dp, gq)
        }
        RefFormatSchema::MinDp => {
            let gq = parse_u16_delim_fast(&mut r, b':')?.min(u8::MAX as u16) as u8;
            flags |= REF_FLAG_HAS_GQ;
            let min_dp = parse_u16_delim_fast(&mut r, b':')?;
            (min_dp, min_dp, gq)
        }
        RefFormatSchema::Dp => {
            let dp = parse_u16_delim_fast(&mut r, b':')?;
            let gq = parse_u16_delim_fast(&mut r, b':')?.min(u8::MAX as u16) as u8;
            flags |= REF_FLAG_HAS_GQ;
            let min_dp = parse_u16_delim_fast(&mut r, b':')?;
            (dp, min_dp, gq)
        }
    };
    let (pl_00, pl_01, pl_11, pl_consumed) = parse_ref_block_pl_eol(r)?;
    let consumed = (sample_and_rest.len() - r.len()) + pl_consumed;
    Some((
        RefBlock::new_with_pl00(
            pos, end, dp, min_dp, pl_00, pl_01, pl_11, gq, flags, filter, None,
        ),
        consumed,
    ))
}

#[inline]
fn parse_ref_block_sample_for_schema(
    pos: u32,
    end: u32,
    filter: FilterStatus,
    schema: RefFormatSchema,
    mut rem: &[u8],
) -> RefBlock {
    let mut flags = consume_ref_block_gt_flags(&mut rem);
    let (dp, min_dp, gq) = match schema {
        RefFormatSchema::MedDp => {
            let gq = match parse_u8_delim(&mut rem, b':').1 {
                Some(g) => {
                    flags |= REF_FLAG_HAS_GQ;
                    g
                }
                None => 0,
            };
            let min_dp_opt = parse_u16_delim(&mut rem, b':').1;
            let med_dp_opt = parse_u16_delim(&mut rem, b':').1;
            (
                med_dp_opt.or(min_dp_opt).unwrap_or(0),
                min_dp_opt.or(med_dp_opt).unwrap_or(0),
                gq,
            )
        }
        RefFormatSchema::MinDp => {
            let gq = match parse_u8_delim(&mut rem, b':').1 {
                Some(g) => {
                    flags |= REF_FLAG_HAS_GQ;
                    g
                }
                None => 0,
            };
            let min_dp = parse_u16_delim(&mut rem, b':').1.unwrap_or(0);
            (min_dp, min_dp, gq)
        }
        RefFormatSchema::Dp => {
            let dp_opt = parse_u16_delim(&mut rem, b':').1;
            let gq = match parse_u8_delim(&mut rem, b':').1 {
                Some(g) => {
                    flags |= REF_FLAG_HAS_GQ;
                    g
                }
                None => 0,
            };
            let min_dp_opt = parse_u16_delim(&mut rem, b':').1;
            (
                dp_opt.or(min_dp_opt).unwrap_or(0),
                min_dp_opt.or(dp_opt).unwrap_or(0),
                gq,
            )
        }
    };
    let (pl_00, pl_01, pl_11) = if !rem.is_empty() {
        parse_ref_block_pl(rem, (flags & REF_FLAG_HAPLOID) != 0)
    } else {
        (0, 0, 0)
    };
    RefBlock::new_with_pl00(
        pos, end, dp, min_dp, pl_00, pl_01, pl_11, gq, flags, filter, None,
    )
}

fn parse_ref_block(
    pos: u32,
    filter_col: &[u8],
    info_col: &[u8],
    format_col: &[u8],
    sample_col: &[u8],
) -> RefBlock {
    let end = parse_info_end(info_col, pos);
    let filter = parse_filter_status(filter_col);

    let schema = match format_col {
        b"GT:GQ:MIN_DP:MED_DP:PL" => Some(RefFormatSchema::MedDp),
        b"GT:GQ:MIN_DP:PL" => Some(RefFormatSchema::MinDp),
        b"GT:DP:GQ:MIN_DP:PL" => Some(RefFormatSchema::Dp),
        _ => None,
    };
    if let Some(schema) = schema {
        return parse_ref_block_sample_for_schema(pos, end, filter, schema, sample_col);
    }

    // Fallback for arbitrary FORMAT tag order
    let mut flags: u8 = 0;
    let mut gq: u8 = 0;
    let mut dp_opt: Option<u16> = None;
    let mut med_dp_opt: Option<u16> = None;
    let mut min_dp_opt: Option<u16> = None;
    let mut pl_bytes: Option<&[u8]> = None;
    let mut ps: Option<u32> = None;
    for (k, v) in format_col
        .split(|&b| b == b':')
        .zip(sample_col.split(|&b| b == b':'))
    {
        match k {
            b"GT" => flags |= parse_ref_block_gt_flags(v),
            b"GQ" => {
                if let Some(g) = parse_u8_clamped(v) {
                    gq = g;
                    flags |= REF_FLAG_HAS_GQ;
                }
            }
            b"DP" => dp_opt = parse_u16_clamped(v),
            b"MED_DP" => med_dp_opt = parse_u16_clamped(v),
            b"MIN_DP" => min_dp_opt = parse_u16_clamped(v),
            b"PS" => ps = parse_u32_fast(v),
            b"PL" => pl_bytes = Some(v),
            _ => {}
        }
    }
    let dp = dp_opt.or(med_dp_opt).or(min_dp_opt).unwrap_or(0);
    let min_dp = min_dp_opt.or(dp_opt).or(med_dp_opt).unwrap_or(0);
    let (pl_00, pl_01, pl_11) = match pl_bytes {
        Some(pl_b) => parse_ref_block_pl(pl_b, (flags & REF_FLAG_HAPLOID) != 0),
        None => (0, 0, 0),
    };

    RefBlock::new_with_pl00(
        pos, end, dp, min_dp, pl_00, pl_01, pl_11, gq, flags, filter, ps,
    )
}

/// Parses comma-separated `u16` values (for `AD` / `PL`), pushing `0` for empty, `.`, or
/// invalid elements, and pushing a trailing `0` when the field ends in `,` (matching VCF split behavior).
trait PushSink<T> {
    fn push_item(&mut self, val: T);
}

impl<T> PushSink<T> for Vec<T> {
    #[inline(always)]
    fn push_item(&mut self, val: T) {
        self.push(val);
    }
}

impl<T: Copy + Default, const N: usize> PushSink<T> for StackVec<T, N> {
    #[inline(always)]
    fn push_item(&mut self, val: T) {
        self.push(val);
    }
}

#[inline]
fn parse_u16_list<S: PushSink<u16>, const STOP_AT_COLON: bool>(
    rem: &mut &[u8],
    out: &mut S,
) {
    let bytes = *rem;
    let len = bytes.len();
    if len == 0 {
        return;
    }
    if STOP_AT_COLON && bytes[0] == b':' {
        *rem = &bytes[1..];
        return;
    }
    if bytes[0] == b'.' && (len == 1 || (STOP_AT_COLON && bytes[1] == b':')) {
        *rem = if STOP_AT_COLON && len > 1 { &bytes[2..] } else { &[] };
        return;
    }

    let mut i = 0usize;
    'outer: loop {
        if i >= len || (STOP_AT_COLON && bytes[i] == b':') {
            out.push_item(0);
            *rem = if STOP_AT_COLON && i < len { &bytes[i + 1..] } else { &[] };
            return;
        }
        let d0 = bytes[i].wrapping_sub(b'0');
        let mut val: u32 = 0;
        let mut valid = d0 <= 9;
        if valid {
            val = d0 as u32;
        } else if bytes[i] == b',' {
            out.push_item(0);
            i += 1;
            continue 'outer;
        }
        i += 1;
        while i < len {
            let b = bytes[i];
            if b == b',' {
                out.push_item(if valid { val.min(u16::MAX as u32) as u16 } else { 0 });
                i += 1;
                continue 'outer;
            }
            if STOP_AT_COLON && b == b':' {
                out.push_item(if valid { val.min(u16::MAX as u32) as u16 } else { 0 });
                *rem = &bytes[i + 1..];
                return;
            }
            let d = b.wrapping_sub(b'0');
            if d <= 9 {
                val = val.saturating_mul(10).saturating_add(d as u32);
            } else {
                valid = false;
            }
            i += 1;
        }
        out.push_item(if valid { val.min(u16::MAX as u32) as u16 } else { 0 });
        *rem = &[];
        return;
    }
}

/// Parses comma-separated `f32` values (for `VAF`). Does NOT append an extra `0.0` after a
/// trailing `,` (matching `next_delim_field` on `VAF`), while preserving leading `0.0` on `,x`.
#[inline]
fn parse_f32_list<S: PushSink<f32>, const STOP_AT_COLON: bool>(rem: &mut &[u8], out: &mut S) {
    let bytes = *rem;
    if bytes.is_empty() {
        return;
    }
    let field_end = if STOP_AT_COLON {
        find_byte(bytes, b':').unwrap_or(bytes.len())
    } else {
        bytes.len()
    };
    let field = &bytes[..field_end];
    *rem = if STOP_AT_COLON && field_end < bytes.len() {
        &bytes[field_end + 1..]
    } else {
        &[]
    };
    if field.is_empty() || field == b"." {
        return;
    }
    let mut f_rem = field;
    while let Some(item) = next_delim_field(&mut f_rem, b',') {
        out.push_item(parse_f32_fast(item).unwrap_or(0.0));
    }
}

#[inline]
pub(crate) fn parse_ad_slice(mut v: &[u8], ad: &mut Vec<u16>) {
    parse_u16_list::<_, false>(&mut v, ad);
}

#[inline]
pub(crate) fn parse_vaf_slice(mut v: &[u8], vaf: &mut Vec<f32>) {
    parse_f32_list::<_, false>(&mut v, vaf);
}

#[inline]
pub(crate) fn parse_pl_slice(mut v: &[u8], pl: &mut Vec<u16>) {
    parse_u16_list::<_, false>(&mut v, pl);
}

#[cold]
#[inline(never)]
fn consume_gt_colon_slow(rem: &mut &[u8]) -> ([GenotypeAllele; 2], bool) {
    match next_delim_field(rem, b':') {
        Some(gt_b) => {
            let (gt, phased, _) = parse_gt(gt_b);
            (gt, phased)
        }
        None => ([GenotypeAllele::MISSING, GenotypeAllele::MISSING], false),
    }
}

#[inline(always)]
fn consume_gt_colon(rem: &mut &[u8]) -> ([GenotypeAllele; 2], bool) {
    let b = *rem;
    if b.len() >= 4 && b[3] == b':' {
        let sep = b[1];
        if sep == b'/' || sep == b'|' {
            let d0 = b[0].wrapping_sub(b'0');
            let d1 = b[2].wrapping_sub(b'0');
            if (b[0] == b'.' || d0 <= 9) && (b[2] == b'.' || d1 <= 9) {
                let a0 = if b[0] == b'.' { GenotypeAllele::MISSING } else { GenotypeAllele(u16::from(d0)) };
                let a1 = if b[2] == b'.' { GenotypeAllele::MISSING } else { GenotypeAllele(u16::from(d1)) };
                *rem = &b[4..];
                return ([a0, a1], sep == b'|');
            }
        }
    }
    consume_gt_colon_slow(rem)
}

#[inline]
fn parse_alt_alleles(mut alt_col: &[u8]) -> (CompactSlice<AlleleBytes, 1>, bool) {
    if alt_col.len() == 5
        && alt_col[1..5] == *b",<*>"
        && alt_col[0] != b','
        && alt_col[0] != b'.'
    {
        let mut alt_alleles: CompactSlice<AlleleBytes, 1> = CompactSlice::new();
        alt_alleles.push(AlleleBytes::from_bytes(&alt_col[..1]));
        return (alt_alleles, true);
    }
    let mut alt_alleles: CompactVec<AlleleBytes, 1> = CompactVec::new();
    let mut saw_symbolic_non_ref = false;
    while let Some(alt) = next_delim_field(&mut alt_col, b',') {
        if alt == b"<*>" || alt == b"<NON_REF>" {
            saw_symbolic_non_ref = true;
            continue;
        }
        if alt == b"." || alt.is_empty() {
            continue;
        }
        alt_alleles.push(AlleleBytes::from_bytes(alt));
    }
    (alt_alleles.into_compact(), saw_symbolic_non_ref)
}

#[cold]
#[inline(never)]
fn pad_vcf_variant_non_ref_fields(
    k: usize,
    gt: [GenotypeAllele; 2],
    gq: u8,
    ad: &mut StackVec<u16, 10>,
    vaf: &mut StackVec<f32, 5>,
    pl: &mut StackVec<u16, 28>,
) {
    if ad.len() == 1 + k {
        ad.push(0);
    }
    if k > 0 && vaf.len() == k {
        vaf.push(0.0);
    }
    let gq_u16 = u16::from(gq);
    let fallback_high = pl.iter().copied().max().unwrap_or(990).max(990);
    if gt[1].is_none() {
        if pl.len() == 1 + k {
            let proxy_idx = (1..=k).find(|&u| {
                gt[0].index() != Some(u) && ad.get(u).copied().unwrap_or(0) == 0
            });
            let non_ref_pl = if let Some(u) = proxy_idx {
                pl[u]
            } else if gt[0].index() == Some(0) {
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
                gt[0].index() != Some(u)
                    && gt[1].index() != Some(u)
                    && ad.get(u).copied().unwrap_or(0) == 0
            });
            if let Some(u) = proxy_idx {
                for j in 0..=k {
                    pl.push(pl[crate::pl::diploid_pl_index(j, u)]);
                }
                pl.push(pl[crate::pl::diploid_pl_index(u, u)]);
            } else {
                let is_hom_ref = gt[0].index() == Some(0) && gt[1].index() == Some(0);
                pl.push(if is_hom_ref { gq_u16 } else { fallback_high });
                for _ in 1..=k {
                    pl.push(fallback_high);
                }
                pl.push(fallback_high);
            }
        }
    }
}

#[inline(always)]
fn parse_u16_fixed<const CAP: usize, const STOP_AT_COLON: bool>(
    rem: &mut &[u8],
) -> Option<([u16; CAP], u8)> {
    let bytes = *rem;
    let len = bytes.len();
    if len == 0 || (STOP_AT_COLON && bytes[0] == b':') || bytes[0] == b'.' {
        return None;
    }
    let mut out = [0u16; CAP];
    let mut n = 0usize;
    let mut i = 0usize;
    'outer: loop {
        if n >= CAP || i >= len || (STOP_AT_COLON && bytes[i] == b':') {
            return None;
        }
        let d0 = bytes[i].wrapping_sub(b'0');
        if d0 > 9 {
            return None;
        }
        let mut val: u32 = d0 as u32;
        i += 1;
        while i < len {
            let b = bytes[i];
            if b == b',' {
                out[n] = val.min(u16::MAX as u32) as u16;
                n += 1;
                i += 1;
                continue 'outer;
            }
            if STOP_AT_COLON && b == b':' {
                out[n] = val.min(u16::MAX as u32) as u16;
                n += 1;
                *rem = &bytes[i + 1..];
                return Some((out, n as u8));
            }
            let d = b.wrapping_sub(b'0');
            if d <= 9 {
                val = val.saturating_mul(10).saturating_add(d as u32);
            } else {
                return None;
            }
            i += 1;
        }
        out[n] = val.min(u16::MAX as u32) as u16;
        n += 1;
        *rem = &[];
        return Some((out, n as u8));
    }
}

#[inline(always)]
fn parse_f32_fixed<const CAP: usize>(rem: &mut &[u8]) -> Option<([f32; CAP], u8)> {
    let bytes = *rem;
    if bytes.is_empty() {
        return None;
    }
    let field_end = find_byte(bytes, b':').unwrap_or(bytes.len());
    let field = &bytes[..field_end];
    if field.is_empty() || field == b"." {
        return None;
    }
    let mut out = [0.0f32; CAP];
    let mut n = 0usize;
    let mut f_rem = field;
    while let Some(item) = next_delim_field(&mut f_rem, b',') {
        if n >= CAP {
            return None;
        }
        out[n] = parse_f32_fast(item)?;
        n += 1;
    }
    *rem = if field_end < bytes.len() {
        &bytes[field_end + 1..]
    } else {
        &[]
    };
    Some((out, n as u8))
}

#[allow(clippy::too_many_arguments)]
fn parse_variant_record(
    pos: u32,
    ref_allele_col: &[u8],
    alt_col: &[u8],
    qual_col: &[u8],
    filter_col: &[u8],
    format_col: &[u8],
    sample_col: &[u8],
    allow_vcf: bool,
) -> Result<VariantRecord> {
    let qual = parse_f32_fast(qual_col).unwrap_or(0.0);
    let filter = parse_filter_status(filter_col);

    // Zero-intermediate-buffer fast path for biallelic DeepVariant records (`ALT=...,<*>`).
    if alt_col.len() >= 5
        && alt_col.ends_with(b",<*>")
        && format_col.len() >= 18
        && format_col[0..16] == *b"GT:GQ:DP:AD:VAF:"
        && (&format_col[16..] == b"PL" || &format_col[16..] == b"PS:PL")
    {
        let a0 = &alt_col[..alt_col.len() - 4];
        if !a0.is_empty()
            && a0 != b"."
            && a0 != b"<*>"
            && a0 != b"<NON_REF>"
            && find_byte(a0, b',').is_none()
        {
            let has_ps = format_col.len() == 21;
            let mut rem = sample_col;
            let (gt, phased) = consume_gt_colon(&mut rem);
            let gq_opt = parse_u8_delim(&mut rem, b':').1;
            let dp_opt = parse_u16_delim(&mut rem, b':').1;
            if let Some(gq) = gq_opt
                && let Some(dp) = dp_opt
                && let Some((ad, ad_len)) = parse_u16_fixed::<3, true>(&mut rem)
                && let Some((vaf, vaf_len)) = parse_f32_fixed::<2>(&mut rem)
            {
                let ps = if has_ps {
                    parse_u32_delim(&mut rem, b':').1
                } else {
                    None
                };
                if let Some((pl, pl_len)) = parse_u16_fixed::<6, true>(&mut rem) {
                    return Ok(VariantRecord::from_storage(
                        pos,
                        qual,
                        filter,
                        VariantStorage::from_biallelic_raw(
                            ref_allele_col,
                            a0,
                            ad,
                            ad_len,
                            vaf,
                            vaf_len,
                            pl,
                            pl_len,
                        ),
                        gt,
                        phased,
                        gq,
                        dp,
                        None,
                        ps,
                    ));
                }
            }
        }
    }

    let ref_allele = AlleleBytes::from_bytes(ref_allele_col);
    let (alt_alleles, saw_symbolic_non_ref) = parse_alt_alleles(alt_col);

    if alt_alleles.is_empty() {
        bail!("VariantRecord at pos {} has no concrete ALT alleles", pos);
    }
    if !saw_symbolic_non_ref && !allow_vcf {
        bail!(
            "non-gVCF variant record at pos {} (ALT='{}') is missing symbolic '<*>' or '<NON_REF>' allele (input appears to be a regular VCF rather than a single-sample gVCF; pass gVCF inputs, use --pvcf for multi-sample population VCFs, or pass --allow-vcf to force merging non-gVCF inputs)",
            pos,
            String::from_utf8_lossy(alt_col)
        );
    }

    let mut gt = [GenotypeAllele::MISSING, GenotypeAllele::MISSING];
    let mut phased = false;
    let mut gq: u8 = 0;
    let mut dp_opt: Option<u16> = None;
    let mut min_dp: Option<u16> = None;
    let mut ps: Option<u32> = None;
    let mut ad: StackVec<u16, 10> = StackVec::new();
    let mut vaf: StackVec<f32, 5> = StackVec::new();
    let mut pl: StackVec<u16, 28> = StackVec::new();

    if format_col.len() >= 18
        && format_col[0..16] == *b"GT:GQ:DP:AD:VAF:"
        && (&format_col[16..] == b"PL" || &format_col[16..] == b"PS:PL")
    {
        let has_ps = format_col.len() == 21;
        let mut rem = sample_col;
        (gt, phased) = consume_gt_colon(&mut rem);
        gq = parse_u8_delim(&mut rem, b':').1.unwrap_or(0);
        dp_opt = parse_u16_delim(&mut rem, b':').1;
        parse_u16_list::<_, true>(&mut rem, &mut ad);
        parse_f32_list::<_, true>(&mut rem, &mut vaf);
        if has_ps {
            ps = parse_u32_delim(&mut rem, b':').1;
        }
        parse_u16_list::<_, true>(&mut rem, &mut pl);
    } else {
        for (k, v) in format_col
            .split(|&b| b == b':')
            .zip(sample_col.split(|&b| b == b':'))
        {
            match k {
                b"GT" => {
                    let (parsed_gt, is_phased, _missing) = parse_gt(v);
                    gt = parsed_gt;
                    phased = is_phased;
                }
                b"GQ" => gq = parse_u8_clamped(v).unwrap_or(0),
                b"DP" => dp_opt = parse_u16_clamped(v),
                b"MIN_DP" => min_dp = parse_u16_clamped(v),
                b"PS" => ps = parse_u32_fast(v),
                b"AD" => {
                    let mut vr = v;
                    parse_u16_list::<_, false>(&mut vr, &mut ad);
                }
                b"VAF" => {
                    let mut vr = v;
                    parse_f32_list::<_, false>(&mut vr, &mut vaf);
                }
                b"PL" => {
                    let mut vr = v;
                    parse_u16_list::<_, false>(&mut vr, &mut pl);
                }
                _ => {}
            }
        }
    }

    if !saw_symbolic_non_ref {
        pad_vcf_variant_non_ref_fields(alt_alleles.len(), gt, gq, &mut ad, &mut vaf, &mut pl);
    }

    let dp = dp_opt.or(min_dp).unwrap_or(0);

    Ok(VariantRecord::from_storage(
        pos,
        qual,
        filter,
        VariantStorage::from_parts(
            ref_allele,
            alt_alleles,
            CompactSlice::from_slice(&ad),
            CompactSlice::from_slice(&vaf),
            CompactSlice::from_slice(&pl),
        ),
        gt,
        phased,
        gq,
        dp,
        min_dp,
        ps,
    ))
}

/// Slices a single sample's parsed DeepVariant records across a Macro-Region `[region_start, region_end]`
/// into fixed-size Micro-Windows (e.g., 131,072 bp), clamping any boundary-crossing `RefBlock`s
/// or deletions so every Micro-Window is 100% self-contained.
pub struct RegionWindowPacker {
    pub region_start: u32,
    pub region_end: u32,
    pub window_size: u32,
    pub windows: Vec<PackedWindowBuffer>,
    cur_win_idx: usize,
    cur_win_start: u32,
    cur_win_end: u32,
    ref_block_cap_hint: usize,
    variant_cap_hint: usize,
    window_shift: u8,
}

/// Compares all non-coordinate `RefBlock` attributes via fixed-width integer loads
/// while ignoring the trailing 3 `reserved` padding bytes (avoiding `libc::memcmp`).
#[inline(always)]
fn ref_block_attrs_equal(a: &RefBlock, b: &RefBlock) -> bool {
    a.same_attrs(b)
}

#[inline(always)]
fn push_or_coalesce_ref_block(blocks: &mut Vec<RefBlock>, sub_block: RefBlock, cap_hint: usize) {
    match blocks.last_mut() {
        Some(last) => {
            if last.end.saturating_add(1) == sub_block.start && ref_block_attrs_equal(last, &sub_block)
            {
                last.end = sub_block.end;
                return;
            }
        }
        None => {
            if cap_hint > 0 {
                blocks.reserve(cap_hint);
            }
        }
    }
    blocks.push(sub_block);
}

impl RegionWindowPacker {
    pub fn new(region_start: u32, region_end: u32, window_size: u32) -> Self {
        Self::with_capacity_hints(region_start, region_end, window_size, 0, 0)
    }

    pub fn with_capacity_hints(
        region_start: u32,
        region_end: u32,
        window_size: u32,
        ref_block_cap_hint: usize,
        variant_cap_hint: usize,
    ) -> Self {
        assert!(region_start >= 1 && region_end >= region_start && window_size >= 1);
        let span = region_end - region_start + 1;
        let num_windows = span.div_ceil(window_size) as usize;
        let cur_win_start = region_start;
        let cur_win_end = region_start.saturating_add(window_size - 1).min(region_end);
        let window_shift = if window_size.is_power_of_two() {
            window_size.trailing_zeros() as u8
        } else {
            u8::MAX
        };
        Self {
            region_start,
            region_end,
            window_size,
            windows: vec![PackedWindowBuffer::new(); num_windows],
            cur_win_idx: 0,
            cur_win_start,
            cur_win_end,
            ref_block_cap_hint,
            variant_cap_hint,
            window_shift,
        }
    }

    #[inline(always)]
    fn div_window(&self, offset: u32) -> u32 {
        if self.window_shift != u8::MAX {
            offset >> self.window_shift
        } else {
            offset / self.window_size
        }
    }

    /// Returns `(window_start, window_end)` (1-based inclusive) for local window index `w_idx`.
    #[inline]
    pub fn window_bounds(&self, w_idx: usize) -> (u32, u32) {
        let w_start = self.region_start + (w_idx as u32) * self.window_size;
        let w_end = (w_start + self.window_size - 1).min(self.region_end);
        (w_start, w_end)
    }

    /// Inserts a `RefBlock`, clamping and duplicating it into every Micro-Window it overlaps.
    #[inline(always)]
    pub fn push_ref_block(&mut self, block: RefBlock) {
        if block.start >= self.cur_win_start
            && block.end <= self.cur_win_end
            && block.start <= block.end
        {
            push_or_coalesce_ref_block(
                &mut self.windows[self.cur_win_idx].ref_blocks,
                block,
                self.ref_block_cap_hint,
            );
            return;
        }
        self.push_ref_block_slow(block);
    }

    #[cold]
    #[inline(never)]
    fn push_ref_block_slow(&mut self, block: RefBlock) {
        if block.end < block.start || block.end < self.region_start || block.start > self.region_end {
            return;
        }
        let clamped_start = block.start.max(self.region_start);
        let clamped_end = block.end.min(self.region_end);

        let first_win = self.div_window(clamped_start - self.region_start) as usize;
        let last_win = self.div_window(clamped_end - self.region_start) as usize;

        for w_idx in first_win..=last_win {
            let (w_start, w_end) = self.window_bounds(w_idx);
            if let Some(sub_block) = block.clamp(w_start, w_end) {
                push_or_coalesce_ref_block(
                    &mut self.windows[w_idx].ref_blocks,
                    sub_block,
                    self.ref_block_cap_hint,
                );
            }
        }
        if last_win < self.windows.len() {
            self.cur_win_idx = last_win;
            let (ws, we) = self.window_bounds(last_win);
            self.cur_win_start = ws;
            self.cur_win_end = we;
        }
    }

    /// Inserts a `VariantRecord` into every Micro-Window overlapped by `[record.pos, record.end_pos()]`.
    #[inline(always)]
    pub fn push_variant(&mut self, record: VariantRecord) {
        let end_pos = record.end_pos();
        if record.pos >= self.cur_win_start && end_pos <= self.cur_win_end {
            let variants = &mut self.windows[self.cur_win_idx].variants;
            if variants.is_empty() && self.variant_cap_hint > 0 {
                variants.reserve(self.variant_cap_hint);
            }
            variants.push(record);
            return;
        }
        self.push_variant_slow(record, end_pos);
    }

    #[cold]
    #[inline(never)]
    fn push_variant_slow(&mut self, record: VariantRecord, end_pos: u32) {
        if end_pos < self.region_start || record.pos > self.region_end {
            return;
        }

        let clamped_start = record.pos.max(self.region_start);
        let clamped_end = end_pos.min(self.region_end);

        let first_win = self.div_window(clamped_start - self.region_start) as usize;
        let last_win = self.div_window(clamped_end - self.region_start) as usize;

        for w_idx in first_win..last_win {
            let variants = &mut self.windows[w_idx].variants;
            if variants.is_empty() && self.variant_cap_hint > 0 {
                variants.reserve(self.variant_cap_hint);
            }
            variants.push(record.clone());
        }
        let last_variants = &mut self.windows[last_win].variants;
        if last_variants.is_empty() && self.variant_cap_hint > 0 {
            last_variants.reserve(self.variant_cap_hint);
        }
        last_variants.push(record);
        if first_win < self.windows.len() {
            self.cur_win_idx = first_win;
            let (ws, we) = self.window_bounds(first_win);
            self.cur_win_start = ws;
            self.cur_win_end = we;
        }
    }

    /// Consumes the packer and returns `(global_window_id, PackedWindowBuffer)` for all
    /// non-empty Micro-Windows in `[region_start, region_end]`.
    pub fn into_non_empty_windows(self) -> Vec<(u32, PackedWindowBuffer)> {
        let base_window_id = self.div_window(self.region_start - 1);
        self.windows
            .into_iter()
            .enumerate()
            .filter_map(|(w_idx, mut buf)| {
                if buf.is_empty() {
                    None
                } else {
                    if buf.ref_blocks.capacity() > buf.ref_blocks.len().saturating_mul(4) + 256 {
                        buf.ref_blocks.shrink_to_fit();
                    }
                    if buf.variants.capacity() > buf.variants.len().saturating_mul(4) + 64 {
                        buf.variants.shrink_to_fit();
                    }
                    Some((base_window_id + w_idx as u32, buf))
                }
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compact_slice;

    fn parse_gvcf_line<'a>(line: &'a [u8]) -> Result<Option<ParsedGvcfRecord<'a>>> {
        let line = strip_cr(line);
        if line.is_empty() || line[0] == b'#' {
            return Ok(None);
        }
        let mut rem = line;
        let chrom = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing CHROM"))?;
        parse_gvcf_line_after_chrom(chrom, rem)
    }

    #[test]
    fn test_parse_deepvariant_ref_block_line() {
        let line = b"chr1\t10001\t.\tT\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:PL\t0/0:50:28:0,60,599";
        let parsed = parse_gvcf_line(line).unwrap().unwrap();
        match parsed {
            ParsedGvcfRecord::RefBlock { chrom, block } => {
                assert_eq!(chrom, b"chr1");
                assert_eq!(block.start, 10001);
                assert_eq!(block.end, 10495);
                assert_eq!(block.gq, 50);
                assert_eq!(block.dp, 28);
                assert_eq!(block.min_dp, 28);
                assert_eq!(block.pl_01, 60);
                assert_eq!(block.pl_11, 599);
                assert!(!block.is_missing());
            }
            _ => panic!("Expected RefBlock"),
        }

        // Reference block with both DP and MIN_DP (`GT:DP:GQ:MIN_DP:PL`)
        let line_dp =
            b"chr1\t10001\t.\tT\t<*>\t0\tPASS\tEND=10495\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:28:0,60,599";
        let parsed_dp = parse_gvcf_line(line_dp).unwrap().unwrap();
        match parsed_dp {
            ParsedGvcfRecord::RefBlock { block, .. } => {
                assert_eq!(block.dp, 34);
                assert_eq!(block.min_dp, 28);
                assert_eq!(block.gq, 50);
                assert_eq!(block.filter_status(), FilterStatus::Pass);
            }
            _ => panic!("Expected RefBlock"),
        }
    }

    #[test]
    fn test_parse_deepvariant_variant_line() {
        let line = b"chr1\t10496\t.\tC\tT,<*>\t42.6\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t0|1:42:31:15,16,0:0.516129,0:420,0,390,460,430,990:10001";
        let parsed = parse_gvcf_line(line).unwrap().unwrap();
        match parsed {
            ParsedGvcfRecord::Variant { chrom, record } => {
                assert_eq!(chrom, b"chr1");
                assert_eq!(record.pos, 10496);
                assert!((record.qual - 42.6).abs() < 1e-4);
                assert_eq!(record.filter, FilterStatus::Pass);
                assert_eq!(record.ref_bytes(), b"C");
                assert_eq!(record.alt_count(), 1);
                assert_eq!(record.alt_bytes(0), b"T");
                assert_eq!(record.gt, [GenotypeAllele::REF, GenotypeAllele::allele(1)]);
                assert!(record.phased());
                assert_eq!(record.gq, 42);
                assert_eq!(record.dp, 31);
                assert_eq!(record.min_dp(), None);
                assert_eq!(record.ps(), Some(10001));
                assert_eq!(record.ad(), &[15, 16, 0]);
                assert_eq!(record.pl(), &[420, 0, 390, 460, 430, 990]);
            }
            _ => panic!("Expected Variant"),
        }
    }

    #[test]
    fn test_window_packer_clamps_cross_boundary_ref_blocks() {
        let mut packer = RegionWindowPacker::new(1, 250_000, 100_000);
        assert_eq!(packer.windows.len(), 3);

        // Block spanning across Window 0 (1..=100,000) and Window 1 (100,001..=200,000)
        packer.push_ref_block(RefBlock::new(90_000, 110_000, 25, 45, 450, 45, 0));

        assert_eq!(packer.windows[0].ref_blocks.len(), 1);
        assert_eq!(packer.windows[0].ref_blocks[0].start, 90_000);
        assert_eq!(packer.windows[0].ref_blocks[0].end, 100_000);

        assert_eq!(packer.windows[1].ref_blocks.len(), 1);
        assert_eq!(packer.windows[1].ref_blocks[0].start, 100_001);
        assert_eq!(packer.windows[1].ref_blocks[0].end, 110_000);

        assert!(packer.windows[2].ref_blocks.is_empty());
    }

    #[test]
    fn test_window_packer_shift_and_variant_fast_path() {
        assert_eq!(std::mem::size_of::<RegionWindowPacker>(), 72);

        let mk_var = |pos: u32, ref_b: &[u8]| VariantRecord::from_parts(pos, 30.0, FilterStatus::Pass, AlleleBytes::from_slice(ref_b), compact_slice![AlleleBytes::from_slice(b"A")], compact_slice![10, 10], compact_slice![0.5], compact_slice![100, 0, 100, 120, 120, 120], [GenotypeAllele::REF, GenotypeAllele::allele(1)], false, 30, 20, None, None);

        for window_size in [8u32, 10u32] {
            let mut packer = RegionWindowPacker::new(17, 48, window_size);
            packer.push_variant(mk_var(10, b"C")); // before region
            packer.push_variant(mk_var(17, b"C")); // active-window fast path
            packer.push_variant(mk_var(17 + window_size - 2, b"CCCC")); // spans w0 -> w1
            packer.push_variant(mk_var(17 + window_size + 1, b"G")); // w1
            packer.push_variant(mk_var(50, b"T")); // after region
            let wins = packer.into_non_empty_windows();
            let base = 16 / window_size;
            assert_eq!(wins.len(), 2);
            assert_eq!(wins[0].0, base);
            assert_eq!(wins[0].1.variants.len(), 2);
            assert_eq!(wins[1].0, base + 1);
            assert_eq!(wins[1].1.variants.len(), 2);
        }
    }

    #[test]
    fn test_parse_med_dp_missing_ref_block_pl00_and_nocall_variant() {
        let rb_line =
            b"25\t2701\t.\tC\t<*>\t0\t.\tEND=2701\tGT:GQ:MIN_DP:MED_DP:PL\t./.:0:448:448:29,0,2369";
        match parse_gvcf_line(rb_line).unwrap().unwrap() {
            ParsedGvcfRecord::RefBlock { chrom, block } => {
                assert_eq!(chrom, b"25");
                assert_eq!(block.start, 2701);
                assert_eq!(block.end, 2701);
                assert!(block.is_missing());
                assert!(block.has_gq());
                assert_eq!(block.gq, 0);
                assert_eq!(block.min_dp, 448);
                assert_eq!(block.dp, 448);
                assert_eq!(block.pl_array(), [29, 0, 2369]);
            }
            _ => panic!("Expected RefBlock"),
        }

        let rb_med =
            b"25\t4\t.\tA\t<*>\t0\t.\tEND=18\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:314:325:0,300,2999";
        match parse_gvcf_line(rb_med).unwrap().unwrap() {
            ParsedGvcfRecord::RefBlock { block, .. } => {
                assert!(!block.is_missing());
                assert!(block.has_gq());
                assert_eq!(block.min_dp, 314);
                assert_eq!(block.dp, 325);
                assert_eq!(block.pl_array(), [0, 300, 2999]);
            }
            _ => panic!("Expected RefBlock"),
        }

        let nocall_var = b"25\t241\t.\tC\tG,<*>\t2.6\tNoCall\t.\tGT:GQ:DP:AD:VAF:PL\t./.:3:330:119,199,0:0.60303,0:0,2,7,990,990,990";
        match parse_gvcf_line(nocall_var).unwrap().unwrap() {
            ParsedGvcfRecord::Variant { record, .. } => {
                assert_eq!(record.filter, FilterStatus::NoCall);
                assert_eq!(record.gq, 3);
                assert_eq!(record.dp, 330);
                assert_eq!(record.gt, [GenotypeAllele::MISSING, GenotypeAllele::MISSING]);
                assert_eq!(record.pl(), &[0, 2, 7, 990, 990, 990]);
            }
            _ => panic!("Expected Variant"),
        }
    }

    #[test]
    fn test_canonical_ref_block_and_fast_parsers_match_general_path() {
        let cases: &[&[u8]] = &[
            b"10001\t.\tT\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,60,599",
            b"10001\t.\tA\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,0,0",
            b"10001\t.\tC\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0|0:.:.:20:0,60,600\r",
            b"10001\t.\tG\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t./.:0:448:448:29,0,2369",
            b"10001\t.\tA\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:PL\t0:45:18:19:0,990,990",
            b"10001\t.\tC\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:PL\t0/0:999:70000:0,80000,9999999999",
            b"10001\t.\tT\t<*>\t0\t.\tEND=10495\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:28:0,60,599:100",
        ];

        let mut state = SampleParserState::default();
        for &after in cases {
            let ParsedGvcfRecord::RefBlock { block: fast, .. } =
                parse_gvcf_line_after_chrom(b"chr1", after).unwrap().unwrap()
            else {
                panic!("expected RefBlock from fast path");
            };

            let mut eol_buf = after.to_vec();
            eol_buf.push(b'\n');
            let StreamRecord::RefBlock(stream_blk, consumed) =
                parse_record_after_chrom_eol(&eol_buf, &mut state).unwrap()
            else {
                panic!("expected RefBlock from stream path");
            };
            assert_eq!(consumed, eol_buf.len());
            assert_eq!(fast, stream_blk);

            // Swap `0\t.\tEND=` -> `0\tPASS\tEND=` so general fallback parser runs too.
            let s = String::from_utf8(after.to_vec()).unwrap();
            let slow_after = s.replacen("\t0\t.\tEND=", "\t0\tPASS\tEND=", 1);
            let ParsedGvcfRecord::RefBlock { block: slow, .. } =
                parse_gvcf_line_after_chrom(b"chr1", slow_after.as_bytes()).unwrap().unwrap()
            else {
                panic!("expected RefBlock from general path");
            };
            assert_eq!(fast, slow, "mismatch for case: {s}");
        }

        // Verify `parse_u32_delim`, `parse_u8_delim`, and `parse_u16_delim` edge cases
        let mut r = b".:123".as_slice();
        assert_eq!(parse_u32_delim(&mut r, b':'), (true, None));
        assert_eq!(r, b"123");

        let mut r = b"12a:4".as_slice();
        assert_eq!(parse_u32_delim(&mut r, b':'), (true, None));
        assert_eq!(r, b"4");

        let mut r = b"99999999999999999999:5".as_slice();
        assert_eq!(parse_u32_delim(&mut r, b':'), (true, Some(u32::MAX)));
        assert_eq!(r, b"5");

        for (input, delim, exp_u8, exp_u16, rem_exp) in [
            (b"".as_slice(), b':', (false, None), (false, None), b"".as_slice()),
            (b".:123".as_slice(), b':', (true, None), (true, None), b"123".as_slice()),
            (b":123".as_slice(), b':', (true, None), (true, None), b"123".as_slice()),
            (b"0:x".as_slice(), b':', (true, Some(0)), (true, Some(0)), b"x".as_slice()),
            (b"99".as_slice(), b':', (true, Some(99)), (true, Some(99)), b"".as_slice()),
            (b"256".as_slice(), b':', (true, Some(255)), (true, Some(256)), b"".as_slice()),
            (b"9999:r".as_slice(), b':', (true, Some(255)), (true, Some(9999)), b"r".as_slice()),
            (b"12a:4".as_slice(), b':', (true, None), (true, None), b"4".as_slice()),
            (b"70000:5".as_slice(), b':', (true, Some(255)), (true, Some(65535)), b"5".as_slice()),
        ] {
            let mut r8 = input;
            assert_eq!(parse_u8_delim(&mut r8, delim), exp_u8);
            assert_eq!(r8, rem_exp);
            let mut r16 = input;
            assert_eq!(parse_u16_delim(&mut r16, delim), exp_u16);
            assert_eq!(r16, rem_exp);
        }

        // Verify `parse_u16_delim_fast`, `parse_u16_eol_fast`, `parse_ref_block_pl`, and `parse_ref_block_pl_eol`
        for (input, exp, rem_exp) in [
            (b"".as_slice(), None, b"".as_slice()),
            (b".".as_slice(), None, b".".as_slice()),
            (b":next".as_slice(), None, b":next".as_slice()),
            (b"0:x".as_slice(), Some(0), b"x".as_slice()),
            (b"50:28:30".as_slice(), Some(50), b"28:30".as_slice()),
            (b"12345:y".as_slice(), Some(12345), b"y".as_slice()),
            (b"80000:z".as_slice(), Some(u16::MAX), b"z".as_slice()),
            (b"123456:w".as_slice(), None, b"123456:w".as_slice()),
            (b"12\nnext:".as_slice(), None, b"12\nnext:".as_slice()),
        ] {
            let mut r = input;
            assert_eq!(parse_u16_delim_fast(&mut r, b':'), exp);
            assert_eq!(r, rem_exp);
        }

        for (input, exp) in [
            (b"".as_slice(), None),
            (b"5".as_slice(), None),
            (b".\n".as_slice(), None),
            (b"0\n".as_slice(), Some((0, 2))),
            (b"0\r\n".as_slice(), Some((0, 3))),
            (b"599\n".as_slice(), Some((599, 4))),
            (b"80000\n".as_slice(), Some((u16::MAX, 6))),
            (b"80000\r\n".as_slice(), Some((u16::MAX, 7))),
            (b"123456\n".as_slice(), None),
            (b"5\r".as_slice(), None),
        ] {
            assert_eq!(parse_u16_eol_fast(input), exp);
        }

        for (input, exp) in [
            (b"0,0,0".as_slice(), (0, 0, 0)),
            (b"0,60,599".as_slice(), (0, 60, 599)),
            (b"0,80000,9999999999".as_slice(), (0, 65535, 65535)),
            (b"29,0,2369".as_slice(), (29, 0, 2369)),
            (b"80000,0,2369".as_slice(), (u16::MAX, 0, 2369)),
            (b"123456,0,2369".as_slice(), (u16::MAX, 0, 2369)),
        ] {
            assert_eq!(parse_ref_block_pl(input, false), exp);
        }
        assert_eq!(parse_ref_block_pl_eol(b"0,60,599\n"), Some((0, 60, 599, 9)));
        assert_eq!(parse_ref_block_pl_eol(b"0,0,0\r\n"), Some((0, 0, 0, 7)));
        assert_eq!(parse_ref_block_pl_eol(b"0,80000,80000\n"), Some((0, 65535, 65535, 14)));
        assert_eq!(parse_ref_block_pl_eol(b"29,0,2369\n"), Some((29, 0, 2369, 10)));
        assert_eq!(
            parse_ref_block_pl_eol(b"80000,0,2369\r\n"),
            Some((u16::MAX, 0, 2369, 14))
        );
        assert_eq!(parse_ref_block_pl_eol(b"123456,0,2369\n"), None);
        assert_eq!(parse_ref_block_pl_eol(b".,0,2369\n"), None);
        assert_eq!(parse_ref_block_pl_eol(b"0,50\n"), None);
        assert_eq!(parse_ref_block_pl_eol(b"12,0\n"), None);
        assert_eq!(parse_ref_block_pl_eol(b"29,0,2369:100\n"), None);

        // Verify `parse_ad_slice`, `parse_pl_slice`, and `parse_vaf_slice` edge cases & colon stop
        let mut pl = Vec::new();
        parse_pl_slice(b"0,45,1800,", &mut pl);
        assert_eq!(pl.as_slice(), &[0, 45, 1800, 0]);

        for list_in in [
            b"".as_slice(),
            b".".as_slice(),
            b",".as_slice(),
            b",5".as_slice(),
            b".,5".as_slice(),
            b"12a,5".as_slice(),
            b"0,45,1800".as_slice(),
            b"0,45,1800,".as_slice(),
            b"70000,99999999999999999999".as_slice(),
        ] {
            let mut fast_ad: Vec<u16> = Vec::new();
            parse_ad_slice(list_in, &mut fast_ad);

            let mut expected_ad: Vec<u16> = Vec::new();
            if list_in != b"." && !list_in.is_empty() {
                let mut v = list_in;
                let had_trailing = v.last() == Some(&b',');
                while !v.is_empty() {
                    let (_, val) = parse_u16_delim(&mut v, b',');
                    expected_ad.push(val.unwrap_or(0));
                }
                if had_trailing {
                    expected_ad.push(0);
                }
            }
            assert_eq!(fast_ad, expected_ad, "AD mismatch for {:?}", list_in);

            let mut colon_in = list_in.to_vec();
            colon_in.extend_from_slice(b":NEXT");
            let mut rem = colon_in.as_slice();
            let mut fast_colon: StackVec<u16, 10> = StackVec::new();
            parse_u16_list::<_, true>(&mut rem, &mut fast_colon);
            assert_eq!(fast_colon.as_slice(), expected_ad.as_slice(), "AD colon mismatch for {:?}", list_in);
            assert_eq!(rem, b"NEXT");
        }

        for vaf_in in [
            b"".as_slice(),
            b".".as_slice(),
            b"0".as_slice(),
            b"0,0.5".as_slice(),
            b"0.5".as_slice(),
            b"0.60303,0".as_slice(),
            b",".as_slice(),
            b"0.5,".as_slice(),
            b",0.5".as_slice(),
            b".5,1e-4,.,1.2.3,0.12345678901234".as_slice(),
        ] {
            let mut fast_vaf: Vec<f32> = Vec::new();
            parse_vaf_slice(vaf_in, &mut fast_vaf);
            let mut slow_vaf: Vec<f32> = Vec::new();
            if vaf_in != b"." && !vaf_in.is_empty() {
                let mut rem = vaf_in;
                while let Some(item) = next_delim_field(&mut rem, b',') {
                    slow_vaf.push(parse_f32_fast(item).unwrap_or(0.0));
                }
            }
            assert_eq!(fast_vaf, slow_vaf, "VAF mismatch for {:?}", vaf_in);

            let mut colon_in = vaf_in.to_vec();
            colon_in.extend_from_slice(b":PL");
            let mut rem = colon_in.as_slice();
            let mut fast_colon: StackVec<f32, 5> = StackVec::new();
            parse_f32_list::<_, true>(&mut rem, &mut fast_colon);
            assert_eq!(fast_colon.as_slice(), slow_vaf.as_slice(), "VAF colon mismatch for {:?}", vaf_in);
            assert_eq!(rem, b"PL");
        }
    }

    #[test]
    fn test_window_packer_capacity_hints_and_active_window_coalescing() {
        let mut packer = RegionWindowPacker::with_capacity_hints(1, 250_000, 100_000, 32, 4);
        packer.push_ref_block(RefBlock::new(1, 50, 25, 45, 450, 45, 0));
        packer.push_ref_block(RefBlock::new(51, 100, 25, 45, 450, 45, 0));
        packer.push_ref_block(RefBlock::new(100_001, 100_500, 30, 50, 500, 50, 0));
        packer.push_ref_block(RefBlock::new(100_501, 101_000, 30, 50, 500, 50, 0));

        assert_eq!(packer.windows[0].ref_blocks.capacity(), 32);
        assert_eq!(packer.windows[1].ref_blocks.capacity(), 32);
        assert!(packer.windows[2].ref_blocks.is_empty());

        let windows = packer.into_non_empty_windows();
        assert_eq!(windows.len(), 2);
        assert_eq!(windows[0].1.ref_blocks.len(), 1);
        assert_eq!(windows[0].1.ref_blocks[0].end, 100);
        assert_eq!(windows[1].1.ref_blocks.len(), 1);
        assert_eq!(windows[1].1.ref_blocks[0].start, 100_001);
        assert_eq!(windows[1].1.ref_blocks[0].end, 101_000);
    }

    #[test]
    fn test_swar_parse_u32_tab_fast_and_unified_stream_parser() {
        // Test SWAR 8-digit helper across all 256 byte values at every lane position
        assert_eq!(parse_8_digits_swar(u64::from_le_bytes(*b"00000000")), Some(0));
        assert_eq!(parse_8_digits_swar(u64::from_le_bytes(*b"99999999")), Some(99_999_999));
        assert_eq!(parse_8_digits_swar(u64::from_le_bytes(*b"12345678")), Some(12_345_678));
        for lane in 0..8 {
            for b in 0u8..=255 {
                let mut bytes = *b"12345678";
                bytes[lane] = b;
                let res = parse_8_digits_swar(u64::from_le_bytes(bytes));
                if b.is_ascii_digit() {
                    assert!(res.is_some(), "expected Some for lane={lane}, byte={b:#x}");
                } else {
                    assert_eq!(res, None, "expected None for lane={lane}, byte={b:#x}");
                }
            }
        }

        // Test `parse_u32_tab_fast` across 1..=12 digits (below, at, and above SWAR threshold)
        for &(val_str, expected) in &[
            ("1\trest", Some((1u32, "rest"))),
            ("9999999\trest", Some((9_999_999, "rest"))),
            ("10000000\trest", Some((10_000_000, "rest"))),
            ("99999999\trest", Some((99_999_999, "rest"))),
            ("123456789\trest", Some((123_456_789, "rest"))),
            ("158534110\trest", Some((158_534_110, "rest"))),
            ("4294967295\trest", Some((u32::MAX, "rest"))),
            ("99999999999\trest", Some((u32::MAX, "rest"))),
            ("1234567890", None),
            ("1234a678\trest", None),
        ] {
            let mut rem = val_str.as_bytes();
            let got = parse_u32_tab_fast(&mut rem);
            match expected {
                Some((v, r)) => {
                    assert_eq!(got, Some(v), "for input {val_str:?}");
                    assert_eq!(rem, r.as_bytes());
                }
                None => assert_eq!(got, None, "for input {val_str:?}"),
            }
        }

        // Test hot/cold split stream parser across schemas, rare tails, variants, and \r\n
        let stream_after_chrom = concat!(
            "10000001\t.\tT\t<*>\t0\t.\tEND=10000495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,60,599\n",
            "10000002\t.\tT\t<*>\t0\t.\tEND=10000496\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,60,599\r\n",
            "10000496\t.\tA\t<*>\t0\t.\tEND=123456789\tGT:GQ:MIN_DP:PL\t./.:0:448:0,0,0\r\n",
            "10000497\t.\tA\t<*>\t0\t.\tEND=123456790\tGT:GQ:MIN_DP:PL\t0/0:50:28:0,60,599\n",
            "10000500\t.\tC\t<*>\t0\t.\tEND=10000550\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:28:0,60,599\n",
            "10000501\t.\tC\t<*>\t0\t.\tEND=10000551\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:28:0,60,599\r\n",
            "10000551\t.\tC\t<*>\t0\t.\tEND=10000600\tGT:GQ:MIN_DP:MED_DP:PL\t0|0:.:.:20:0,60,600\n",
            "10000601\t.\tG\t<*>\t0\t.\tEND=10000650\tGT:GQ:MIN_DP:MED_DP:PL\t./.:0:448:448:29,0,2369\n",
            "10000651\t.\tA\t<*>\t0\t.\tEND=10000700\tGT:GQ:MIN_DP:PL\t0:45:18:0,990,990\r\n",
            "10000701\t.\tT\t<*>\t0\t.\tEND=10000750\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,80000,9999999999\n",
            "10000751\t.\tA\t<NON_REF>\t0\tPASS\tEND=10000800;FOO=1\tGT:GQ:MIN_DP:PS:PL\t0|0:40:25:100:0,50,500\n",
            "10000801\t.\tA\tG,<*>\t45.5\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:45:30:15,15,0:0.5,0:450,0,450,500,500,990\n",
            "10000802\t.\tCT\tC,CTT,<*>\t30\tLowQual\t.\tGT:GQ:DP:AD:VAF:PS:PL\t1|2:30:20:2,9,9,0:0.45,0.45,0:10000801:500,400,200,400,0,300,600,500,500,800\r\n",
            "10000803\t.\tG\tT,<NON_REF>\t0\t.\t.\tGT:DP:GQ:AD:VAF:PL\t1/1:18:35:0,18,0:1,0:600,60,0,700,70,750\n",
        );

        let mut state = SampleParserState::default();
        let mut cursor = stream_after_chrom.as_bytes();
        let mut fast_hits = Vec::new();
        let mut seen_hints = Vec::new();
        while !cursor.is_empty() {
            let nl = cursor.iter().position(|&b| b == b'\n').unwrap();
            let line_no_nl = &cursor[..nl];
            let expected = parse_gvcf_line_after_chrom(b"chr1", line_no_nl).unwrap().unwrap();
            let fast_res = parse_fast_after_chrom_eol(cursor, &state).unwrap();
            fast_hits.push(matches!(fast_res, FastStreamParse::RefBlock { .. }));
            let got = match fast_res {
                FastStreamParse::RefBlock { block, consumed } => {
                    StreamRecord::RefBlock(block, consumed)
                }
                FastStreamParse::NeedSlowPath {
                    pos,
                    after_pos_offset,
                    canonical_sample,
                } => parse_slow_after_pos_eol(
                    cursor,
                    pos,
                    after_pos_offset,
                    canonical_sample,
                    &mut state,
                )
                .unwrap(),
            };
            seen_hints.push(state.ref_format_hint);
            let (got_consumed, matches_expected) = match (got, expected) {
                (
                    StreamRecord::RefBlock(gb, consumed),
                    ParsedGvcfRecord::RefBlock { block: eb, .. },
                ) => (consumed, gb == eb),
                (
                    StreamRecord::Variant(gv, consumed),
                    ParsedGvcfRecord::Variant { record: ev, .. },
                ) => (consumed, gv == ev),
                _ => panic!("record kind mismatch"),
            };
            assert!(matches_expected, "record value mismatch at offset {}", stream_after_chrom.len() - cursor.len());
            assert_eq!(got_consumed, nl + 1);
            cursor = &cursor[got_consumed..];
        }
        // Lines 0, 1 (MedDp), 3 (MinDp after line 2 hint switch), 5 (Dp after line 4 hint switch),
        // and 7 (MedDp `./.` with PL[0] != 0 after line 6 switch) must hit the inline fast path,
        // while line 8 (haploid GT + schema switch) and line 9 (>5-digit PL) return NeedSlowPath.
        assert_eq!(
            fast_hits,
            [
                true, true, false, true, false, true, false, true, false, false, false, false,
                false, false
            ]
        );
        assert_eq!(
            seen_hints[..6],
            [
                RefFormatSchema::MedDp,
                RefFormatSchema::MedDp,
                RefFormatSchema::MinDp,
                RefFormatSchema::MinDp,
                RefFormatSchema::Dp,
                RefFormatSchema::Dp,
            ]
        );

        // Truncated lines without '\n' must return Err without panicking or crossing boundaries
        for bad in [
            &b"10001\t.\tT\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,60,599"[..],
            b"10001\t.\tT\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,60,599\r",
            b"10001\t.\tC\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:.:.:20:0,60,600",
            b"10001\t.\tA\tG,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:20:10,10,0:0.5,0:300,0,300,300,300,300",
            b"10001\tmissing_tab\n0/0:50:28",
        ] {
            assert!(
                parse_record_after_chrom_eol(bad, &mut SampleParserState::default()).is_err(),
                "expected Err for {:?}",
                String::from_utf8_lossy(bad)
            );
        }

        // Verify ref_block_attrs_equal ignores reserved bytes
        let a = RefBlock::new(1, 50, 25, 45, 450, 45, 0);
        let mut b = a;
        b.reserved = [0xAA, 0xBB, 0xCC];
        assert!(ref_block_attrs_equal(&a, &b));
        b.filter = FilterStatus::LowQual as u8;
        assert!(!ref_block_attrs_equal(&a, &b));
    }

    #[test]
    fn test_deepvariant_1_10_format_varieties() {
        // 1) DV 1.10+ without MED_DP (`GT:GQ:MIN_DP:PL`): first ref block adapts hint to MinDp,
        //    then 0/0, ./. (PL[0] != 0), and zero-depth ./. all hit FastStreamParse::RefBlock.
        let min_dp_lines: &[&[u8]] = &[
            b"10001001\t.\tT\t<*>\t0\t.\tEND=10001050\tGT:GQ:MIN_DP:PL\t0/0:50:16:0,48,479\n",
            b"10001051\t.\tA\t<*>\t0\t.\tEND=10001060\tGT:GQ:MIN_DP:PL\t./.:0:17:8,0,398\n",
            b"10001061\t.\tC\t<*>\t0\t.\tEND=10001070\tGT:GQ:MIN_DP:PL\t0/0:45:19:0,54,539\n",
            b"10001071\t.\tG\t<*>\t0\t.\tEND=10001080\tGT:GQ:MIN_DP:PL\t./.:0:0:0,0,0\n",
        ];
        let mut min_dp_state = SampleParserState::default();
        let mut min_dp_hits = Vec::new();
        let mut min_dp_blocks = Vec::new();
        for &after in min_dp_lines {
            let mut full_line = b"1\t".to_vec();
            full_line.extend_from_slice(&after[..after.len() - 1]);
            let ParsedGvcfRecord::RefBlock { block: expected, .. } =
                parse_gvcf_line(&full_line).unwrap().unwrap()
            else {
                panic!("expected RefBlock");
            };

            let slow_after = String::from_utf8(after[..after.len() - 1].to_vec())
                .unwrap()
                .replacen("\t0\t.\tEND=", "\t0\tPASS\tEND=", 1);
            let ParsedGvcfRecord::RefBlock { block: fallback, .. } =
                parse_gvcf_line_after_chrom(b"1", slow_after.as_bytes()).unwrap().unwrap()
            else {
                panic!("expected RefBlock from fallback");
            };
            assert_eq!(expected, fallback);

            let res = parse_fast_after_chrom_eol(after, &min_dp_state).unwrap();
            min_dp_hits.push(matches!(res, FastStreamParse::RefBlock { .. }));
            let StreamRecord::RefBlock(stream_blk, consumed) = (match res {
                FastStreamParse::RefBlock { block, consumed } => {
                    StreamRecord::RefBlock(block, consumed)
                }
                FastStreamParse::NeedSlowPath {
                    pos,
                    after_pos_offset,
                    canonical_sample,
                } => parse_slow_after_pos_eol(
                    after,
                    pos,
                    after_pos_offset,
                    canonical_sample,
                    &mut min_dp_state,
                )
                .unwrap(),
            }) else {
                panic!("expected RefBlock from stream");
            };
            assert_eq!(consumed, after.len());
            assert_eq!(stream_blk, expected);
            assert_eq!(stream_blk.dp, stream_blk.min_dp);
            min_dp_blocks.push(stream_blk);
        }
        assert_eq!(min_dp_state.ref_format_hint, RefFormatSchema::MinDp);
        assert_eq!(min_dp_hits, [false, true, true, true]);
        assert!(min_dp_blocks[1].is_missing());
        assert_eq!(min_dp_blocks[1].pl_array(), [8, 0, 398]);
        assert!(min_dp_blocks[3].is_missing());
        assert_eq!(min_dp_blocks[3].min_dp, 0);
        assert_eq!(min_dp_blocks[3].dp, 0);

        // 2) DV 1.10+ with MED_DP (`GT:GQ:MIN_DP:MED_DP:PL`): 0/0 and ./. (PL[0] != 0) both hit
        //    FastStreamParse::RefBlock and preserve distinct min_dp vs dp (MED_DP).
        let med_state = SampleParserState::default();
        type MedCase<'a> = (&'a [u8], u16, u16, [u16; 3], bool);
        let med_cases: &[MedCase<'_>] = &[
            (
                b"10002001\t.\tA\t<*>\t0\t.\tEND=10002020\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:19:22:0,57,569\n",
                19,
                22,
                [0, 57, 569],
                false,
            ),
            (
                b"10002021\t.\tT\t<*>\t0\t.\tEND=10002025\tGT:GQ:MIN_DP:MED_DP:PL\t./.:0:22:25:23,0,503\n",
                22,
                25,
                [23, 0, 503],
                true,
            ),
        ];
        for &(after, exp_min_dp, exp_dp, exp_pl, exp_missing) in med_cases {
            let FastStreamParse::RefBlock { block, consumed } =
                parse_fast_after_chrom_eol(after, &med_state).unwrap()
            else {
                panic!("expected FastStreamParse::RefBlock for MED_DP line");
            };
            assert_eq!(consumed, after.len());
            assert_eq!(block.min_dp, exp_min_dp);
            assert_eq!(block.dp, exp_dp);
            assert_eq!(block.pl_array(), exp_pl);
            assert_eq!(block.is_missing(), exp_missing);

            let slow_after = String::from_utf8(after[..after.len() - 1].to_vec())
                .unwrap()
                .replacen("\t0\t.\tEND=", "\t0\tPASS\tEND=", 1);
            let ParsedGvcfRecord::RefBlock { block: fallback, .. } =
                parse_gvcf_line_after_chrom(b"1", slow_after.as_bytes()).unwrap().unwrap()
            else {
                panic!("expected RefBlock from fallback");
            };
            assert_eq!(block, fallback);
        }
        assert_eq!(med_state.ref_format_hint, RefFormatSchema::MedDp);

        // 3) DV 1.10+ haploid reference blocks and haploid variant (chrX/chrY)
        let hap_ref0 = b"Y\t100001\t.\tG\t<*>\t0\t.\tEND=100050\tGT:GQ:MIN_DP:PL\t0:50:18:0,54\n";
        let StreamRecord::RefBlock(hap_blk0, hap_c0) =
            parse_record_after_chrom_eol(&hap_ref0[2..], &mut SampleParserState::default()).unwrap()
        else {
            panic!("expected haploid RefBlock");
        };
        assert_eq!(hap_c0, hap_ref0.len() - 2);
        assert!(hap_blk0.is_haploid());
        assert!(!hap_blk0.is_missing());
        assert_eq!(hap_blk0.gq, 50);
        assert_eq!(hap_blk0.min_dp, 18);
        assert_eq!(hap_blk0.dp, 18);
        assert_eq!(hap_blk0.pl_array(), [0, 54, 54]);

        let hap_ref_miss =
            b"Y\t100051\t.\tA\t<*>\t0\t.\tEND=100060\tGT:GQ:MIN_DP:MED_DP:PL\t.:0:18:19:12,0\n";
        let StreamRecord::RefBlock(hap_blk_miss, hap_c1) =
            parse_record_after_chrom_eol(&hap_ref_miss[2..], &mut SampleParserState::default())
                .unwrap()
        else {
            panic!("expected missing haploid RefBlock");
        };
        assert_eq!(hap_c1, hap_ref_miss.len() - 2);
        assert!(hap_blk_miss.is_haploid());
        assert!(hap_blk_miss.is_missing());
        assert_eq!(hap_blk_miss.gq, 0);
        assert_eq!(hap_blk_miss.min_dp, 18);
        assert_eq!(hap_blk_miss.dp, 19);
        assert_eq!(hap_blk_miss.pl_array(), [12, 0, 0]);

        let hap_var = b"Y\t100061\t.\tC\tT,<*>\t45.0\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1:45:20:0,20,0:1,0:450,0";
        let ParsedGvcfRecord::Variant { record: hv, .. } =
            parse_gvcf_line(hap_var).unwrap().unwrap()
        else {
            panic!("expected haploid Variant");
        };
        assert_eq!(hv.gt, [GenotypeAllele::allele(1), GenotypeAllele::NONE]);
        assert!(!hv.phased());
        assert_eq!(hv.gq, 45);
        assert_eq!(hv.dp, 20);
        assert_eq!(hv.ad(), &[0, 20, 0]);
        assert_eq!(hv.vaf(), &[1.0, 0.0]);
        assert_eq!(hv.pl(), &[450, 0]);

        // 4) DV 1.10+ variant formats: unphased, phased PS:PL, WhatsHap PL:PS,
        //    methylation-enabled MF:MD:MT (both with and without PS), plus filters.
        let sr_refcall = b"1\t10003001\t.\tG\tA,<*>\t3.2\tRefCall\t.\tGT:GQ:DP:AD:VAF:PL\t0/0:15:24:22,2,0:0.083333,0:0,18,220,990,990,990";
        let ParsedGvcfRecord::Variant { record: r1, .. } =
            parse_gvcf_line(sr_refcall).unwrap().unwrap()
        else {
            panic!("expected Variant");
        };
        assert_eq!(r1.filter, FilterStatus::RefCall);
        assert_eq!(r1.gt, [GenotypeAllele::REF, GenotypeAllele::REF]);
        assert_eq!(r1.ps(), None);
        assert_eq!(r1.gq, 15);
        assert_eq!(r1.dp, 24);
        assert_eq!(r1.pl(), &[0, 18, 220, 990, 990, 990]);

        let lr_ps_pl = b"1\t10003010\t.\tA\tG,<*>\t38.5\tPASS\t.\tGT:GQ:DP:AD:VAF:PS:PL\t0|1:38:30:14,16,0:0.533333,0:10000001:380,0,350,990,990,990";
        let whatshap_pl_ps = b"1\t10003010\t.\tA\tG,<*>\t38.5\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:PS\t0|1:38:30:14,16,0:0.533333,0:380,0,350,990,990,990:10000001";
        let meth_no_ps = b"1\t10003010\t.\tA\tG,<*>\t38.5\tPASS\t.\tGT:GQ:DP:AD:VAF:PL:MF:MD:MT\t0|1:38:30:14,16,0:0.533333,0:380,0,350,990,990,990:0.1,0.9:1,14:0/1";
        let meth_with_ps = b"1\t10003010\t.\tA\tG,<*>\t38.5\tLowQual\t.\tGT:GQ:DP:AD:VAF:PS:PL:MF:MD:MT\t0|1:38:30:14,16,0:0.533333,0:10000001:380,0,350,990,990,990:0.1,0.9:1,14:0/1";

        let ParsedGvcfRecord::Variant { record: v_ps_pl, .. } =
            parse_gvcf_line(lr_ps_pl).unwrap().unwrap()
        else {
            panic!("expected Variant");
        };
        let ParsedGvcfRecord::Variant { record: v_pl_ps, .. } =
            parse_gvcf_line(whatshap_pl_ps).unwrap().unwrap()
        else {
            panic!("expected Variant");
        };
        let ParsedGvcfRecord::Variant { record: v_meth_no_ps, .. } =
            parse_gvcf_line(meth_no_ps).unwrap().unwrap()
        else {
            panic!("expected Variant");
        };
        let ParsedGvcfRecord::Variant { record: v_meth_ps, .. } =
            parse_gvcf_line(meth_with_ps).unwrap().unwrap()
        else {
            panic!("expected Variant");
        };

        assert_eq!(v_ps_pl, v_pl_ps);
        assert_eq!(v_ps_pl.ps(), Some(10000001));
        assert!(v_ps_pl.phased());
        assert_eq!(v_meth_no_ps.ps(), None);
        assert_eq!(v_meth_no_ps.pl(), v_ps_pl.pl());
        assert_eq!(v_meth_ps.filter, FilterStatus::LowQual);
        assert_eq!(v_meth_ps.ps(), Some(10000001));
        assert_eq!(v_meth_ps.pl(), v_ps_pl.pl());

        let nocall_var = b"1\t10003020\t.\tT\tC,<*>\t1.5\tNoCall\t.\tGT:GQ:DP:AD:VAF:PL\t./.:1:0:0,0,0:0,0:0,0,0,0,0,0";
        let ParsedGvcfRecord::Variant { record: v_nc, .. } =
            parse_gvcf_line(nocall_var).unwrap().unwrap()
        else {
            panic!("expected Variant");
        };
        assert_eq!(v_nc.filter, FilterStatus::NoCall);
        assert_eq!(v_nc.gt, [GenotypeAllele::MISSING, GenotypeAllele::MISSING]);
        assert_eq!(v_nc.dp, 0);
    }

    #[test]
    fn test_reject_non_gvcf_records_by_default() {
        let cases: &[&[u8]] = &[
            b"chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15:0.5:550,0,520\n",
            b"chr1\t101\t.\tA\tC,T\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t0/1:48:30:15,15,0:550,0,520,550,580,990\n",
            b"chr1\t102\t.\tA\t.\t0\tPASS\t.\tGT:GQ:DP\t0/0:45:20\n",
        ];
        for line in cases {
            let err_stream = parse_record_after_chrom_eol(
                &line[5..],
                &mut SampleParserState::default(),
            )
            .unwrap_err();
            assert!(
                err_stream.to_string().contains("--allow-vcf"),
                "unexpected stream error for {}: {err_stream}",
                String::from_utf8_lossy(line)
            );
            let err_contig = parse_gvcf_line(strip_cr(&line[..line.len() - 1])).unwrap_err();
            assert!(
                err_contig.to_string().contains("--allow-vcf"),
                "unexpected contig error for {}: {err_contig}",
                String::from_utf8_lossy(line)
            );
        }
    }

    #[test]
    fn test_allow_vcf_normalization() {
        let mut state = SampleParserState::with_allow_vcf(true);

        // 1. Diploid biallelic regular VCF pads AD, VAF, and PL with trailing <*> entries.
        let bi = b"100\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15:0.5:550,0,520\n";
        let StreamRecord::Variant(v_bi, _) = parse_record_after_chrom_eol(bi, &mut state).unwrap()
        else {
            panic!("expected Variant");
        };
        assert_eq!(v_bi.ad(), &[15, 15, 0]);
        assert_eq!(v_bi.vaf(), &[0.5, 0.0]);
        assert_eq!(v_bi.pl(), &[550, 0, 520, 990, 990, 990]);

        // 2. Diploid multiallelic regular VCF uses uncalled zero-AD allele u=2 as <*> proxy.
        let multi = b"101\t.\tA\tG,T\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t0/1:48:30:15,15,0:550,0,520,550,580,990\n";
        let StreamRecord::Variant(v_multi, _) =
            parse_record_after_chrom_eol(multi, &mut state).unwrap()
        else {
            panic!("expected Variant");
        };
        assert_eq!(v_multi.ad(), &[15, 15, 0, 0]);
        assert_eq!(
            v_multi.pl(),
            &[550, 0, 520, 550, 580, 990, 550, 580, 990, 990]
        );

        // 3. Haploid regular VCF pads PL to length 1 + k + 1.
        let hap = b"102\t.\tA\tG\t40\tPASS\t.\tGT:GQ:DP:PL\t1:40:20:400,0\n";
        let StreamRecord::Variant(v_hap, _) = parse_record_after_chrom_eol(hap, &mut state).unwrap()
        else {
            panic!("expected Variant");
        };
        assert!(v_hap.is_haploid());
        assert_eq!(v_hap.pl(), &[400, 0, 990]);

        // 4. Monomorphic ALT=. becomes a RefBlock with synthesized (pl_01, pl_11) when PL absent.
        let mono_no_end = b"103\t.\tACGT\t.\t0\tPASS\t.\tGT:GQ:DP\t0/0:45:20\n";
        let StreamRecord::RefBlock(rb_span, _) =
            parse_record_after_chrom_eol(mono_no_end, &mut state).unwrap()
        else {
            panic!("expected RefBlock");
        };
        assert_eq!(rb_span.start, 103);
        assert_eq!(rb_span.end, 106);
        assert_eq!((rb_span.pl_00, rb_span.pl_01, rb_span.pl_11), (0, 45, 450));

        let mono_end = b"110\t.\tA\t.\t0\tPASS\tEND=120\tGT:GQ:DP\t0/0:30:18";
        let ParsedGvcfRecord::RefBlock { block: rb_end, .. } =
            parse_gvcf_line_after_chrom_with_options(b"chr1", mono_end, true)
                .unwrap()
                .unwrap()
        else {
            panic!("expected RefBlock");
        };
        assert_eq!(rb_end.start, 110);
        assert_eq!(rb_end.end, 120);
        assert_eq!((rb_end.pl_00, rb_end.pl_01, rb_end.pl_11), (0, 30, 300));
    }

    #[test]
    fn test_rejects_symbolic_only_biallelic_fast_path_and_parses_many_alts() {
        let symbolic_cases: &[&[u8]] = &[
            b"100\t.\tA\t<*>,<*>\t50\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:48:30:15,15:0.5:550,0,520,550,580,990",
            b"100\t.\tA\t<NON_REF>,<*>\t50\tPASS\t.\tGT:GQ:DP:AD:VAF:PS:PL\t0|1:48:30:15,15:0.5:100:550,0,520,550,580,990",
        ];
        for body in symbolic_cases {
            let err_line = parse_gvcf_line_after_chrom_with_options(b"chr1", body, false)
                .unwrap_err();
            assert!(
                err_line.to_string().contains("has no concrete ALT alleles"),
                "unexpected line error for {}: {err_line}",
                String::from_utf8_lossy(body)
            );
            let mut with_nl = body.to_vec();
            with_nl.push(b'\n');
            let err_stream =
                parse_record_after_chrom_eol(&with_nl, &mut SampleParserState::default())
                    .unwrap_err();
            assert!(
                err_stream.to_string().contains("has no concrete ALT alleles"),
                "unexpected stream error for {}: {err_stream}",
                String::from_utf8_lossy(body)
            );
        }

        let multi_line = b"200\t.\tA\tC,G,T,AC,AG,AT,<*>\t60\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/2:50:40:0,20,20,0,0,0,0,0:0.5,0.5,0,0,0,0:990,500,500,500,0,500\n";
        let StreamRecord::Variant(v_multi, _) =
            parse_record_after_chrom_eol(multi_line, &mut SampleParserState::default()).unwrap()
        else {
            panic!("expected Variant");
        };
        assert_eq!(v_multi.alt_count(), 6);
        let alts: Vec<&[u8]> = v_multi.iter_alts().collect();
        assert_eq!(
            alts,
            vec![
                b"C".as_slice(),
                b"G".as_slice(),
                b"T".as_slice(),
                b"AC".as_slice(),
                b"AG".as_slice(),
                b"AT".as_slice(),
            ]
        );
    }
}
