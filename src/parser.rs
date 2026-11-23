use crate::schema::{
    AlleleBytes, FilterStatus, GenotypeAllele, PackedWindowBuffer, REF_FLAG_HAPLOID,
    REF_FLAG_HAS_GQ, REF_FLAG_MISSING_GT, REF_FLAG_PHASED, RefBlock, VariantRecord,
};
use anyhow::{Result, bail};
use smallvec::SmallVec;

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

static POW10_F64: [f64; 13] = [
    1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12,
];

#[inline]
pub fn parse_f32_fast(bytes: &[u8]) -> Option<f32> {
    if bytes.is_empty() || bytes == b"." {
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
            return ([GenotypeAllele(d), GenotypeAllele::NONE], false, false);
        }
    }

    if bytes.len() == 3 {
        let sep = bytes[1];
        let phased = sep == b'|';
        if sep == b'/' || phased {
            let a0 = if bytes[0] == b'.' {
                GenotypeAllele::MISSING
            } else {
                GenotypeAllele(bytes[0].wrapping_sub(b'0'))
            };
            let a1 = if bytes[2] == b'.' {
                GenotypeAllele::MISSING
            } else {
                GenotypeAllele(bytes[2].wrapping_sub(b'0'))
            };
            let is_missing = a0.is_missing() || a1.is_missing();
            return ([a0, a1], phased, is_missing);
        }
    }

    // General multi-digit or haploid fallback
    let (sep_pos, phased) = match bytes.iter().position(|&b| b == b'/' || b == b'|') {
        Some(idx) => (idx, bytes[idx] == b'|'),
        None => {
            let a0 = parse_u8_clamped(bytes)
                .map(GenotypeAllele)
                .unwrap_or(GenotypeAllele::MISSING);
            return ([a0, GenotypeAllele::NONE], false, a0.is_missing());
        }
    };
    let left = &bytes[..sep_pos];
    let right = &bytes[sep_pos + 1..];
    let a0 = parse_u8_clamped(left)
        .map(GenotypeAllele)
        .unwrap_or(GenotypeAllele::MISSING);
    let a1 = parse_u8_clamped(right)
        .map(GenotypeAllele)
        .unwrap_or(GenotypeAllele::MISSING);
    let is_missing = a0.is_missing() || a1.is_missing();
    ([a0, a1], phased, is_missing)
}

/// Fast SIMD byte search for `needle` in `haystack`.
#[inline(always)]
pub fn find_byte(haystack: &[u8], needle: u8) -> Option<usize> {
    memchr::memchr(needle, haystack)
}

#[inline]
fn next_tab_col<'a>(rem: &mut &'a [u8]) -> Option<&'a [u8]> {
    let bytes = *rem;
    let len = bytes.len();
    let mut i = 0;
    while i < len {
        if bytes[i] == b'\t' {
            let col = &bytes[..i];
            *rem = &bytes[i + 1..];
            return Some(col);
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
    let len = bytes.len();
    let mut i = 0;
    while i < len {
        if bytes[i] == delim {
            let field = &bytes[..i];
            *rem = &bytes[i + 1..];
            return Some(field);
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
#[inline(always)]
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
/// Returns `None` on any non-canonical syntax so callers fall back to `parse_gvcf_line_after_chrom`.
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
fn parse_u16_delim_slow(rem: &mut &[u8], delim: u8) -> (bool, Option<u16>) {
    let (found, opt) = parse_u32_delim(rem, delim);
    (found, opt.map(|v| v.min(u16::MAX as u32) as u16))
}

#[cold]
#[inline(never)]
fn parse_u8_delim_slow(rem: &mut &[u8], delim: u8) -> (bool, Option<u8>) {
    let (found, opt) = parse_u32_delim(rem, delim);
    (found, opt.map(|v| v.min(u8::MAX as u32) as u8))
}

#[inline(always)]
fn parse_u16_delim(rem: &mut &[u8], delim: u8) -> (bool, Option<u16>) {
    let bytes = *rem;
    let len = bytes.len();
    if len >= 1 {
        let d0 = bytes[0].wrapping_sub(b'0');
        if d0 <= 9 {
            if len == 1 {
                *rem = &[];
                return (true, Some(d0 as u16));
            }
            if bytes[1] == delim {
                *rem = &bytes[2..];
                return (true, Some(d0 as u16));
            }
            let d1 = bytes[1].wrapping_sub(b'0');
            if d1 <= 9 {
                let v2 = (d0 as u16) * 10 + (d1 as u16);
                if len == 2 {
                    *rem = &[];
                    return (true, Some(v2));
                }
                if bytes[2] == delim {
                    *rem = &bytes[3..];
                    return (true, Some(v2));
                }
                let d2 = bytes[2].wrapping_sub(b'0');
                if d2 <= 9 {
                    let v3 = v2 * 10 + (d2 as u16);
                    if len == 3 {
                        *rem = &[];
                        return (true, Some(v3));
                    }
                    if bytes[3] == delim {
                        *rem = &bytes[4..];
                        return (true, Some(v3));
                    }
                    let d3 = bytes[3].wrapping_sub(b'0');
                    if d3 <= 9 {
                        let v4 = v3 * 10 + (d3 as u16);
                        if len == 4 {
                            *rem = &[];
                            return (true, Some(v4));
                        }
                        if bytes[4] == delim {
                            *rem = &bytes[5..];
                            return (true, Some(v4));
                        }
                    }
                }
            }
        }
    }
    parse_u16_delim_slow(rem, delim)
}

#[inline(always)]
fn parse_u8_delim(rem: &mut &[u8], delim: u8) -> (bool, Option<u8>) {
    let bytes = *rem;
    let len = bytes.len();
    if len >= 1 {
        let d0 = bytes[0].wrapping_sub(b'0');
        if d0 <= 9 {
            if len == 1 {
                *rem = &[];
                return (true, Some(d0));
            }
            if bytes[1] == delim {
                *rem = &bytes[2..];
                return (true, Some(d0));
            }
            let d1 = bytes[1].wrapping_sub(b'0');
            if d1 <= 9 {
                let v2 = d0 * 10 + d1;
                if len == 2 {
                    *rem = &[];
                    return (true, Some(v2));
                }
                if bytes[2] == delim {
                    *rem = &bytes[3..];
                    return (true, Some(v2));
                }
                let d2 = bytes[2].wrapping_sub(b'0');
                if d2 <= 9 {
                    let v3 = (v2 as u16) * 10 + (d2 as u16);
                    let clamped = v3.min(u8::MAX as u16) as u8;
                    if len == 3 {
                        *rem = &[];
                        return (true, Some(clamped));
                    }
                    if bytes[3] == delim {
                        *rem = &bytes[4..];
                        return (true, Some(clamped));
                    }
                }
            }
        }
    }
    parse_u8_delim_slow(rem, delim)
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
        if let Some(rest) = field.strip_prefix(b"END=") {
            if let Some(end) = parse_u32_fast(rest) {
                return end;
            }
        }
    }
    default_pos
}

/// Parses a single non-header line from a DeepVariant gVCF byte slice.
pub fn parse_gvcf_line<'a>(line: &'a [u8]) -> Result<Option<ParsedGvcfRecord<'a>>> {
    let line = line.strip_suffix(b"\r").unwrap_or(line);
    if line.is_empty() || line[0] == b'#' {
        return Ok(None);
    }

    let mut rem = line;
    let chrom = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing CHROM"))?;
    parse_gvcf_line_after_chrom(chrom, rem)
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

/// Fast-parses a canonical DeepVariant `<*>` reference block (`ID=.`, 1-bp `REF`, `ALT=<*>`,
/// `QUAL=0`, `FILTER=.`, `INFO=END=<u32>`, canonical `FORMAT`) when trailing `\r` has already been stripped.
#[inline(always)]
pub fn try_parse_canonical_ref_block_after_chrom_no_cr(mut rem: &[u8]) -> Option<RefBlock> {
    let pos = parse_u32_tab_fast(&mut rem)?;
    // Canonical DeepVariant `<*>` reference blocks:
    // `.\t<1-base REF>\t<*>\t0\t.\tEND=<u32>\t<FORMAT>\t<SAMPLE>`
    if rem.len() >= 16
        && rem[0] == b'.'
        && rem[1] == b'\t'
        && rem[3] == b'\t'
        && rem[4..8] == *b"<*>\t"
        && rem[8..16] == *b"0\t.\tEND="
    {
        let mut r = &rem[16..];
        let end = parse_u32_tab_fast(&mut r)?;
        if eq_bytes_23(r, b"GT:GQ:MIN_DP:MED_DP:PL\t") {
            return Some(parse_ref_block_med_dp(pos, end, FilterStatus::Pass, &r[23..]));
        }
        if eq_bytes_16(r, b"GT:GQ:MIN_DP:PL\t") {
            return Some(parse_ref_block_min_dp(pos, end, FilterStatus::Pass, &r[16..]));
        }
        if eq_bytes_19(r, b"GT:DP:GQ:MIN_DP:PL\t") {
            return Some(parse_ref_block_dp(pos, end, FilterStatus::Pass, &r[19..]));
        }
    }
    None
}

/// Fast-parses a canonical DeepVariant `<*>` reference block (`ID=.`, 1-bp `REF`, `ALT=<*>`,
/// `QUAL=0`, `FILTER=.`, `INFO=END=<u32>`, canonical `FORMAT`) directly from an un-split stream buffer
/// (positioned immediately after `CHROM\t`), returning `(RefBlock, bytes_consumed_including_eol)` or
/// `None` if non-canonical, incomplete, or containing rare fields (calling back to `memchr` + general path).
#[inline(always)]
pub fn try_parse_canonical_ref_block_from_stream(buf: &[u8]) -> Option<(RefBlock, usize)> {
    let mut r = buf;
    let pos = parse_u32_tab_fast(&mut r)?;
    if r.len() >= 16
        && r[0] == b'.'
        && r[1] == b'\t'
        && r[2] != b'\n'
        && r[2] != b'\r'
        && r[3] == b'\t'
        && r[4..8] == *b"<*>\t"
        && r[8..16] == *b"0\t.\tEND="
    {
        r = &r[16..];
        let end = parse_u32_tab_fast(&mut r)?;
        if eq_bytes_23(r, b"GT:GQ:MIN_DP:MED_DP:PL\t") {
            r = &r[23..];
            let mut flags = consume_ref_block_gt_stream(&mut r)?;
            let gq = parse_u8_colon_stream(&mut r)?;
            flags |= REF_FLAG_HAS_GQ;
            let min_dp = parse_u16_colon_stream(&mut r)?;
            let dp = parse_u16_colon_stream(&mut r)?;
            let (pl_00, pl_01, pl_11, pl_consumed) = parse_ref_block_pl_eol(r)?;
            let consumed = (buf.len() - r.len()) + pl_consumed;
            return Some((
                RefBlock::new_with_pl00(
                    pos,
                    end,
                    dp,
                    min_dp,
                    pl_00,
                    pl_01,
                    pl_11,
                    gq,
                    flags,
                    FilterStatus::Pass,
                    None,
                ),
                consumed,
            ));
        }
        if eq_bytes_16(r, b"GT:GQ:MIN_DP:PL\t") {
            r = &r[16..];
            let mut flags = consume_ref_block_gt_stream(&mut r)?;
            let gq = parse_u8_colon_stream(&mut r)?;
            flags |= REF_FLAG_HAS_GQ;
            let min_dp = parse_u16_colon_stream(&mut r)?;
            let (pl_00, pl_01, pl_11, pl_consumed) = parse_ref_block_pl_eol(r)?;
            let consumed = (buf.len() - r.len()) + pl_consumed;
            return Some((
                RefBlock::new_with_pl00(
                    pos,
                    end,
                    min_dp,
                    min_dp,
                    pl_00,
                    pl_01,
                    pl_11,
                    gq,
                    flags,
                    FilterStatus::Pass,
                    None,
                ),
                consumed,
            ));
        }
        if eq_bytes_19(r, b"GT:DP:GQ:MIN_DP:PL\t") {
            r = &r[19..];
            let mut flags = consume_ref_block_gt_stream(&mut r)?;
            let dp = parse_u16_colon_stream(&mut r)?;
            let gq = parse_u8_colon_stream(&mut r)?;
            flags |= REF_FLAG_HAS_GQ;
            let min_dp = parse_u16_colon_stream(&mut r)?;
            let (pl_00, pl_01, pl_11, pl_consumed) = parse_ref_block_pl_eol(r)?;
            let consumed = (buf.len() - r.len()) + pl_consumed;
            return Some((
                RefBlock::new_with_pl00(
                    pos,
                    end,
                    dp,
                    min_dp,
                    pl_00,
                    pl_01,
                    pl_11,
                    gq,
                    flags,
                    FilterStatus::Pass,
                    None,
                ),
                consumed,
            ));
        }
    }
    None
}

/// Fast-parses a canonical DeepVariant `<*>` reference block (`ID=.`, 1-bp `REF`, `ALT=<*>`,
/// `QUAL=0`, `FILTER=.`, `INFO=END=<u32>`, canonical `FORMAT`) directly into a 28-byte `RefBlock`
/// without constructing the much larger `ParsedGvcfRecord` enum.
#[inline(always)]
pub fn try_parse_canonical_ref_block_after_chrom(after_chrom: &[u8]) -> Option<RefBlock> {
    let rem = if !after_chrom.is_empty() && after_chrom[after_chrom.len() - 1] == b'\r' {
        &after_chrom[..after_chrom.len() - 1]
    } else {
        after_chrom
    };
    try_parse_canonical_ref_block_after_chrom_no_cr(rem)
}

/// Parses a DeepVariant gVCF line after `CHROM\t` skipping the canonical reference-block fast path
/// (used by callers that already checked `try_parse_canonical_ref_block_after_chrom*`).
#[inline]
pub fn parse_gvcf_line_after_chrom_non_canonical<'a>(
    chrom: &'a [u8],
    after_chrom: &'a [u8],
) -> Result<Option<ParsedGvcfRecord<'a>>> {
    let mut rem = after_chrom.strip_suffix(b"\r").unwrap_or(after_chrom);
    let (_, pos_opt) = parse_u32_delim(&mut rem, b'\t');
    let pos = pos_opt.ok_or_else(|| anyhow::anyhow!("Invalid POS in gVCF line"))?;

    let _id = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing ID"))?;
    let ref_allele = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing REF"))?;
    let alt_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing ALT"))?;
    let qual_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing QUAL"))?;
    let filter_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing FILTER"))?;
    let info_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing INFO"))?;
    let format_col = next_tab_col(&mut rem).ok_or_else(|| anyhow::anyhow!("Missing FORMAT"))?;
    let sample_col = rem;

    // Check if this is a pure reference-confidence block (`ALT` is `<*>` or `<NON_REF>`)
    if alt_col == b"<*>" || alt_col == b"<NON_REF>" {
        let block = parse_ref_block(pos, filter_col, info_col, format_col, sample_col)?;
        return Ok(Some(ParsedGvcfRecord::RefBlock { chrom, block }));
    }

    // Otherwise, parse as a VariantRecord
    let record = parse_variant_record(
        pos, ref_allele, alt_col, qual_col, filter_col, format_col, sample_col,
    )?;
    Ok(Some(ParsedGvcfRecord::Variant { chrom, record }))
}

/// Parses a DeepVariant gVCF line when the `CHROM` column and its trailing `\t` have already
/// been split off (avoiding redundant re-scanning of `CHROM` during indexed region reads).
pub fn parse_gvcf_line_after_chrom<'a>(
    chrom: &'a [u8],
    after_chrom: &'a [u8],
) -> Result<Option<ParsedGvcfRecord<'a>>> {
    if let Some(block) = try_parse_canonical_ref_block_after_chrom(after_chrom) {
        return Ok(Some(ParsedGvcfRecord::RefBlock { chrom, block }));
    }
    parse_gvcf_line_after_chrom_non_canonical(chrom, after_chrom)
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

#[inline]
fn parse_u16_pl_entry(rem: &mut &[u8]) -> (bool, bool, Option<u16>) {
    let bytes = *rem;
    let len = bytes.len();
    if len == 0 {
        return (false, false, None);
    }
    if bytes[0] == b'.' && (len == 1 || bytes[1] == b',' || bytes[1] == b':') {
        let hit_colon = len > 1 && bytes[1] == b':';
        *rem = if len > 1 && !hit_colon {
            &bytes[2..]
        } else {
            &[]
        };
        return (true, hit_colon, None);
    }
    let mut val: u32 = 0;
    let mut valid = true;
    let mut i = 0;
    while i < len {
        let b = bytes[i];
        if b == b',' {
            *rem = &bytes[i + 1..];
            return (
                true,
                false,
                if i > 0 && valid {
                    Some(val.min(u16::MAX as u32) as u16)
                } else {
                    None
                },
            );
        }
        if b == b':' {
            *rem = &[];
            return (
                true,
                true,
                if i > 0 && valid {
                    Some(val.min(u16::MAX as u32) as u16)
                } else {
                    None
                },
            );
        }
        let d = b.wrapping_sub(b'0');
        if d <= 9 {
            val = val.saturating_mul(10).saturating_add(d as u32);
        } else {
            valid = false;
        }
        i += 1;
    }
    *rem = &[];
    (
        true,
        false,
        if i > 0 && valid {
            Some(val.min(u16::MAX as u32) as u16)
        } else {
            None
        },
    )
}

#[cold]
#[inline(never)]
fn parse_two_u16_comma_end_slow(bytes: &[u8]) -> Option<(u16, u16)> {
    if bytes.is_empty() {
        return None;
    }
    let d0 = bytes[0].wrapping_sub(b'0');
    if d0 > 9 {
        return None;
    }
    let mut v1: u32 = d0 as u32;
    let mut i = 1usize;
    let len = bytes.len();
    let lim1 = len.min(9);
    loop {
        if i >= lim1 {
            return None;
        }
        let b = bytes[i];
        if b == b',' {
            i += 1;
            break;
        }
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        v1 = v1 * 10 + d as u32;
        i += 1;
    }
    if i >= len {
        return None;
    }
    let d1 = bytes[i].wrapping_sub(b'0');
    if d1 > 9 {
        return None;
    }
    let mut v2: u32 = d1 as u32;
    i += 1;
    if len - i > 8 {
        return None;
    }
    while i < len {
        let d = bytes[i].wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        v2 = v2 * 10 + d as u32;
        i += 1;
    }
    Some((
        v1.min(u16::MAX as u32) as u16,
        v2.min(u16::MAX as u32) as u16,
    ))
}

#[inline(always)]
fn parse_two_u16_comma_end(bytes: &[u8]) -> Option<(u16, u16)> {
    let len = bytes.len();
    if len < 3 {
        return None;
    }
    let d0 = bytes[0].wrapping_sub(b'0');
    if d0 > 9 {
        return None;
    }
    let (v1, off) = if bytes[1] == b',' {
        (d0 as u16, 2usize)
    } else {
        let d1 = bytes[1].wrapping_sub(b'0');
        if d1 > 9 {
            return None;
        }
        let v1_2 = (d0 as u16) * 10 + (d1 as u16);
        if bytes[2] == b',' {
            (v1_2, 3usize)
        } else if len >= 5 {
            let d2 = bytes[2].wrapping_sub(b'0');
            if d2 > 9 {
                return None;
            }
            if bytes[3] == b',' {
                (v1_2 * 10 + (d2 as u16), 4usize)
            } else {
                return parse_two_u16_comma_end_slow(bytes);
            }
        } else {
            return parse_two_u16_comma_end_slow(bytes);
        }
    };

    let rem = &bytes[off..];
    let v2 = match rem.len() {
        1 => {
            let a = rem[0].wrapping_sub(b'0');
            if a > 9 {
                return None;
            }
            a as u16
        }
        2 => {
            let a = rem[0].wrapping_sub(b'0');
            let b = rem[1].wrapping_sub(b'0');
            if a > 9 || b > 9 {
                return None;
            }
            (a as u16) * 10 + (b as u16)
        }
        3 => {
            let a = rem[0].wrapping_sub(b'0');
            let b = rem[1].wrapping_sub(b'0');
            let c = rem[2].wrapping_sub(b'0');
            if a > 9 || b > 9 || c > 9 {
                return None;
            }
            (a as u16) * 100 + (b as u16) * 10 + (c as u16)
        }
        4 => {
            let a = rem[0].wrapping_sub(b'0');
            let b = rem[1].wrapping_sub(b'0');
            let c = rem[2].wrapping_sub(b'0');
            let d = rem[3].wrapping_sub(b'0');
            if a > 9 || b > 9 || c > 9 || d > 9 {
                return None;
            }
            (a as u16) * 1000 + (b as u16) * 100 + (c as u16) * 10 + (d as u16)
        }
        _ => return parse_two_u16_comma_end_slow(bytes),
    };
    Some((v1, v2))
}

#[cold]
#[inline(never)]
fn parse_ref_block_pl_slow(mut pl_b: &[u8], is_haploid: bool) -> (u16, u16, u16) {
    let (found0, colon0, v0) = parse_u16_pl_entry(&mut pl_b);
    let pl_00 = v0.unwrap_or(0);
    if !found0 || colon0 {
        return (pl_00, 0, 0);
    }
    let (found1, colon1, v1) = parse_u16_pl_entry(&mut pl_b);
    let pl_01 = v1.unwrap_or(0);
    if !found1 || colon1 {
        return (pl_00, pl_01, if is_haploid { pl_01 } else { 0 });
    }
    let (_, _, v2) = parse_u16_pl_entry(&mut pl_b);
    let pl_11 = match v2 {
        Some(v) => v,
        None if is_haploid => pl_01,
        None => 0,
    };
    (pl_00, pl_01, pl_11)
}

#[inline(always)]
fn parse_u8_colon_stream(rem: &mut &[u8]) -> Option<u8> {
    let b = *rem;
    let len = b.len();
    if len >= 2 {
        let d0 = b[0].wrapping_sub(b'0');
        if d0 <= 9 {
            if b[1] == b':' {
                *rem = &b[2..];
                return Some(d0);
            }
            if len >= 3 {
                let d1 = b[1].wrapping_sub(b'0');
                if d1 <= 9 {
                    let v2 = d0 * 10 + d1;
                    if b[2] == b':' {
                        *rem = &b[3..];
                        return Some(v2);
                    }
                    if len >= 4 && b[3] == b':' {
                        let d2 = b[2].wrapping_sub(b'0');
                        if d2 <= 9 {
                            let v3 = (v2 as u16) * 10 + (d2 as u16);
                            *rem = &b[4..];
                            return Some(v3.min(u8::MAX as u16) as u8);
                        }
                    }
                }
            }
        }
    }
    None
}

#[inline(always)]
fn parse_u16_colon_stream(rem: &mut &[u8]) -> Option<u16> {
    let b = *rem;
    let len = b.len();
    if len >= 2 {
        let d0 = b[0].wrapping_sub(b'0');
        if d0 <= 9 {
            if b[1] == b':' {
                *rem = &b[2..];
                return Some(d0 as u16);
            }
            if len >= 3 {
                let d1 = b[1].wrapping_sub(b'0');
                if d1 <= 9 {
                    let v2 = (d0 as u16) * 10 + (d1 as u16);
                    if b[2] == b':' {
                        *rem = &b[3..];
                        return Some(v2);
                    }
                    if len >= 4 {
                        let d2 = b[2].wrapping_sub(b'0');
                        if d2 <= 9 {
                            let v3 = v2 * 10 + (d2 as u16);
                            if b[3] == b':' {
                                *rem = &b[4..];
                                return Some(v3);
                            }
                            if len >= 5 && b[4] == b':' {
                                let d3 = b[3].wrapping_sub(b'0');
                                if d3 <= 9 {
                                    *rem = &b[5..];
                                    return Some(v3 * 10 + (d3 as u16));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

#[inline(always)]
fn parse_two_u16_comma_eol(bytes: &[u8]) -> Option<(u16, u16, usize)> {
    let len = bytes.len();
    if len < 4 {
        return None;
    }
    let d0 = bytes[0].wrapping_sub(b'0');
    if d0 > 9 {
        return None;
    }
    let (v1, off) = if bytes[1] == b',' {
        (d0 as u16, 2usize)
    } else {
        let d1 = bytes[1].wrapping_sub(b'0');
        if d1 > 9 {
            return None;
        }
        let v2 = (d0 as u16) * 10 + (d1 as u16);
        if bytes[2] == b',' {
            (v2, 3usize)
        } else {
            let d2 = bytes[2].wrapping_sub(b'0');
            if d2 > 9 {
                return None;
            }
            let v3 = v2 * 10 + (d2 as u16);
            if bytes[3] == b',' {
                (v3, 4usize)
            } else if len >= 6 {
                let d3 = bytes[3].wrapping_sub(b'0');
                if d3 > 9 || bytes[4] != b',' {
                    return None;
                }
                (v3 * 10 + (d3 as u16), 5usize)
            } else {
                return None;
            }
        }
    };

    let rem = &bytes[off..];
    if rem.len() < 2 {
        return None;
    }
    let a0 = rem[0].wrapping_sub(b'0');
    if a0 > 9 {
        return None;
    }
    let (v2, end_off) = if rem[1] == b'\n' {
        (a0 as u16, 2usize)
    } else if rem[1] == b'\r' && rem.len() >= 3 && rem[2] == b'\n' {
        (a0 as u16, 3usize)
    } else {
        let a1 = rem[1].wrapping_sub(b'0');
        if a1 > 9 {
            return None;
        }
        let w2 = (a0 as u16) * 10 + (a1 as u16);
        if rem.len() < 3 {
            return None;
        }
        if rem[2] == b'\n' {
            (w2, 3usize)
        } else if rem[2] == b'\r' && rem.len() >= 4 && rem[3] == b'\n' {
            (w2, 4usize)
        } else {
            let a2 = rem[2].wrapping_sub(b'0');
            if a2 > 9 {
                return None;
            }
            let w3 = w2 * 10 + (a2 as u16);
            if rem.len() < 4 {
                return None;
            }
            if rem[3] == b'\n' {
                (w3, 4usize)
            } else if rem[3] == b'\r' && rem.len() >= 5 && rem[4] == b'\n' {
                (w3, 5usize)
            } else {
                let a3 = rem[3].wrapping_sub(b'0');
                if a3 > 9 || rem.len() < 5 {
                    return None;
                }
                let w4 = w3 * 10 + (a3 as u16);
                if rem[4] == b'\n' {
                    (w4, 5usize)
                } else if rem[4] == b'\r' && rem.len() >= 6 && rem[5] == b'\n' {
                    (w4, 6usize)
                } else {
                    return None;
                }
            }
        }
    };
    Some((v1, v2, off + end_off))
}

#[inline(always)]
fn parse_ref_block_pl_eol(bytes: &[u8]) -> Option<(u16, u16, u16, usize)> {
    if bytes.len() >= 6 && bytes[0] == b'0' && bytes[1] == b',' {
        let (pl_01, pl_11, c) = parse_two_u16_comma_eol(&bytes[2..])?;
        return Some((0, pl_01, pl_11, 2 + c));
    }
    None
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

#[inline(always)]
fn parse_ref_block_pl(pl_b: &[u8], is_haploid: bool) -> (u16, u16, u16) {
    if !is_haploid
        && pl_b.len() >= 5
        && pl_b[0] == b'0'
        && pl_b[1] == b','
        && let Some((pl_01, pl_11)) = parse_two_u16_comma_end(&pl_b[2..])
    {
        return (0, pl_01, pl_11);
    }
    parse_ref_block_pl_slow(pl_b, is_haploid)
}

#[inline(always)]
fn consume_ref_block_gt_flags(rem: &mut &[u8]) -> u8 {
    let b = *rem;
    if b.len() >= 4 && b[3] == b':' {
        if &b[..3] == b"0/0" {
            *rem = &b[4..];
            return 0;
        }
        if &b[..3] == b"./." {
            *rem = &b[4..];
            return REF_FLAG_MISSING_GT;
        }
    }
    match next_delim_field(rem, b':') {
        Some(gt_b) => parse_ref_block_gt_flags(gt_b),
        None => 0,
    }
}

#[inline(always)]
fn parse_ref_block_med_dp(pos: u32, end: u32, filter: FilterStatus, mut rem: &[u8]) -> RefBlock {
    let mut flags = consume_ref_block_gt_flags(&mut rem);
    let gq = match parse_u8_delim(&mut rem, b':').1 {
        Some(g) => {
            flags |= REF_FLAG_HAS_GQ;
            g
        }
        None => 0,
    };
    let min_dp_opt = parse_u16_delim(&mut rem, b':').1;
    let med_dp_opt = parse_u16_delim(&mut rem, b':').1;
    let dp = med_dp_opt.or(min_dp_opt).unwrap_or(0);
    let min_dp = min_dp_opt.or(med_dp_opt).unwrap_or(0);
    let (pl_00, pl_01, pl_11) = if !rem.is_empty() {
        parse_ref_block_pl(rem, (flags & REF_FLAG_HAPLOID) != 0)
    } else {
        (0, 0, 0)
    };
    RefBlock::new_with_pl00(
        pos, end, dp, min_dp, pl_00, pl_01, pl_11, gq, flags, filter, None,
    )
}

#[inline(always)]
fn parse_ref_block_min_dp(pos: u32, end: u32, filter: FilterStatus, mut rem: &[u8]) -> RefBlock {
    let mut flags = consume_ref_block_gt_flags(&mut rem);
    let gq = match parse_u8_delim(&mut rem, b':').1 {
        Some(g) => {
            flags |= REF_FLAG_HAS_GQ;
            g
        }
        None => 0,
    };
    let min_dp = parse_u16_delim(&mut rem, b':').1.unwrap_or(0);
    let dp = min_dp;
    let (pl_00, pl_01, pl_11) = if !rem.is_empty() {
        parse_ref_block_pl(rem, (flags & REF_FLAG_HAPLOID) != 0)
    } else {
        (0, 0, 0)
    };
    RefBlock::new_with_pl00(
        pos, end, dp, min_dp, pl_00, pl_01, pl_11, gq, flags, filter, None,
    )
}

#[inline(always)]
fn parse_ref_block_dp(pos: u32, end: u32, filter: FilterStatus, mut rem: &[u8]) -> RefBlock {
    let mut flags = consume_ref_block_gt_flags(&mut rem);
    let dp_opt = parse_u16_delim(&mut rem, b':').1;
    let gq = match parse_u8_delim(&mut rem, b':').1 {
        Some(g) => {
            flags |= REF_FLAG_HAS_GQ;
            g
        }
        None => 0,
    };
    let min_dp_opt = parse_u16_delim(&mut rem, b':').1;
    let dp = dp_opt.or(min_dp_opt).unwrap_or(0);
    let min_dp = min_dp_opt.or(dp_opt).unwrap_or(0);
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
) -> Result<RefBlock> {
    let end = parse_info_end(info_col, pos);
    let filter = parse_filter_status(filter_col);

    // Fast paths for DeepVariant's canonical reference block FORMATs:
    // `GT:GQ:MIN_DP:MED_DP:PL`, `GT:GQ:MIN_DP:PL`, or `GT:DP:GQ:MIN_DP:PL`
    if format_col == b"GT:GQ:MIN_DP:MED_DP:PL" {
        return Ok(parse_ref_block_med_dp(pos, end, filter, sample_col));
    }
    if format_col == b"GT:GQ:MIN_DP:PL" {
        return Ok(parse_ref_block_min_dp(pos, end, filter, sample_col));
    }
    if format_col == b"GT:DP:GQ:MIN_DP:PL" {
        return Ok(parse_ref_block_dp(pos, end, filter, sample_col));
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

    Ok(RefBlock::new_with_pl00(
        pos, end, dp, min_dp, pl_00, pl_01, pl_11, gq, flags, filter, ps,
    ))
}

#[inline]
pub(crate) fn parse_ad_slice(mut v: &[u8], ad: &mut SmallVec<[u16; 3]>) {
    if v != b"." && !v.is_empty() {
        let had_trailing = v.last() == Some(&b',');
        while !v.is_empty() {
            let (_, val) = parse_u16_delim(&mut v, b',');
            ad.push(val.unwrap_or(0));
        }
        if had_trailing {
            ad.push(0);
        }
    }
}

#[cold]
#[inline(never)]
fn parse_f32_delim_slow<'a>(
    rem: &mut &'a [u8],
    bytes: &'a [u8],
    delim: u8,
) -> (bool, Option<f32>) {
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == delim {
            let item = &bytes[..i];
            *rem = &bytes[i + 1..];
            return (true, parse_f32_fast(item));
        }
        i += 1;
    }
    *rem = &[];
    (true, parse_f32_fast(bytes))
}

#[inline(always)]
fn parse_f32_delim(rem: &mut &[u8], delim: u8) -> (bool, Option<f32>) {
    let bytes = *rem;
    let len = bytes.len();
    if len == 0 {
        return (false, None);
    }
    let mut int_part: u64 = 0;
    let mut frac_part: u64 = 0;
    let mut frac_digits: usize = 0;
    let mut in_frac = false;
    let mut i = 0usize;
    while i < len {
        let b = bytes[i];
        if b == delim {
            *rem = &bytes[i + 1..];
            if i == 0 || (in_frac && i == 1 && bytes[0] == b'.') {
                return (true, None);
            }
            return (
                true,
                Some(((int_part as f64) + (frac_part as f64) / POW10_F64[frac_digits]) as f32),
            );
        }
        if b == b'.' {
            if in_frac {
                return parse_f32_delim_slow(rem, bytes, delim);
            }
            in_frac = true;
            i += 1;
            continue;
        }
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return parse_f32_delim_slow(rem, bytes, delim);
        }
        if !in_frac {
            int_part = int_part.saturating_mul(10).saturating_add(d as u64);
        } else if frac_digits < 12 {
            frac_part = frac_part * 10 + d as u64;
            frac_digits += 1;
        }
        i += 1;
    }
    *rem = &[];
    if i == 0 || (in_frac && i == 1 && bytes[0] == b'.') {
        return (true, None);
    }
    (
        true,
        Some(((int_part as f64) + (frac_part as f64) / POW10_F64[frac_digits]) as f32),
    )
}

#[inline]
pub(crate) fn parse_vaf_slice(mut v: &[u8], vaf: &mut SmallVec<[f32; 2]>) {
    if v != b"." && !v.is_empty() {
        while !v.is_empty() {
            let (_, val) = parse_f32_delim(&mut v, b',');
            vaf.push(val.unwrap_or(0.0));
        }
    }
}

#[inline]
pub(crate) fn parse_pl_slice(mut v: &[u8], pl: &mut SmallVec<[u16; 6]>) {
    if v != b"." && !v.is_empty() {
        let had_trailing = v.last() == Some(&b',');
        while !v.is_empty() {
            let (_, val) = parse_u16_delim(&mut v, b',');
            pl.push(val.unwrap_or(0));
        }
        if had_trailing {
            pl.push(0);
        }
    }
}

fn parse_variant_record(
    pos: u32,
    ref_allele_col: &[u8],
    mut alt_col: &[u8],
    qual_col: &[u8],
    filter_col: &[u8],
    format_col: &[u8],
    sample_col: &[u8],
) -> Result<VariantRecord> {
    let qual = parse_f32_fast(qual_col).unwrap_or(0.0);
    let filter = parse_filter_status(filter_col);

    let ref_allele = AlleleBytes::from_slice(ref_allele_col);
    let mut alt_alleles: SmallVec<[AlleleBytes; 1]> = SmallVec::new();
    while let Some(alt) = next_delim_field(&mut alt_col, b',') {
        if alt == b"<*>" || alt == b"<NON_REF>" {
            continue;
        }
        alt_alleles.push(AlleleBytes::from_slice(alt));
    }

    let mut gt = [GenotypeAllele::MISSING, GenotypeAllele::MISSING];
    let mut phased = false;
    let mut gq: u8 = 0;
    let mut dp_opt: Option<u16> = None;
    let mut min_dp: Option<u16> = None;
    let mut ps: Option<u32> = None;
    let mut ad: SmallVec<[u16; 3]> = SmallVec::new();
    let mut vaf: SmallVec<[f32; 2]> = SmallVec::new();
    let mut pl: SmallVec<[u16; 6]> = SmallVec::new();

    if format_col == b"GT:GQ:DP:AD:VAF:PL" {
        let mut rem = sample_col;
        if let Some(gt_b) = next_delim_field(&mut rem, b':') {
            (gt, phased, _) = parse_gt(gt_b);
        }
        gq = parse_u8_delim(&mut rem, b':').1.unwrap_or(0);
        dp_opt = parse_u16_delim(&mut rem, b':').1;
        if let Some(ad_b) = next_delim_field(&mut rem, b':') {
            parse_ad_slice(ad_b, &mut ad);
        }
        if let Some(vaf_b) = next_delim_field(&mut rem, b':') {
            parse_vaf_slice(vaf_b, &mut vaf);
        }
        if let Some(pl_b) = next_delim_field(&mut rem, b':') {
            parse_pl_slice(pl_b, &mut pl);
        }
    } else if format_col == b"GT:GQ:DP:AD:VAF:PS:PL" {
        let mut rem = sample_col;
        if let Some(gt_b) = next_delim_field(&mut rem, b':') {
            (gt, phased, _) = parse_gt(gt_b);
        }
        gq = parse_u8_delim(&mut rem, b':').1.unwrap_or(0);
        dp_opt = parse_u16_delim(&mut rem, b':').1;
        if let Some(ad_b) = next_delim_field(&mut rem, b':') {
            parse_ad_slice(ad_b, &mut ad);
        }
        if let Some(vaf_b) = next_delim_field(&mut rem, b':') {
            parse_vaf_slice(vaf_b, &mut vaf);
        }
        ps = parse_u32_delim(&mut rem, b':').1;
        if let Some(pl_b) = next_delim_field(&mut rem, b':') {
            parse_pl_slice(pl_b, &mut pl);
        }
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
                b"AD" => parse_ad_slice(v, &mut ad),
                b"VAF" => parse_vaf_slice(v, &mut vaf),
                b"PL" => parse_pl_slice(v, &mut pl),
                _ => {}
            }
        }
    }

    if alt_alleles.is_empty() {
        bail!("VariantRecord at pos {} has no concrete ALT alleles", pos);
    }

    let dp = dp_opt.or(min_dp).unwrap_or(0);

    Ok(VariantRecord {
        pos,
        qual,
        filter,
        ref_allele,
        alt_alleles,
        gt,
        phased,
        gq,
        dp,
        min_dp,
        ad,
        vaf,
        pl,
        ps,
    })
}

/// Slices a single sample's parsed DeepVariant records across a Macro-Region `[region_start, region_end]`
/// into fixed-size Micro-Windows (e.g., 100 kb), clamping any boundary-crossing `RefBlock`s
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
}

/// Compares all non-coordinate `RefBlock` attributes via fixed-width integer loads
/// while ignoring the trailing 3 `reserved` padding bytes (avoiding `libc::memcmp`).
#[inline(always)]
fn ref_block_attrs_equal(a: &RefBlock, b: &RefBlock) -> bool {
    let ab = bytemuck::bytes_of(a);
    let bb = bytemuck::bytes_of(b);
    u64::from_ne_bytes(ab[8..16].try_into().unwrap())
        == u64::from_ne_bytes(bb[8..16].try_into().unwrap())
        && u64::from_ne_bytes(ab[16..24].try_into().unwrap())
            == u64::from_ne_bytes(bb[16..24].try_into().unwrap())
        && a.filter == b.filter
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

        let first_win = ((clamped_start - self.region_start) / self.window_size) as usize;
        let last_win = ((clamped_end - self.region_start) / self.window_size) as usize;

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
    ///
    /// Primary cohort site discovery in `unify_window_sites_with_ploidy` only triggers a site at
    /// `record.pos` in the window that owns `record.pos` (`window_start <= record.pos <= window_end`),
    /// while subsequent overlapped windows retain the full `VariantRecord` for spanning deletion (`*`)
    /// projection and reference-coverage interpolation.
    pub fn push_variant(&mut self, record: VariantRecord) {
        let end_pos = record.end_pos();
        if end_pos < self.region_start || record.pos > self.region_end {
            return;
        }

        let clamped_start = record.pos.max(self.region_start);
        let clamped_end = end_pos.min(self.region_end);

        let first_win = ((clamped_start - self.region_start) / self.window_size) as usize;
        let last_win = ((clamped_end - self.region_start) / self.window_size) as usize;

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
    }

    /// Consumes the packer and returns `(global_window_id, PackedWindowBuffer)` for all
    /// non-empty Micro-Windows in `[region_start, region_end]`.
    pub fn into_non_empty_windows(self) -> Vec<(u32, PackedWindowBuffer)> {
        let base_window_id = (self.region_start - 1) / self.window_size;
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
                assert_eq!(record.ref_allele.as_slice(), b"C");
                assert_eq!(record.alt_alleles.len(), 1);
                assert_eq!(record.alt_alleles[0].as_slice(), b"T");
                assert_eq!(record.gt, [GenotypeAllele::REF, GenotypeAllele::allele(1)]);
                assert!(record.phased);
                assert_eq!(record.gq, 42);
                assert_eq!(record.dp, 31);
                assert_eq!(record.min_dp, None);
                assert_eq!(record.ps, Some(10001));
                assert_eq!(record.ad.as_slice(), &[15, 16, 0]);
                assert_eq!(record.pl.as_slice(), &[420, 0, 390, 460, 430, 990]);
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
                assert_eq!(
                    record.gt,
                    [GenotypeAllele::MISSING, GenotypeAllele::MISSING]
                );
                assert_eq!(record.pl.as_slice(), &[0, 2, 7, 990, 990, 990]);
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
            b"10001\t.\tA\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0:45:18:19:0,990,990",
            b"10001\t.\tC\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:PL\t0/0:999:70000:0,80000,9999999999",
            b"10001\t.\tT\t<*>\t0\t.\tEND=10495\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:28:0,60,599:100",
        ];

        for &after in cases {
            let fast = try_parse_canonical_ref_block_after_chrom(after)
                .expect("expected canonical ref-block fast path");

            // Swap `0\t.\tEND=` -> `0\tPASS\tEND=` so `parse_gvcf_line_after_chrom` bypasses
            // the canonical fast path and executes the general fallback parser (`parse_ref_block`).
            let s = String::from_utf8(after.to_vec()).unwrap();
            let slow_after = s.replacen("\t0\t.\tEND=", "\t0\tPASS\tEND=", 1);
            let ParsedGvcfRecord::RefBlock { block: slow, .. } =
                parse_gvcf_line_after_chrom(b"chr1", slow_after.as_bytes())
                    .unwrap()
                    .unwrap()
            else {
                panic!("expected RefBlock from general path");
            };
            assert_eq!(fast, slow, "mismatch for case: {s}");
        }

        // Verify `parse_u32_delim` edge cases
        let mut r = b".:123".as_slice();
        assert_eq!(parse_u32_delim(&mut r, b':'), (true, None));
        assert_eq!(r, b"123");

        let mut r = b":123".as_slice();
        assert_eq!(parse_u32_delim(&mut r, b':'), (true, None));
        assert_eq!(r, b"123");

        let mut r = b"12a:4".as_slice();
        assert_eq!(parse_u32_delim(&mut r, b':'), (true, None));
        assert_eq!(r, b"4");

        let mut r = b"99999999999999999999:5".as_slice();
        assert_eq!(parse_u32_delim(&mut r, b':'), (true, Some(u32::MAX)));
        assert_eq!(r, b"5");

        let mut r = b"".as_slice();
        assert_eq!(parse_u32_delim(&mut r, b':'), (false, None));

        // Verify `parse_u8_delim` and `parse_u16_delim` 1-4 digit fast paths + slow fallbacks
        for (input, delim, exp_u8, exp_u16, rem_exp) in [
            (b"".as_slice(), b':', (false, None), (false, None), b"".as_slice()),
            (b".:123".as_slice(), b':', (true, None), (true, None), b"123".as_slice()),
            (b":123".as_slice(), b':', (true, None), (true, None), b"123".as_slice()),
            (b"0".as_slice(), b':', (true, Some(0)), (true, Some(0)), b"".as_slice()),
            (b"0:x".as_slice(), b':', (true, Some(0)), (true, Some(0)), b"x".as_slice()),
            (b"99".as_slice(), b':', (true, Some(99)), (true, Some(99)), b"".as_slice()),
            (b"99:y".as_slice(), b':', (true, Some(99)), (true, Some(99)), b"y".as_slice()),
            (b"255:z".as_slice(), b':', (true, Some(255)), (true, Some(255)), b"z".as_slice()),
            (b"256".as_slice(), b':', (true, Some(255)), (true, Some(256)), b"".as_slice()),
            (b"999:w".as_slice(), b':', (true, Some(255)), (true, Some(999)), b"w".as_slice()),
            (b"1800".as_slice(), b':', (true, Some(255)), (true, Some(1800)), b"".as_slice()),
            (b"1800:q".as_slice(), b':', (true, Some(255)), (true, Some(1800)), b"q".as_slice()),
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

        // Verify `parse_two_u16_comma_end` across 1-5+ digits and invalid inputs
        for (input, exp) in [
            (b"".as_slice(), None),
            (b"1,".as_slice(), None),
            (b"0,0".as_slice(), Some((0, 0))),
            (b"60,599".as_slice(), Some((60, 599))),
            (b"300,2999".as_slice(), Some((300, 2999))),
            (b"1200,80000".as_slice(), Some((1200, 65535))),
            (b"999,9999999999".as_slice(), None),
            (b"12,34a".as_slice(), None),
        ] {
            assert_eq!(parse_two_u16_comma_end(input), exp);
        }

        // Verify `parse_pl_slice` and `parse_vaf_slice` edge cases
        let mut pl = SmallVec::new();
        parse_pl_slice(b"0,45,1800,", &mut pl);
        assert_eq!(pl.as_slice(), &[0, 45, 1800, 0]);

        for vaf_in in [
            b".".as_slice(),
            b"0.5".as_slice(),
            b"0.60303,0".as_slice(),
            b"0.5,".as_slice(),
            b",0.5".as_slice(),
            b".5,1e-4,.,1.2.3,0.12345678901234".as_slice(),
        ] {
            let mut fast_vaf: SmallVec<[f32; 2]> = SmallVec::new();
            parse_vaf_slice(vaf_in, &mut fast_vaf);
            let mut slow_vaf: SmallVec<[f32; 2]> = SmallVec::new();
            if vaf_in != b"." && !vaf_in.is_empty() {
                let mut rem = vaf_in;
                while let Some(item) = next_delim_field(&mut rem, b',') {
                    slow_vaf.push(parse_f32_fast(item).unwrap_or(0.0));
                }
            }
            assert_eq!(fast_vaf, slow_vaf, "VAF mismatch for {:?}", vaf_in);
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
    fn test_swar_parse_u32_tab_fast_and_stream_canonical_ref_block() {
        // Test SWAR 8-digit helper across all 256 byte values at every lane position
        assert_eq!(parse_8_digits_swar(u64::from_le_bytes(*b"00000000")), Some(0));
        assert_eq!(
            parse_8_digits_swar(u64::from_le_bytes(*b"99999999")),
            Some(99_999_999)
        );
        assert_eq!(
            parse_8_digits_swar(u64::from_le_bytes(*b"12345678")),
            Some(12_345_678)
        );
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

        // Test single-pass stream canonical parser across all 3 canonical FORMATs, \n & \r\n, multi-line
        let lines = concat!(
            "10000001\t.\tT\t<*>\t0\t.\tEND=10000495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,60,599\n",
            "10000496\t.\tA\t<*>\t0\t.\tEND=123456789\tGT:GQ:MIN_DP:PL\t./.:0:448:0,0,0\r\n",
            "5\t.\tC\t<*>\t0\t.\tEND=9\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:28:0,60,599\n",
        );
        let mut cursor = lines.as_bytes();
        while !cursor.is_empty() {
            let nl = cursor.iter().position(|&b| b == b'\n').unwrap();
            let line_no_nl = &cursor[..nl];
            let expected = try_parse_canonical_ref_block_after_chrom(line_no_nl).unwrap();
            let (got, consumed) =
                try_parse_canonical_ref_block_from_stream(cursor).expect("stream fast path");
            assert_eq!(got, expected);
            assert_eq!(consumed, nl + 1);
            cursor = &cursor[consumed..];
        }

        // Non-canonical / edge cases MUST return None without reading past line end
        for bad in [
            // Truncated before newline (including trailing \r without \n)
            &b"10001\t.\tT\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,60,599"[..],
            b"10001\t.\tT\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:50:28:30:0,60,599\r",
            // Missing field (.) in numeric slot on line 1 must NOT scan across newline to next line's ':'!
            b"10001\t.\tC\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0/0:.:.:20:0,60,600\n0:0:0\n",
            // Phased / haploid / non-0 PL[0] / extra PS field / variant
            b"10001\t.\tC\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0|0:50:28:30:0,60,599\n",
            b"10001\t.\tC\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t0:45:18:19:0,990,990\n",
            b"10001\t.\tG\t<*>\t0\t.\tEND=10495\tGT:GQ:MIN_DP:MED_DP:PL\t./.:0:448:448:29,0,2369\n",
            b"10001\t.\tT\t<*>\t0\t.\tEND=10495\tGT:DP:GQ:MIN_DP:PL\t0/0:34:50:28:0,60,599:100\n",
            b"10001\t.\tA\tG,<*>\t30\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:30:20:10,10,0:0.5,0:300,0,300,300,300,300\n",
        ] {
            assert_eq!(try_parse_canonical_ref_block_from_stream(bad), None, "expected None for {:?}", String::from_utf8_lossy(bad));
        }

        // Verify ref_block_attrs_equal ignores reserved bytes
        let a = RefBlock::new(1, 50, 25, 45, 450, 45, 0);
        let mut b = a;
        b.reserved = [0xAA, 0xBB, 0xCC];
        assert!(ref_block_attrs_equal(&a, &b));
        b.filter = FilterStatus::LowQual as u8;
        assert!(!ref_block_attrs_equal(&a, &b));
    }
}
