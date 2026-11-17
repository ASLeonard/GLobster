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

#[inline]
pub fn parse_f32_fast(bytes: &[u8]) -> Option<f32> {
    if bytes.is_empty() || bytes == b"." {
        return None;
    }
    let mut int_part: u64 = 0;
    let mut frac_part: u64 = 0;
    let mut frac_scale: f64 = 1.0;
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
        } else if frac_scale < 1e12 {
            frac_part = frac_part * 10 + d as u64;
            frac_scale *= 10.0;
        }
    }
    Some(((int_part as f64) + (frac_part as f64) / frac_scale) as f32)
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

/// Fast SWAR byte search for `needle` in `haystack`.
#[inline]
pub fn find_byte(haystack: &[u8], needle: u8) -> Option<usize> {
    let len = haystack.len();
    let mut i = 0usize;
    if len >= 16 {
        let splat = u64::from_ne_bytes([needle; 8]);
        while i + 8 <= len {
            let chunk = u64::from_ne_bytes(haystack[i..i + 8].try_into().unwrap());
            let x = chunk ^ splat;
            let has_zero = (x.wrapping_sub(0x0101_0101_0101_0101)) & !x & 0x8080_8080_8080_8080;
            if has_zero != 0 {
                #[cfg(target_endian = "little")]
                let byte_idx = (has_zero.trailing_zeros() >> 3) as usize;
                #[cfg(target_endian = "big")]
                let byte_idx = (has_zero.leading_zeros() >> 3) as usize;
                return Some(i + byte_idx);
            }
            i += 8;
        }
    }
    while i < len {
        if haystack[i] == needle {
            return Some(i);
        }
        i += 1;
    }
    None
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

/// Parses an unsigned decimal integer from `rem` up to `delim` (or end-of-slice),
/// advancing `rem` past `delim`. Returns `None` for `.`, empty, or non-digit fields.
#[inline]
fn parse_u32_delim(rem: &mut &[u8], delim: u8) -> (bool, Option<u32>) {
    let bytes = *rem;
    let len = bytes.len();
    if len == 0 {
        return (false, None);
    }
    if bytes[0] == b'.' && (len == 1 || bytes[1] == delim) {
        *rem = if len > 1 { &bytes[2..] } else { &[] };
        return (true, None);
    }
    let mut val: u32 = 0;
    let mut valid = true;
    let mut i = 0;
    while i < len {
        let b = bytes[i];
        if b == delim {
            *rem = &bytes[i + 1..];
            return (true, if i > 0 && valid { Some(val) } else { None });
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
    (true, if i > 0 && valid { Some(val) } else { None })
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

/// Parses a DeepVariant gVCF line when the `CHROM` column and its trailing `\t` have already
/// been split off (avoiding redundant re-scanning of `CHROM` during indexed region reads).
pub fn parse_gvcf_line_after_chrom<'a>(
    chrom: &'a [u8],
    after_chrom: &'a [u8],
) -> Result<Option<ParsedGvcfRecord<'a>>> {
    let mut rem = after_chrom.strip_suffix(b"\r").unwrap_or(after_chrom);
    let (_, pos_opt) = parse_u32_delim(&mut rem, b'\t');
    let pos = pos_opt.ok_or_else(|| anyhow::anyhow!("Invalid POS in gVCF line"))?;

    // Fast path for canonical DeepVariant `<*>` reference blocks:
    // `.\t<1-base REF>\t<*>\t0\t.\tEND=<u32>\t<FORMAT>\t<SAMPLE>`
    if rem.len() >= 16
        && rem[0] == b'.'
        && rem[1] == b'\t'
        && rem[3] == b'\t'
        && &rem[4..8] == b"<*>\t"
        && &rem[8..16] == b"0\t.\tEND="
    {
        let mut r = &rem[16..];
        let (found_end, end_opt) = parse_u32_delim(&mut r, b'\t');
        if found_end && let Some(end) = end_opt {
            if let Some(sample_col) = r.strip_prefix(b"GT:GQ:MIN_DP:MED_DP:PL\t") {
                return Ok(Some(ParsedGvcfRecord::RefBlock {
                    chrom,
                    block: parse_ref_block_med_dp(pos, end, FilterStatus::Pass, sample_col),
                }));
            }
            if let Some(sample_col) = r.strip_prefix(b"GT:GQ:MIN_DP:PL\t") {
                return Ok(Some(ParsedGvcfRecord::RefBlock {
                    chrom,
                    block: parse_ref_block_min_dp(pos, end, FilterStatus::Pass, sample_col),
                }));
            }
        }
    }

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

#[inline]
fn parse_ref_block_pl(mut pl_b: &[u8], is_haploid: bool) -> (u16, u16, u16) {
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

#[inline]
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

#[inline]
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

#[inline]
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

#[inline]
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

#[inline]
pub(crate) fn parse_vaf_slice(mut v: &[u8], vaf: &mut SmallVec<[f32; 2]>) {
    if v != b"." && !v.is_empty() {
        while let Some(item) = next_delim_field(&mut v, b',') {
            vaf.push(parse_f32_fast(item).unwrap_or(0.0));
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

    if format_col == b"GT:GQ:DP:AD:VAF:PS:PL" {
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
    } else if format_col == b"GT:GQ:DP:AD:VAF:PL" {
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
}

impl RegionWindowPacker {
    pub fn new(region_start: u32, region_end: u32, window_size: u32) -> Self {
        assert!(region_start >= 1 && region_end >= region_start && window_size >= 1);
        let span = region_end - region_start + 1;
        let num_windows = span.div_ceil(window_size) as usize;
        Self {
            region_start,
            region_end,
            window_size,
            windows: vec![PackedWindowBuffer::new(); num_windows],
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
    pub fn push_ref_block(&mut self, block: RefBlock) {
        if block.end < self.region_start || block.start > self.region_end {
            return;
        }
        let clamped_start = block.start.max(self.region_start);
        let clamped_end = block.end.min(self.region_end);

        let first_win = ((clamped_start - self.region_start) / self.window_size) as usize;
        let last_win = ((clamped_end - self.region_start) / self.window_size) as usize;

        for w_idx in first_win..=last_win {
            let (w_start, w_end) = self.window_bounds(w_idx);
            if let Some(sub_block) = block.clamp(w_start, w_end) {
                let blocks = &mut self.windows[w_idx].ref_blocks;
                if let Some(last) = blocks.last_mut()
                    && last.end.saturating_add(1) == sub_block.start
                    && last.dp == sub_block.dp
                    && last.min_dp == sub_block.min_dp
                    && last.pl_00 == sub_block.pl_00
                    && last.pl_01 == sub_block.pl_01
                    && last.pl_11 == sub_block.pl_11
                    && last.gq == sub_block.gq
                    && last.flags == sub_block.flags
                    && last.filter == sub_block.filter
                    && last.ps == sub_block.ps
                {
                    last.end = sub_block.end;
                } else {
                    blocks.push(sub_block);
                }
            }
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
            self.windows[w_idx].variants.push(record.clone());
        }
        self.windows[last_win].variants.push(record);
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
                    buf.ref_blocks.shrink_to_fit();
                    buf.variants.shrink_to_fit();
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
}
