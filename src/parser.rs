use crate::schema::{
    AlleleBytes, FilterStatus, GenotypeAllele, PackedWindowBuffer, REF_FLAG_HAPLOID,
    REF_FLAG_MISSING_GT, REF_FLAG_PHASED, REF_FLAG_SPANNING_DEL, RefBlock, VariantRecord,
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
    std::str::from_utf8(bytes).ok()?.parse::<f32>().ok()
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

/// Extracts `END=<u32>` from a VCF `INFO` column.
#[inline]
pub fn parse_info_end(info: &[u8], default_pos: u32) -> u32 {
    if info == b"." || info.is_empty() {
        return default_pos;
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

    // Split the 10 mandatory VCF columns by '\t'
    let mut cols = line.splitn(10, |&b| b == b'\t');
    let chrom = cols.next().ok_or_else(|| anyhow::anyhow!("Missing CHROM"))?;
    let pos_bytes = cols.next().ok_or_else(|| anyhow::anyhow!("Missing POS"))?;
    let _id = cols.next().ok_or_else(|| anyhow::anyhow!("Missing ID"))?;
    let ref_allele = cols.next().ok_or_else(|| anyhow::anyhow!("Missing REF"))?;
    let alt_col = cols.next().ok_or_else(|| anyhow::anyhow!("Missing ALT"))?;
    let qual_col = cols.next().ok_or_else(|| anyhow::anyhow!("Missing QUAL"))?;
    let filter_col = cols.next().ok_or_else(|| anyhow::anyhow!("Missing FILTER"))?;
    let info_col = cols.next().ok_or_else(|| anyhow::anyhow!("Missing INFO"))?;
    let format_col = cols.next().ok_or_else(|| anyhow::anyhow!("Missing FORMAT"))?;
    let sample_col = cols.next().ok_or_else(|| anyhow::anyhow!("Missing SAMPLE"))?;

    let pos = parse_u32_fast(pos_bytes)
        .ok_or_else(|| anyhow::anyhow!("Invalid POS in gVCF line"))?;

    // Check if this is a pure reference-confidence block (`ALT` is `<*>` or `<NON_REF>`)
    if alt_col == b"<*>" || alt_col == b"<NON_REF>" {
        let block = parse_ref_block(pos, filter_col, info_col, format_col, sample_col)?;
        return Ok(Some(ParsedGvcfRecord::RefBlock { chrom, block }));
    }

    // Otherwise, parse as a VariantRecord
    let record = parse_variant_record(
        pos,
        ref_allele,
        alt_col,
        qual_col,
        filter_col,
        format_col,
        sample_col,
    )?;
    Ok(Some(ParsedGvcfRecord::Variant { chrom, record }))
}

#[inline]
fn parse_filter_status(filter_col: &[u8]) -> FilterStatus {
    match filter_col {
        b"PASS" | b"." => FilterStatus::Pass,
        b"RefCall" => FilterStatus::RefCall,
        b"LowQual" => FilterStatus::LowQual,
        _ => FilterStatus::Other,
    }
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

    let mut flags: u8 = 0;
    let mut gq: u8 = 0;
    let mut dp: u16 = 0;
    let mut min_dp: u16 = 0;
    let mut pl_01: u16 = 0;
    let mut pl_11: u16 = 0;
    let mut ps: Option<u32> = None;

    // Fast path for DeepVariant's canonical reference block FORMATs:
    // `GT:GQ:MIN_DP:PL` or `GT:DP:GQ:MIN_DP:PL`
    if format_col == b"GT:GQ:MIN_DP:PL" {
        let mut s_iter = sample_col.split(|&b| b == b':');
        if let Some(gt_b) = s_iter.next() {
            let (gt, phased, is_missing) = parse_gt(gt_b);
            if is_missing {
                flags |= REF_FLAG_MISSING_GT;
            }
            if phased {
                flags |= REF_FLAG_PHASED;
            }
            if gt[1].is_none() {
                flags |= REF_FLAG_HAPLOID;
            }
        }
        if let Some(gq_b) = s_iter.next() {
            gq = parse_u8_clamped(gq_b).unwrap_or(0);
        }
        if let Some(dp_b) = s_iter.next() {
            min_dp = parse_u16_clamped(dp_b).unwrap_or(0);
            dp = min_dp;
        }
        if let Some(pl_b) = s_iter.next() {
            let mut pl_iter = pl_b.split(|&b| b == b',');
            let _pl_00 = pl_iter.next();
            if let Some(p01) = pl_iter.next() {
                pl_01 = parse_u16_clamped(p01).unwrap_or(0);
            }
            if let Some(p11) = pl_iter.next() {
                pl_11 = parse_u16_clamped(p11).unwrap_or(0);
            } else if (flags & REF_FLAG_HAPLOID) != 0 {
                pl_11 = pl_01;
            }
        }
    } else if format_col == b"GT:DP:GQ:MIN_DP:PL" {
        let mut s_iter = sample_col.split(|&b| b == b':');
        if let Some(gt_b) = s_iter.next() {
            let (gt, phased, is_missing) = parse_gt(gt_b);
            if is_missing {
                flags |= REF_FLAG_MISSING_GT;
            }
            if phased {
                flags |= REF_FLAG_PHASED;
            }
            if gt[1].is_none() {
                flags |= REF_FLAG_HAPLOID;
            }
        }
        let dp_opt = s_iter.next().and_then(parse_u16_clamped);
        if let Some(gq_b) = s_iter.next() {
            gq = parse_u8_clamped(gq_b).unwrap_or(0);
        }
        let min_dp_opt = s_iter.next().and_then(parse_u16_clamped);
        dp = dp_opt.or(min_dp_opt).unwrap_or(0);
        min_dp = min_dp_opt.or(dp_opt).unwrap_or(0);
        if let Some(pl_b) = s_iter.next() {
            let mut pl_iter = pl_b.split(|&b| b == b',');
            let _pl_00 = pl_iter.next();
            if let Some(p01) = pl_iter.next() {
                pl_01 = parse_u16_clamped(p01).unwrap_or(0);
            }
            if let Some(p11) = pl_iter.next() {
                pl_11 = parse_u16_clamped(p11).unwrap_or(0);
            } else if (flags & REF_FLAG_HAPLOID) != 0 {
                pl_11 = pl_01;
            }
        }
    } else {
        // Fallback for arbitrary FORMAT tag order
        let mut saw_p11 = false;
        let mut dp_opt: Option<u16> = None;
        let mut min_dp_opt: Option<u16> = None;
        for (k, v) in format_col
            .split(|&b| b == b':')
            .zip(sample_col.split(|&b| b == b':'))
        {
            match k {
                b"GT" => {
                    let (gt, phased, is_missing) = parse_gt(v);
                    if is_missing {
                        flags |= REF_FLAG_MISSING_GT;
                    }
                    if phased {
                        flags |= REF_FLAG_PHASED;
                    }
                    if gt[1].is_none() {
                        flags |= REF_FLAG_HAPLOID;
                    }
                }
                b"GQ" => gq = parse_u8_clamped(v).unwrap_or(0),
                b"DP" => dp_opt = parse_u16_clamped(v),
                b"MIN_DP" => min_dp_opt = parse_u16_clamped(v),
                b"PS" => ps = parse_u32_fast(v),
                b"PL" => {
                    let mut pl_iter = v.split(|&b| b == b',');
                    let _pl_00 = pl_iter.next();
                    if let Some(p01) = pl_iter.next() {
                        pl_01 = parse_u16_clamped(p01).unwrap_or(0);
                    }
                    if let Some(p11) = pl_iter.next() {
                        pl_11 = parse_u16_clamped(p11).unwrap_or(0);
                        saw_p11 = true;
                    }
                }
                _ => {}
            }
        }
        dp = dp_opt.or(min_dp_opt).unwrap_or(0);
        min_dp = min_dp_opt.or(dp_opt).unwrap_or(0);
        if !saw_p11 && (flags & REF_FLAG_HAPLOID) != 0 {
            pl_11 = pl_01;
        }
    }

    Ok(RefBlock::new_full(
        pos, end, dp, min_dp, pl_01, pl_11, gq, flags, filter, ps,
    ))
}

fn parse_variant_record(
    pos: u32,
    ref_allele_col: &[u8],
    alt_col: &[u8],
    qual_col: &[u8],
    filter_col: &[u8],
    format_col: &[u8],
    sample_col: &[u8],
) -> Result<VariantRecord> {
    let qual = parse_f32_fast(qual_col).unwrap_or(0.0);
    let filter = parse_filter_status(filter_col);

    let ref_allele = AlleleBytes::from_slice(ref_allele_col);
    let mut alt_alleles: SmallVec<[AlleleBytes; 2]> = SmallVec::new();
    for alt in alt_col.split(|&b| b == b',') {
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
                if v != b"." {
                    for item in v.split(|&b| b == b',') {
                        ad.push(parse_u16_clamped(item).unwrap_or(0));
                    }
                }
            }
            b"VAF" => {
                if v != b"." {
                    for item in v.split(|&b| b == b',') {
                        vaf.push(parse_f32_fast(item).unwrap_or(0.0));
                    }
                }
            }
            b"PL" => {
                if v != b"." {
                    for item in v.split(|&b| b == b',') {
                        pl.push(parse_u16_clamped(item).unwrap_or(0));
                    }
                }
            }
            _ => {}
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
                self.windows[w_idx].ref_blocks.push(sub_block);
            }
        }
    }

    /// Inserts a `VariantRecord` into the Micro-Window owning `record.pos`.
    ///
    /// - If `record` is a `RefCall` (`0/0`), also synthesizes a 1-bp (or multi-bp) `RefBlock`
    ///   for downstream coordinates if it spans across multiple bases.
    /// - If `record` is a multi-base deletion whose reference span crosses a Micro-Window boundary,
    ///   seeds a spanning block (`REF_FLAG_SPANNING_DEL`) into subsequent overlapping Micro-Windows.
    pub fn push_variant(&mut self, record: VariantRecord) {
        let end_pos = record.end_pos();
        if end_pos < self.region_start || record.pos > self.region_end {
            return;
        }

        // If the variant's anchor position is inside `[region_start, region_end]`, assign to its window
        if record.pos >= self.region_start {
            let w_idx = ((record.pos - self.region_start) / self.window_size) as usize;
            let (_w_start, w_end) = self.window_bounds(w_idx);

            // If a deletion spans past `w_end` (or covers bases > record.pos), seed a spanning RefBlock
            // for the trailing bases `[record.pos + 1 ..= end_pos]` so any SNP inside the deletion span
            // in this or the next window sees the sample's coverage/state.
            if end_pos > record.pos {
                let synth_block = synthesize_spanning_block_from_variant(&record);
                self.push_ref_block(synth_block);
            }

            let _ = w_end;
            self.windows[w_idx].variants.push(record);
        } else {
            // Variant started before `region_start`, but its deletion span extends into `[region_start, region_end]`
            let synth_block = synthesize_spanning_block_from_variant(&record);
            self.push_ref_block(synth_block);
        }
    }

    /// Consumes the packer and returns `(global_window_id, PackedWindowBuffer)` for all
    /// non-empty Micro-Windows in `[region_start, region_end]`.
    pub fn into_non_empty_windows(self) -> Vec<(u32, PackedWindowBuffer)> {
        let base_window_id = (self.region_start - 1) / self.window_size;
        self.windows
            .into_iter()
            .enumerate()
            .filter_map(|(w_idx, buf)| {
                if buf.is_empty() {
                    None
                } else {
                    Some((base_window_id + w_idx as u32, buf))
                }
            })
            .collect()
    }
}

/// Synthesizes a `RefBlock` covering `[record.pos + 1 ..= record.end_pos()]` for multi-base
/// `REF` records (either `RefCall` multi-base records or called deletions).
fn synthesize_spanning_block_from_variant(record: &VariantRecord) -> RefBlock {
    let start = record.pos.saturating_add(1);
    let end = record.end_pos();
    let is_haploid = record.is_haploid();
    let mut base_flags = if is_haploid { REF_FLAG_HAPLOID } else { 0 };
    if record.phased && !is_haploid {
        base_flags |= REF_FLAG_PHASED;
    }
    let min_dp = record.min_dp.unwrap_or(record.dp);
    let is_hom_ref = record.gt[0] == GenotypeAllele::REF
        && (is_haploid || record.gt[1] == GenotypeAllele::REF);
    if is_hom_ref {
        // RefCall / 0/0 (or haploid 0) multi-base record: use `<*>` likelihoods from the record
        let m_s = record.alt_alleles.len();
        let non_ref = m_s + 1;
        if is_haploid && record.pl.len() == record.total_gvcf_alleles() {
            let pl_non_ref = record.pl.get(non_ref).copied().unwrap_or(record.gq as u16);
            RefBlock::new_full(
                start,
                end,
                record.dp,
                min_dp,
                pl_non_ref,
                pl_non_ref,
                record.gq,
                base_flags,
                record.filter,
                None,
            )
        } else {
            let idx_01 = crate::pl::diploid_pl_index(0, non_ref);
            let idx_11 = crate::pl::diploid_pl_index(non_ref, non_ref);
            let pl_01 = record.pl.get(idx_01).copied().unwrap_or(record.gq as u16);
            let pl_11 = record.pl.get(idx_11).copied().unwrap_or(0);
            RefBlock::new_full(
                start,
                end,
                record.dp,
                min_dp,
                pl_01,
                pl_11,
                record.gq,
                base_flags,
                record.filter,
                record.ps,
            )
        }
    } else {
        // Called deletion spanning `[pos + 1 ..= end]`: mark with REF_FLAG_SPANNING_DEL
        RefBlock::new_full(
            start,
            end,
            record.dp,
            min_dp,
            0,
            0,
            record.gq,
            REF_FLAG_SPANNING_DEL | REF_FLAG_MISSING_GT | base_flags,
            record.filter,
            None,
        )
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
                assert_eq!(
                    record.gt,
                    [GenotypeAllele::REF, GenotypeAllele::allele(1)]
                );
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
}
