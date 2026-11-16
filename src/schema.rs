use anyhow::{Context, Result, bail};
use bytemuck::{Pod, Zeroable};
use smallvec::SmallVec;

/// Bitflags for [`RefBlock::flags`].
pub const REF_FLAG_MISSING_GT: u8 = 1 << 0;
pub const REF_FLAG_PHASED: u8 = 1 << 1;
pub const REF_FLAG_SPANNING_DEL: u8 = 1 << 2;
pub const REF_FLAG_HAPLOID: u8 = 1 << 3;
pub const REF_FLAG_HAS_PS: u8 = 1 << 4;
pub const REF_FLAG_HAS_GQ: u8 = 1 << 5;

/// Compact 28-byte representation of a DeepVariant `<*>` reference-confidence block.
///
/// Layout is strictly 28 bytes with zero padding (`#[repr(C)]`, `Pod`, `Zeroable`),
/// allowing zero-copy casting of `&[RefBlock]` slices to/from `&[u8]`.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Pod, Zeroable)]
pub struct RefBlock {
    /// 1-based inclusive start coordinate on the contig.
    pub start: u32,
    /// 1-based inclusive end coordinate on the contig (`INFO/END`).
    pub end: u32,
    /// Phase set identifier (`FORMAT/PS`) when [`REF_FLAG_HAS_PS`] is set in `flags`.
    pub ps: u32,
    /// Read depth across the block (`FORMAT/DP` / `MED_DP`, falling back to `MIN_DP` if omitted).
    pub dp: u16,
    /// Minimum read depth across the block (`FORMAT/MIN_DP`, falling back to `DP` if `MIN_DP` is omitted).
    pub min_dp: u16,
    /// Phred-scaled likelihood for `0/0` (`PL[0]`).
    pub pl_00: u16,
    /// Phred-scaled likelihood for `0/<*>` (`PL[1]`).
    pub pl_01: u16,
    /// Phred-scaled likelihood for `<*>/<*>` (`PL[2]`).
    pub pl_11: u16,
    /// Genotype quality (`FORMAT/GQ`, clamped to `0..=255`).
    pub gq: u8,
    /// Bitflags (`REF_FLAG_*`).
    pub flags: u8,
    /// Per-record filter status ([`FilterStatus`] as `u8`; `0` = `Pass`).
    pub filter: u8,
    /// Reserved bytes to maintain 28-byte `#[repr(C)]` alignment with zero implicit padding.
    pub reserved: [u8; 3],
}

impl RefBlock {
    #[inline]
    pub const fn new(
        start: u32,
        end: u32,
        min_dp: u16,
        pl_01: u16,
        pl_11: u16,
        gq: u8,
        flags: u8,
    ) -> Self {
        let full_flags = if (flags & REF_FLAG_MISSING_GT) == 0 {
            flags | REF_FLAG_HAS_GQ
        } else {
            flags
        };
        Self {
            start,
            end,
            ps: 0,
            dp: min_dp,
            min_dp,
            pl_00: 0,
            pl_01,
            pl_11,
            gq,
            flags: full_flags,
            filter: FilterStatus::Pass as u8,
            reserved: [0; 3],
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub const fn new_full(
        start: u32,
        end: u32,
        dp: u16,
        min_dp: u16,
        pl_01: u16,
        pl_11: u16,
        gq: u8,
        flags: u8,
        filter: FilterStatus,
        ps: Option<u32>,
    ) -> Self {
        let full_flags = if (flags & REF_FLAG_MISSING_GT) == 0 {
            flags | REF_FLAG_HAS_GQ
        } else {
            flags
        };
        Self::new_with_pl00(
            start,
            end,
            dp,
            min_dp,
            0,
            pl_01,
            pl_11,
            gq,
            full_flags,
            filter,
            ps,
        )
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub const fn new_with_pl00(
        start: u32,
        end: u32,
        dp: u16,
        min_dp: u16,
        pl_00: u16,
        pl_01: u16,
        pl_11: u16,
        gq: u8,
        flags: u8,
        filter: FilterStatus,
        ps: Option<u32>,
    ) -> Self {
        let (ps_val, full_flags) = match ps {
            Some(v) => (v, flags | REF_FLAG_HAS_PS),
            None => (0, flags & !REF_FLAG_HAS_PS),
        };
        Self {
            start,
            end,
            ps: ps_val,
            dp,
            min_dp,
            pl_00,
            pl_01,
            pl_11,
            gq,
            flags: full_flags,
            filter: filter as u8,
            reserved: [0; 3],
        }
    }

    #[inline]
    pub const fn is_missing(&self) -> bool {
        (self.flags & REF_FLAG_MISSING_GT) != 0
    }

    #[inline]
    pub const fn has_gq(&self) -> bool {
        (self.flags & REF_FLAG_HAS_GQ) != 0
    }

    #[inline]
    pub const fn is_phased(&self) -> bool {
        (self.flags & REF_FLAG_PHASED) != 0
    }

    #[inline]
    pub const fn is_spanning_deletion(&self) -> bool {
        (self.flags & REF_FLAG_SPANNING_DEL) != 0
    }

    #[inline]
    pub const fn is_haploid(&self) -> bool {
        (self.flags & REF_FLAG_HAPLOID) != 0
    }

    #[inline]
    pub const fn filter_status(&self) -> FilterStatus {
        FilterStatus::from_u8(self.filter)
    }

    #[inline]
    pub const fn phase_set(&self) -> Option<u32> {
        if (self.flags & REF_FLAG_HAS_PS) != 0 {
            Some(self.ps)
        } else {
            None
        }
    }

    #[inline]
    pub const fn pl_array(&self) -> [u16; 3] {
        [self.pl_00, self.pl_01, self.pl_11]
    }

    /// Returns a copy of this block clamped to `[window_start, window_end]`.
    #[inline]
    pub fn clamp(&self, window_start: u32, window_end: u32) -> Option<Self> {
        let s = self.start.max(window_start);
        let e = self.end.min(window_end);
        if s <= e {
            Some(Self {
                start: s,
                end: e,
                ..*self
            })
        } else {
            None
        }
    }
}

/// Filter status on a DeepVariant record.
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FilterStatus {
    Pass = 0,
    RefCall = 1,
    LowQual = 2,
    NoCall = 3,
    Other = 4,
}

impl FilterStatus {
    #[inline]
    pub const fn from_u8(v: u8) -> Self {
        match v {
            0 => Self::Pass,
            1 => Self::RefCall,
            2 => Self::LowQual,
            3 => Self::NoCall,
            _ => Self::Other,
        }
    }

    #[inline]
    pub const fn as_bytes(self) -> &'static [u8] {
        match self {
            Self::Pass => b"PASS",
            Self::RefCall => b"RefCall",
            Self::LowQual | Self::Other => b"LowQual",
            Self::NoCall => b"NoCall",
        }
    }
}

/// Encodes a single allele slot in a haploid or diploid `GT` field.
/// - `0` represents `REF`.
/// - `1..=253` represents a 1-based alternate allele index.
/// - `u8::MAX - 1` (`0xFE`, [`GenotypeAllele::NONE`]) marks the unused second slot of a haploid genotype.
/// - `u8::MAX` (`0xFF`, [`GenotypeAllele::MISSING`]) represents a missing allele (`.`).
#[repr(transparent)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GenotypeAllele(pub u8);

impl GenotypeAllele {
    pub const NONE: Self = Self(u8::MAX - 1);
    pub const MISSING: Self = Self(u8::MAX);
    pub const REF: Self = Self(0);

    #[inline]
    pub const fn allele(idx: u8) -> Self {
        Self(idx)
    }

    #[inline]
    pub const fn is_none(self) -> bool {
        self.0 == Self::NONE.0
    }

    #[inline]
    pub const fn is_missing(self) -> bool {
        self.0 == Self::MISSING.0
    }

    #[inline]
    pub const fn index(self) -> Option<usize> {
        if self.0 >= Self::NONE.0 {
            None
        } else {
            Some(self.0 as usize)
        }
    }
}

pub type AlleleBytes = SmallVec<[u8; 8]>;

const VAR_FLAG_PHASED: u8 = 1 << 0;
const VAR_FLAG_HAS_MIN_DP: u8 = 1 << 1;
const VAR_FLAG_HAS_PS: u8 = 1 << 2;

/// Compact representation of a DeepVariant variant site record.
///
/// Inline `SmallVec` capacities are sized for the common biallelic case
/// (`REF`, `ALT_1`, `<*>`, 6 `PL` entries), avoiding heap allocations on >98% of sites.
#[derive(Debug, Clone, PartialEq)]
pub struct VariantRecord {
    /// 1-based genomic coordinate.
    pub pos: u32,
    /// Phred-scaled variant quality (`QUAL`).
    pub qual: f32,
    /// Filter status (`PASS`, `RefCall`, etc.).
    pub filter: FilterStatus,
    /// Reference allele bases.
    pub ref_allele: AlleleBytes,
    /// Concrete alternate alleles (excluding the implicit trailing `<*>` symbolic allele).
    pub alt_alleles: SmallVec<[AlleleBytes; 2]>,
    /// Called diploid genotype alleles (`0` = REF, `1..=m` = concrete ALT).
    pub gt: [GenotypeAllele; 2],
    /// Whether the genotype separator was phased (`|`).
    pub phased: bool,
    /// Genotype quality (`FORMAT/GQ`).
    pub gq: u8,
    /// Total read depth at site (`FORMAT/DP`).
    pub dp: u16,
    /// Minimum read depth at site (`FORMAT/MIN_DP`), if present.
    pub min_dp: Option<u16>,
    /// Allelic depths (`FORMAT/AD`).
    pub ad: SmallVec<[u16; 3]>,
    /// Variant allele frequencies (`FORMAT/VAF`).
    pub vaf: SmallVec<[f32; 2]>,
    /// Phred-scaled genotype likelihoods (`FORMAT/PL`), including the trailing `<*>` allele.
    pub pl: SmallVec<[u16; 6]>,
    /// Phase set identifier (`FORMAT/PS`), if present.
    pub ps: Option<u32>,
}

impl VariantRecord {
    /// Total number of alleles in the original gVCF record, including `REF`, concrete `ALT`s, and `<*>`.
    #[inline]
    pub fn total_gvcf_alleles(&self) -> usize {
        1 + self.alt_alleles.len() + 1
    }

    /// Inclusive 1-based end coordinate of this variant's reference span.
    #[inline]
    pub fn end_pos(&self) -> u32 {
        self.pos + (self.ref_allele.len() as u32).saturating_sub(1)
    }

    /// Returns true if this record carries a haploid genotype (`gt[1] == GenotypeAllele::NONE`).
    #[inline]
    pub const fn is_haploid(&self) -> bool {
        self.gt[1].is_none()
    }

    /// Serializes this `VariantRecord` into a byte buffer.
    pub fn encode_into(&self, buf: &mut Vec<u8>) {
        buf.extend_from_slice(&self.pos.to_le_bytes());
        buf.extend_from_slice(&self.qual.to_le_bytes());
        buf.push(self.filter as u8);
        buf.push(self.gt[0].0);
        buf.push(self.gt[1].0);
        let mut flags = u8::from(self.phased) * VAR_FLAG_PHASED;
        if self.min_dp.is_some() {
            flags |= VAR_FLAG_HAS_MIN_DP;
        }
        if self.ps.is_some() {
            flags |= VAR_FLAG_HAS_PS;
        }
        buf.push(flags);
        buf.push(self.gq);
        buf.extend_from_slice(&self.dp.to_le_bytes());
        if let Some(min_dp) = self.min_dp {
            buf.extend_from_slice(&min_dp.to_le_bytes());
        }
        if let Some(ps) = self.ps {
            buf.extend_from_slice(&ps.to_le_bytes());
        }

        // REF allele
        let ref_len = u16::try_from(self.ref_allele.len()).expect("REF allele > 65535 bp");
        buf.extend_from_slice(&ref_len.to_le_bytes());
        buf.extend_from_slice(&self.ref_allele);

        // Concrete ALT alleles
        let alt_count = u16::try_from(self.alt_alleles.len()).expect("ALT count > 65535");
        buf.extend_from_slice(&alt_count.to_le_bytes());
        for alt in &self.alt_alleles {
            let alt_len = u16::try_from(alt.len()).expect("ALT allele > 65535 bp");
            buf.extend_from_slice(&alt_len.to_le_bytes());
            buf.extend_from_slice(alt);
        }

        // AD
        let ad_count = u16::try_from(self.ad.len()).expect("AD count > 65535");
        buf.extend_from_slice(&ad_count.to_le_bytes());
        for &v in &self.ad {
            buf.extend_from_slice(&v.to_le_bytes());
        }

        // VAF
        let vaf_count = u16::try_from(self.vaf.len()).expect("VAF count > 65535");
        buf.extend_from_slice(&vaf_count.to_le_bytes());
        for &v in &self.vaf {
            buf.extend_from_slice(&v.to_le_bytes());
        }

        // PL
        let pl_count = u16::try_from(self.pl.len()).expect("PL count > 65535");
        buf.extend_from_slice(&pl_count.to_le_bytes());
        for &v in &self.pl {
            buf.extend_from_slice(&v.to_le_bytes());
        }
    }

    /// Deserializes a `VariantRecord` from a byte slice, advancing `cursor`.
    pub fn decode_from(bytes: &[u8], cursor: &mut usize) -> Result<Self> {
        let read_u8 = |c: &mut usize| -> Result<u8> {
            if *c + 1 > bytes.len() {
                bail!("Unexpected EOF reading u8 in VariantRecord");
            }
            let v = bytes[*c];
            *c += 1;
            Ok(v)
        };
        let read_u16 = |c: &mut usize| -> Result<u16> {
            if *c + 2 > bytes.len() {
                bail!("Unexpected EOF reading u16 in VariantRecord");
            }
            let v = u16::from_le_bytes(bytes[*c..*c + 2].try_into().unwrap());
            *c += 2;
            Ok(v)
        };
        let read_u32 = |c: &mut usize| -> Result<u32> {
            if *c + 4 > bytes.len() {
                bail!("Unexpected EOF reading u32 in VariantRecord");
            }
            let v = u32::from_le_bytes(bytes[*c..*c + 4].try_into().unwrap());
            *c += 4;
            Ok(v)
        };
        let read_f32 = |c: &mut usize| -> Result<f32> {
            if *c + 4 > bytes.len() {
                bail!("Unexpected EOF reading f32 in VariantRecord");
            }
            let v = f32::from_le_bytes(bytes[*c..*c + 4].try_into().unwrap());
            *c += 4;
            Ok(v)
        };

        let pos = read_u32(cursor)?;
        let qual = read_f32(cursor)?;
        let filter = FilterStatus::from_u8(read_u8(cursor)?);
        let gt0 = GenotypeAllele(read_u8(cursor)?);
        let gt1 = GenotypeAllele(read_u8(cursor)?);
        let flags = read_u8(cursor)?;
        let phased = (flags & VAR_FLAG_PHASED) != 0;
        let gq = read_u8(cursor)?;
        let dp = read_u16(cursor)?;
        let min_dp = if (flags & VAR_FLAG_HAS_MIN_DP) != 0 {
            Some(read_u16(cursor)?)
        } else {
            None
        };
        let ps = if (flags & VAR_FLAG_HAS_PS) != 0 {
            Some(read_u32(cursor)?)
        } else {
            None
        };

        let ref_len = read_u16(cursor)? as usize;
        if *cursor + ref_len > bytes.len() {
            bail!("Unexpected EOF reading REF allele");
        }
        let ref_allele = AlleleBytes::from_slice(&bytes[*cursor..*cursor + ref_len]);
        *cursor += ref_len;

        let alt_count = read_u16(cursor)? as usize;
        let mut alt_alleles = SmallVec::with_capacity(alt_count);
        for _ in 0..alt_count {
            let alt_len = read_u16(cursor)? as usize;
            if *cursor + alt_len > bytes.len() {
                bail!("Unexpected EOF reading ALT allele");
            }
            alt_alleles.push(AlleleBytes::from_slice(&bytes[*cursor..*cursor + alt_len]));
            *cursor += alt_len;
        }

        let ad_count = read_u16(cursor)? as usize;
        let mut ad = SmallVec::with_capacity(ad_count);
        for _ in 0..ad_count {
            ad.push(read_u16(cursor)?);
        }

        let vaf_count = read_u16(cursor)? as usize;
        let mut vaf = SmallVec::with_capacity(vaf_count);
        for _ in 0..vaf_count {
            vaf.push(read_f32(cursor)?);
        }

        let pl_count = read_u16(cursor)? as usize;
        let mut pl = SmallVec::with_capacity(pl_count);
        for _ in 0..pl_count {
            pl.push(read_u16(cursor)?);
        }

        Ok(Self {
            pos,
            qual,
            filter,
            ref_allele,
            alt_alleles,
            gt: [gt0, gt1],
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
}

/// All DeepVariant records for a single sample within a single Micro-Window (e.g., 100 kb).
///
/// Stored as a single value in `SurrealKV` under key `(contig_id, window_id, sample_id)`.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct PackedWindowBuffer {
    pub ref_blocks: Vec<RefBlock>,
    pub variants: Vec<VariantRecord>,
}

impl PackedWindowBuffer {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn is_empty(&self) -> bool {
        self.ref_blocks.is_empty() && self.variants.is_empty()
    }

    pub fn clear(&mut self) {
        self.ref_blocks.clear();
        self.variants.clear();
    }

    /// Encodes the entire window buffer into a compact binary blob.
    ///
    /// Format:
    /// - `ref_block_count: u32` (little-endian)
    /// - `variant_count: u32` (little-endian)
    /// - `ref_blocks`: `ref_block_count * 28` raw bytes (`bytemuck::cast_slice`)
    /// - `variants`: concatenated encoded `VariantRecord`s
    pub fn encode(&self) -> Vec<u8> {
        let ref_bytes: &[u8] = bytemuck::cast_slice(&self.ref_blocks);
        let mut buf = Vec::with_capacity(8 + ref_bytes.len() + self.variants.len() * 48);
        let num_ref = u32::try_from(self.ref_blocks.len()).expect("too many ref blocks");
        let num_var = u32::try_from(self.variants.len()).expect("too many variants");
        buf.extend_from_slice(&num_ref.to_le_bytes());
        buf.extend_from_slice(&num_var.to_le_bytes());
        buf.extend_from_slice(ref_bytes);
        for var in &self.variants {
            var.encode_into(&mut buf);
        }
        buf
    }

    /// Decodes a `PackedWindowBuffer` from a binary slice stored in `SurrealKV`.
    pub fn decode(bytes: &[u8]) -> Result<Self> {
        if bytes.len() < 8 {
            bail!("PackedWindowBuffer too short (< 8 bytes)");
        }
        let num_ref = u32::from_le_bytes(bytes[0..4].try_into().unwrap()) as usize;
        let num_var = u32::from_le_bytes(bytes[4..8].try_into().unwrap()) as usize;

        let ref_byte_len = num_ref
            .checked_mul(std::mem::size_of::<RefBlock>())
            .context("RefBlock byte length overflow")?;
        let ref_end = 8 + ref_byte_len;
        if ref_end > bytes.len() {
            bail!("PackedWindowBuffer truncated inside RefBlock array");
        }

        // Copy into aligned Vec<RefBlock> so unaligned input slices are always safe.
        let mut ref_blocks = vec![RefBlock::zeroed(); num_ref];
        bytemuck::cast_slice_mut::<RefBlock, u8>(&mut ref_blocks)
            .copy_from_slice(&bytes[8..ref_end]);

        let mut cursor = ref_end;
        let mut variants = Vec::with_capacity(num_var);
        for _ in 0..num_var {
            variants.push(VariantRecord::decode_from(bytes, &mut cursor)?);
        }

        Ok(Self {
            ref_blocks,
            variants,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use smallvec::smallvec;

    #[test]
    fn test_ref_block_size_and_clamp() {
        assert_eq!(std::mem::size_of::<RefBlock>(), 28);
        let block = RefBlock::new(95_000, 105_000, 32, 60, 900, 50, 0);
        assert!(!block.is_missing());
        assert!(block.has_gq());
        assert_eq!(block.dp, 32);
        assert_eq!(block.min_dp, 32);
        assert_eq!(block.pl_array(), [0, 60, 900]);

        let clamped_w0 = block.clamp(1, 100_000).unwrap();
        assert_eq!(clamped_w0.start, 95_000);
        assert_eq!(clamped_w0.end, 100_000);

        let clamped_w1 = block.clamp(100_001, 200_000).unwrap();
        assert_eq!(clamped_w1.start, 100_001);
        assert_eq!(clamped_w1.end, 105_000);

        assert!(block.clamp(200_001, 300_000).is_none());
    }

    #[test]
    fn test_packed_window_buffer_roundtrip() {
        let mut buf = PackedWindowBuffer::new();
        buf.ref_blocks.push(RefBlock::new_full(
            100,
            250,
            34,
            28,
            45,
            450,
            45,
            REF_FLAG_PHASED,
            FilterStatus::Pass,
            Some(100),
        ));
        buf.ref_blocks.push(RefBlock::new(
            252,
            500,
            0,
            0,
            0,
            0,
            REF_FLAG_MISSING_GT,
        ));

        buf.variants.push(VariantRecord {
            pos: 251,
            qual: 42.5,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: true,
            gq: 42,
            dp: 31,
            min_dp: Some(29),
            ad: smallvec![15, 16],
            vaf: smallvec![0.516129],
            pl: smallvec![420, 0, 390, 460, 430, 990],
            ps: Some(100),
        });

        let encoded = buf.encode();
        let decoded = PackedWindowBuffer::decode(&encoded).expect("decode failed");
        assert_eq!(buf, decoded);
    }
}
