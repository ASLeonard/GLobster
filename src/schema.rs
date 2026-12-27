use bytemuck::{Pod, Zeroable};
use smallvec::SmallVec;

/// Bitflags for [`RefBlock::flags`].
pub const REF_FLAG_MISSING_GT: u8 = 1 << 0;
pub const REF_FLAG_PHASED: u8 = 1 << 1;
/// Restricts a `--pVCF`-synthesized multi-base missing-GT `RefBlock` so it applies only when
/// wholly contained within the queried site span (`b.start >= span_start && b.end <= span_end`),
/// preventing multi-base `./.` sites from poisoning overlapping neighboring `0/0` sites while
/// leaving regular batch gVCF merges untouched.
pub const REF_FLAG_EXACT_SITE_ONLY: u8 = 1 << 2;
pub const REF_FLAG_HAPLOID: u8 = 1 << 3;
pub const REF_FLAG_HAS_PS: u8 = 1 << 4;
pub const REF_FLAG_HAS_GQ: u8 = 1 << 5;
pub const REF_FLAG_PARTIAL_GAP: u8 = 1 << 6;
pub const REF_FLAG_SPLIT_CONT: u8 = 1 << 7;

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
            start, end, dp, min_dp, 0, pl_01, pl_11, gq, full_flags, filter, ps,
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
    pub const fn is_haploid(&self) -> bool {
        (self.flags & REF_FLAG_HAPLOID) != 0
    }

    #[inline]
    pub const fn has_partial_gap(&self) -> bool {
        (self.flags & REF_FLAG_PARTIAL_GAP) != 0
    }

    #[inline]
    pub const fn is_exact_site_only(&self) -> bool {
        (self.flags & (REF_FLAG_MISSING_GT | REF_FLAG_EXACT_SITE_ONLY))
            == (REF_FLAG_MISSING_GT | REF_FLAG_EXACT_SITE_ONLY)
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

    #[cfg(test)]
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

    /// Compares all non-coordinate `RefBlock` attributes via fixed-width integer loads
    /// while ignoring `start`, `end`, and the trailing 3 `reserved` padding bytes.
    #[inline(always)]
    pub fn same_attrs(&self, other: &Self) -> bool {
        let ab = bytemuck::bytes_of(self);
        let bb = bytemuck::bytes_of(other);
        u64::from_ne_bytes(ab[8..16].try_into().unwrap())
            == u64::from_ne_bytes(bb[8..16].try_into().unwrap())
            && u64::from_ne_bytes(ab[16..24].try_into().unwrap())
                == u64::from_ne_bytes(bb[16..24].try_into().unwrap())
            && self.filter == other.filter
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
/// - `1..=65533` represents a 1-based alternate allele index.
/// - `u16::MAX - 1` (`0xFFFE`, [`GenotypeAllele::NONE`]) marks the unused second slot of a haploid genotype.
/// - `u16::MAX` (`0xFFFF`, [`GenotypeAllele::MISSING`]) represents a missing allele (`.`).
#[repr(transparent)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GenotypeAllele(pub u16);

impl GenotypeAllele {
    pub const NONE: Self = Self(u16::MAX - 1);
    pub const MISSING: Self = Self(u16::MAX);
    pub const REF: Self = Self(0);

    #[inline]
    pub const fn allele(idx: u16) -> Self {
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
    pub alt_alleles: SmallVec<[AlleleBytes; 1]>,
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
}

/// All DeepVariant records for a single sample within a single Micro-Window (e.g., 131,072 bp).
#[derive(Debug, Default, Clone, PartialEq)]
pub struct PackedWindowBuffer {
    pub ref_blocks: Vec<RefBlock>,
    pub variants: Vec<VariantRecord>,
    /// True when synthesized from an existing `--pVCF` cohort rather than a raw gVCF.
    pub is_pvcf_synthesized: bool,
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
        self.is_pvcf_synthesized = false;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
    fn test_variant_record_inline_smallvec_sizes() {
        assert_eq!(std::mem::size_of::<AlleleBytes>(), 24);
        assert_eq!(std::mem::size_of::<SmallVec<[u16; 3]>>(), 24);
        assert_eq!(std::mem::size_of::<SmallVec<[f32; 2]>>(), 24);
        assert_eq!(std::mem::size_of::<SmallVec<[u16; 6]>>(), 24);
        assert_eq!(std::mem::size_of::<VariantRecord>(), 160);
    }
}
