use bytemuck::{Pod, Zeroable};
use std::borrow::Borrow;
use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::ops::{Deref, DerefMut};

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
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Pod, Zeroable)]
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

impl Default for GenotypeAllele {
    #[inline]
    fn default() -> Self {
        Self::MISSING
    }
}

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

/// Zero-dependency, 100%-safe compact slice storing up to `N` elements inline and falling back
/// to an exact-sized `Box<[T]>` on the heap when `len > N`.
///
/// Compared to `SmallVec`, omitting the dynamic `Vec` capacity word lets `24 B` slots hold up to
/// `22 B` of inline payload (`22 bp` DNA alleles, `10` `u16` PL/AD values, `5` `f32` VAF values).
pub enum CompactSlice<T, const N: usize> {
    Inline { len: u8, buf: [T; N] },
    Heap(Box<[T]>),
}

impl<T, const N: usize> CompactSlice<T, N> {
    #[inline(always)]
    pub fn new() -> Self
    where
        T: Default,
    {
        const { assert!(N <= u8::MAX as usize) };
        Self::Inline {
            len: 0,
            buf: std::array::from_fn(|_| T::default()),
        }
    }

    #[inline]
    pub fn as_slice(&self) -> &[T] {
        match self {
            Self::Inline { len, buf } => &buf[..*len as usize],
            Self::Heap(b) => b,
        }
    }

    #[inline]
    pub fn as_mut_slice(&mut self) -> &mut [T] {
        match self {
            Self::Inline { len, buf } => &mut buf[..*len as usize],
            Self::Heap(b) => b,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        match self {
            Self::Inline { len, .. } => *len as usize,
            Self::Heap(b) => b.len(),
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn from_slice(src: &[T]) -> Self
    where
        T: Clone + Default,
    {
        const { assert!(N <= u8::MAX as usize) };
        let len = src.len();
        if len <= N {
            let mut buf: [T; N] = std::array::from_fn(|_| T::default());
            buf[..len].clone_from_slice(src);
            Self::Inline {
                len: len as u8,
                buf,
            }
        } else {
            Self::Heap(src.into())
        }
    }

    #[inline]
    pub fn from_elem(elem: T, count: usize) -> Self
    where
        T: Clone + Default,
    {
        const { assert!(N <= u8::MAX as usize) };
        if count <= N {
            let buf: [T; N] = std::array::from_fn(|i| {
                if i < count {
                    elem.clone()
                } else {
                    T::default()
                }
            });
            Self::Inline {
                len: count as u8,
                buf,
            }
        } else {
            Self::Heap(vec![elem; count].into_boxed_slice())
        }
    }

    #[inline]
    pub fn from_vec(v: Vec<T>) -> Self
    where
        T: Default,
    {
        const { assert!(N <= u8::MAX as usize) };
        let len = v.len();
        if len <= N {
            let mut it = v.into_iter();
            let buf = std::array::from_fn(|i| {
                if i < len {
                    it.next().unwrap()
                } else {
                    T::default()
                }
            });
            Self::Inline {
                len: len as u8,
                buf,
            }
        } else {
            Self::Heap(v.into_boxed_slice())
        }
    }

    #[inline]
    pub fn try_from_fn<E, F>(len: usize, mut f: F) -> Result<Self, E>
    where
        T: Default,
        F: FnMut(usize) -> Result<T, E>,
    {
        const { assert!(N <= u8::MAX as usize) };
        if len <= N {
            let mut buf: [T; N] = std::array::from_fn(|_| T::default());
            for (i, slot) in buf[..len].iter_mut().enumerate() {
                *slot = f(i)?;
            }
            Ok(Self::Inline {
                len: len as u8,
                buf,
            })
        } else {
            let mut v = Vec::with_capacity(len);
            for i in 0..len {
                v.push(f(i)?);
            }
            Ok(Self::Heap(v.into_boxed_slice()))
        }
    }

    #[inline]
    pub fn clear(&mut self)
    where
        T: Default,
    {
        match self {
            Self::Inline { len, buf } => {
                for slot in &mut buf[..*len as usize] {
                    *slot = T::default();
                }
                *len = 0;
            }
            Self::Heap(_) => {
                *self = Self::new();
            }
        }
    }

    #[inline]
    pub fn push(&mut self, value: T)
    where
        T: Default,
    {
        match self {
            Self::Inline { len, buf } => {
                let l = *len as usize;
                if l < N {
                    buf[l] = value;
                    *len += 1;
                } else {
                    let mut v = Vec::with_capacity(N + 1);
                    for slot in &mut buf[..N] {
                        v.push(std::mem::take(slot));
                    }
                    v.push(value);
                    *self = Self::Heap(v.into_boxed_slice());
                }
            }
            Self::Heap(b) => {
                let mut v = std::mem::take(b).into_vec();
                v.push(value);
                *self = Self::Heap(v.into_boxed_slice());
            }
        }
    }

    #[inline]
    pub fn remove(&mut self, index: usize) -> T
    where
        T: Default,
    {
        match self {
            Self::Inline { len, buf } => {
                let l = *len as usize;
                assert!(index < l, "removal index {index} out of bounds for len {l}");
                let val = std::mem::take(&mut buf[index]);
                buf[index..l].rotate_left(1);
                *len = (l - 1) as u8;
                val
            }
            Self::Heap(b) => {
                let mut v = std::mem::take(b).into_vec();
                let val = v.remove(index);
                *self = Self::from_vec(v);
                val
            }
        }
    }

    #[inline]
    pub fn retain<F>(&mut self, mut f: F)
    where
        T: Default,
        F: FnMut(&T) -> bool,
    {
        match self {
            Self::Inline { len, buf } => {
                let l = *len as usize;
                let mut write = 0usize;
                for read in 0..l {
                    if f(&buf[read]) {
                        if write != read {
                            buf.swap(write, read);
                        }
                        write += 1;
                    }
                }
                for slot in &mut buf[write..l] {
                    *slot = T::default();
                }
                *len = write as u8;
            }
            Self::Heap(b) => {
                let mut v = std::mem::take(b).into_vec();
                v.retain(f);
                *self = Self::from_vec(v);
            }
        }
    }

    #[inline]
    pub fn resize(&mut self, new_len: usize, value: T)
    where
        T: Clone + Default,
    {
        match self {
            Self::Inline { len, buf } => {
                let l = *len as usize;
                if new_len <= N {
                    if new_len > l {
                        buf[l..new_len].fill(value);
                    } else if new_len < l {
                        for slot in &mut buf[new_len..l] {
                            *slot = T::default();
                        }
                    }
                    *len = new_len as u8;
                } else {
                    let mut v = Vec::with_capacity(new_len);
                    for slot in &mut buf[..l] {
                        v.push(std::mem::take(slot));
                    }
                    v.resize(new_len, value);
                    *self = Self::Heap(v.into_boxed_slice());
                }
            }
            Self::Heap(b) => {
                let mut v = std::mem::take(b).into_vec();
                v.resize(new_len, value);
                *self = Self::from_vec(v);
            }
        }
    }

    #[inline]
    pub fn extend_from_slice(&mut self, other: &[T])
    where
        T: Clone + Default,
    {
        if other.is_empty() {
            return;
        }
        match self {
            Self::Inline { len, buf } => {
                let l = *len as usize;
                let new_len = l + other.len();
                if new_len <= N {
                    buf[l..new_len].clone_from_slice(other);
                    *len = new_len as u8;
                } else {
                    let mut v = Vec::with_capacity(new_len);
                    for slot in &mut buf[..l] {
                        v.push(std::mem::take(slot));
                    }
                    v.extend_from_slice(other);
                    *self = Self::Heap(v.into_boxed_slice());
                }
            }
            Self::Heap(b) => {
                let mut v = std::mem::take(b).into_vec();
                v.extend_from_slice(other);
                *self = Self::Heap(v.into_boxed_slice());
            }
        }
    }

    #[inline]
    pub fn truncate(&mut self, new_len: usize)
    where
        T: Default,
    {
        if new_len >= self.len() {
            return;
        }
        match self {
            Self::Inline { len, buf } => {
                let l = *len as usize;
                for slot in &mut buf[new_len..l] {
                    *slot = T::default();
                }
                *len = new_len as u8;
            }
            Self::Heap(b) => {
                let mut v = std::mem::take(b).into_vec();
                v.truncate(new_len);
                *self = Self::from_vec(v);
            }
        }
    }

    #[inline]
    pub fn to_vec(&self) -> Vec<T>
    where
        T: Clone,
    {
        self.as_slice().to_vec()
    }

    #[inline]
    pub fn concat_slices(parts: &[&[T]]) -> Self
    where
        T: Clone + Default,
    {
        const { assert!(N <= u8::MAX as usize) };
        let total: usize = parts.iter().map(|p| p.len()).sum();
        if total <= N {
            let mut buf: [T; N] = std::array::from_fn(|_| T::default());
            let mut off = 0usize;
            for p in parts {
                buf[off..off + p.len()].clone_from_slice(p);
                off += p.len();
            }
            Self::Inline {
                len: total as u8,
                buf,
            }
        } else {
            let mut v = Vec::with_capacity(total);
            for p in parts {
                v.extend_from_slice(p);
            }
            Self::Heap(v.into_boxed_slice())
        }
    }
}

impl<T: Default, const N: usize> Default for CompactSlice<T, N> {
    #[inline(always)]
    fn default() -> Self {
        Self::new()
    }
}

impl<T: Clone + Default, const N: usize> Clone for CompactSlice<T, N> {
    #[inline]
    fn clone(&self) -> Self {
        match self {
            Self::Inline { len, buf } => {
                let l = *len as usize;
                let out = std::array::from_fn(|i| {
                    if i < l {
                        buf[i].clone()
                    } else {
                        T::default()
                    }
                });
                Self::Inline { len: *len, buf: out }
            }
            Self::Heap(b) => Self::Heap(b.clone()),
        }
    }

    #[inline]
    fn clone_from(&mut self, source: &Self) {
        match (self, source) {
            (
                Self::Inline {
                    len: dst_len,
                    buf: dst_buf,
                },
                Self::Inline {
                    len: src_len,
                    buf: src_buf,
                },
            ) => {
                let old = *dst_len as usize;
                let new = *src_len as usize;
                dst_buf[..new].clone_from_slice(&src_buf[..new]);
                if old > new {
                    for slot in &mut dst_buf[new..old] {
                        *slot = T::default();
                    }
                }
                *dst_len = *src_len;
            }
            (dst, src) => {
                *dst = src.clone();
            }
        }
    }
}

impl<T: fmt::Debug, const N: usize> fmt::Debug for CompactSlice<T, N> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(self.as_slice(), f)
    }
}

impl<T, const N: usize> Deref for CompactSlice<T, N> {
    type Target = [T];

    #[inline(always)]
    fn deref(&self) -> &[T] {
        self.as_slice()
    }
}

impl<T, const N: usize> DerefMut for CompactSlice<T, N> {
    #[inline(always)]
    fn deref_mut(&mut self) -> &mut [T] {
        self.as_mut_slice()
    }
}

impl<T, const N: usize> AsRef<[T]> for CompactSlice<T, N> {
    #[inline(always)]
    fn as_ref(&self) -> &[T] {
        self.as_slice()
    }
}

impl<T, const N: usize> Borrow<[T]> for CompactSlice<T, N> {
    #[inline(always)]
    fn borrow(&self) -> &[T] {
        self.as_slice()
    }
}

impl<T: PartialEq, const N: usize, const M: usize> PartialEq<CompactSlice<T, M>>
    for CompactSlice<T, N>
{
    #[inline]
    fn eq(&self, other: &CompactSlice<T, M>) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl<T: Eq, const N: usize> Eq for CompactSlice<T, N> {}

impl<T: PartialEq, const N: usize> PartialEq<[T]> for CompactSlice<T, N> {
    #[inline]
    fn eq(&self, other: &[T]) -> bool {
        self.as_slice() == other
    }
}

impl<T: PartialEq, const N: usize> PartialEq<&[T]> for CompactSlice<T, N> {
    #[inline]
    fn eq(&self, other: &&[T]) -> bool {
        self.as_slice() == *other
    }
}

impl<T: PartialEq, const N: usize, const M: usize> PartialEq<[T; M]> for CompactSlice<T, N> {
    #[inline]
    fn eq(&self, other: &[T; M]) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl<T: PartialEq, const N: usize, const M: usize> PartialEq<&[T; M]> for CompactSlice<T, N> {
    #[inline]
    fn eq(&self, other: &&[T; M]) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl<T: PartialOrd, const N: usize> PartialOrd for CompactSlice<T, N> {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        self.as_slice().partial_cmp(other.as_slice())
    }
}

impl<T: Ord, const N: usize> Ord for CompactSlice<T, N> {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        self.as_slice().cmp(other.as_slice())
    }
}

impl<T: Hash, const N: usize> Hash for CompactSlice<T, N> {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.as_slice().hash(state);
    }
}

impl<T: Clone + Default, const N: usize> From<&[T]> for CompactSlice<T, N> {
    #[inline]
    fn from(src: &[T]) -> Self {
        Self::from_slice(src)
    }
}

impl<T: Default, const N: usize> From<Vec<T>> for CompactSlice<T, N> {
    #[inline]
    fn from(v: Vec<T>) -> Self {
        Self::from_vec(v)
    }
}

impl<T: Default, const N: usize> FromIterator<T> for CompactSlice<T, N> {
    #[inline]
    fn from_iter<I: IntoIterator<Item = T>>(iter: I) -> Self {
        const { assert!(N <= u8::MAX as usize) };
        let mut iter = iter.into_iter();
        let (low, _) = iter.size_hint();
        if low > N {
            let v: Vec<T> = iter.collect();
            Self::from_vec(v)
        } else {
            let mut buf: [T; N] = std::array::from_fn(|_| T::default());
            let mut len = 0usize;
            while let Some(item) = iter.next() {
                if len < N {
                    buf[len] = item;
                    len += 1;
                } else {
                    let mut v = Vec::with_capacity((N * 2).max(N + 1));
                    for slot in &mut buf[..N] {
                        v.push(std::mem::take(slot));
                    }
                    v.push(item);
                    v.extend(iter);
                    return Self::Heap(v.into_boxed_slice());
                }
            }
            Self::Inline {
                len: len as u8,
                buf,
            }
        }
    }
}

impl<'a, T, const N: usize> IntoIterator for &'a CompactSlice<T, N> {
    type Item = &'a T;
    type IntoIter = std::slice::Iter<'a, T>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.as_slice().iter()
    }
}

impl<'a, T, const N: usize> IntoIterator for &'a mut CompactSlice<T, N> {
    type Item = &'a mut T;
    type IntoIter = std::slice::IterMut<'a, T>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.as_mut_slice().iter_mut()
    }
}

pub enum CompactSliceIntoIter<T, const N: usize> {
    Inline {
        pos: usize,
        len: usize,
        buf: [T; N],
    },
    Heap(std::vec::IntoIter<T>),
}

impl<T: Default, const N: usize> Iterator for CompactSliceIntoIter<T, N> {
    type Item = T;

    #[inline]
    fn next(&mut self) -> Option<T> {
        match self {
            Self::Inline { pos, len, buf } => {
                if *pos < *len {
                    let val = std::mem::take(&mut buf[*pos]);
                    *pos += 1;
                    Some(val)
                } else {
                    None
                }
            }
            Self::Heap(it) => it.next(),
        }
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        match self {
            Self::Inline { pos, len, .. } => {
                let rem = len.saturating_sub(*pos);
                (rem, Some(rem))
            }
            Self::Heap(it) => it.size_hint(),
        }
    }
}

impl<T: Default, const N: usize> IntoIterator for CompactSlice<T, N> {
    type Item = T;
    type IntoIter = CompactSliceIntoIter<T, N>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        match self {
            Self::Inline { len, buf } => CompactSliceIntoIter::Inline {
                pos: 0,
                len: len as usize,
                buf,
            },
            Self::Heap(b) => CompactSliceIntoIter::Heap(b.into_vec().into_iter()),
        }
    }
}

/// Safe stack-only scratch vector for transient local buffers inside parsing and PL projection.
pub(crate) enum StackVec<T: Copy + Default, const N: usize> {
    Inline { len: usize, buf: [T; N] },
    Heap(Vec<T>),
}

impl<T: Copy + Default, const N: usize> StackVec<T, N> {
    #[inline(always)]
    pub(crate) fn new() -> Self {
        Self::Inline {
            len: 0,
            buf: [T::default(); N],
        }
    }

    #[inline]
    pub(crate) fn with_capacity(cap: usize) -> Self {
        if cap <= N {
            Self::new()
        } else {
            Self::Heap(Vec::with_capacity(cap))
        }
    }

    #[inline]
    pub(crate) fn as_slice(&self) -> &[T] {
        match self {
            Self::Inline { len, buf } => &buf[..*len],
            Self::Heap(v) => v.as_slice(),
        }
    }

    #[inline]
    pub(crate) fn as_mut_slice(&mut self) -> &mut [T] {
        match self {
            Self::Inline { len, buf } => &mut buf[..*len],
            Self::Heap(v) => v.as_mut_slice(),
        }
    }

    #[inline]
    pub(crate) fn clear(&mut self) {
        match self {
            Self::Inline { len, .. } => *len = 0,
            Self::Heap(v) => v.clear(),
        }
    }

    #[inline]
    pub(crate) fn reserve(&mut self, additional: usize) {
        match self {
            Self::Inline { len, buf } => {
                let needed = len.saturating_add(additional);
                if needed > N {
                    let mut v = Vec::with_capacity(needed.max(N * 2));
                    v.extend_from_slice(&buf[..*len]);
                    *self = Self::Heap(v);
                }
            }
            Self::Heap(v) => v.reserve(additional),
        }
    }

    #[inline]
    pub(crate) fn resize(&mut self, new_len: usize, value: T) {
        match self {
            Self::Inline { len, buf } => {
                if new_len <= N {
                    if new_len > *len {
                        buf[*len..new_len].fill(value);
                    }
                    *len = new_len;
                } else {
                    let mut v = Vec::with_capacity(new_len);
                    v.extend_from_slice(&buf[..*len]);
                    v.resize(new_len, value);
                    *self = Self::Heap(v);
                }
            }
            Self::Heap(v) => v.resize(new_len, value),
        }
    }

    #[inline(always)]
    pub(crate) fn push(&mut self, value: T) {
        match self {
            Self::Inline { len, buf } => {
                if *len < N {
                    buf[*len] = value;
                    *len += 1;
                } else {
                    let mut v = Vec::with_capacity((N * 2).max(N + 1));
                    v.extend_from_slice(&buf[..*len]);
                    v.push(value);
                    *self = Self::Heap(v);
                }
            }
            Self::Heap(v) => v.push(value),
        }
    }

    #[inline]
    pub(crate) fn dedup_by_key<F, K>(&mut self, mut key: F)
    where
        F: FnMut(&mut T) -> K,
        K: PartialEq,
    {
        match self {
            Self::Inline { len, buf } => {
                let l = *len;
                if l <= 1 {
                    return;
                }
                let mut write = 1usize;
                for read in 1..l {
                    let k_prev = key(&mut buf[write - 1]);
                    let k_cur = key(&mut buf[read]);
                    if k_prev != k_cur {
                        if write != read {
                            buf[write] = buf[read];
                        }
                        write += 1;
                    }
                }
                *len = write;
            }
            Self::Heap(v) => v.dedup_by_key(key),
        }
    }
}

impl<T: Copy + Default, const N: usize> Default for StackVec<T, N> {
    #[inline(always)]
    fn default() -> Self {
        Self::new()
    }
}

impl<T: Copy + Default, const N: usize> Deref for StackVec<T, N> {
    type Target = [T];

    #[inline(always)]
    fn deref(&self) -> &[T] {
        self.as_slice()
    }
}

impl<T: Copy + Default, const N: usize> DerefMut for StackVec<T, N> {
    #[inline(always)]
    fn deref_mut(&mut self) -> &mut [T] {
        self.as_mut_slice()
    }
}

impl<'a, T: Copy + Default, const N: usize> IntoIterator for &'a StackVec<T, N> {
    type Item = &'a T;
    type IntoIter = std::slice::Iter<'a, T>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.as_slice().iter()
    }
}

impl<T: Copy + Default + PartialEq, const N: usize> PartialEq for StackVec<T, N> {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl<T: Copy + Default + fmt::Debug, const N: usize> fmt::Debug for StackVec<T, N> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(self.as_slice(), f)
    }
}

#[macro_export]
macro_rules! compact_slice {
    () => {
        $crate::schema::CompactSlice::new()
    };
    ($elem:expr; $n:expr) => {
        $crate::schema::CompactSlice::from_elem($elem, $n)
    };
    ($($x:expr),+ $(,)?) => {
        $crate::schema::CompactSlice::from_iter([$($x),+])
    };
}

/// Safe stack-backed growable builder that spills to a `Vec<T>` only when `len > N`,
/// converting into a [`CompactSlice<T, N>`] with at most a single heap allocation.
pub(crate) enum CompactVec<T, const N: usize> {
    Inline { len: u8, buf: [T; N] },
    Heap(Vec<T>),
}

impl<T: Default, const N: usize> CompactVec<T, N> {
    #[inline(always)]
    pub(crate) fn new() -> Self {
        const { assert!(N <= u8::MAX as usize) };
        Self::Inline {
            len: 0,
            buf: std::array::from_fn(|_| T::default()),
        }
    }

    #[inline(always)]
    pub(crate) fn push(&mut self, value: T) {
        match self {
            Self::Inline { len, buf } => {
                let l = *len as usize;
                if l < N {
                    buf[l] = value;
                    *len += 1;
                } else {
                    let mut v = Vec::with_capacity((N * 2).max(N + 1));
                    for slot in &mut buf[..N] {
                        v.push(std::mem::take(slot));
                    }
                    v.push(value);
                    *self = Self::Heap(v);
                }
            }
            Self::Heap(v) => v.push(value),
        }
    }

    #[inline]
    pub(crate) fn into_compact(self) -> CompactSlice<T, N> {
        match self {
            Self::Inline { len, buf } => CompactSlice::Inline { len, buf },
            Self::Heap(v) => CompactSlice::Heap(v.into_boxed_slice()),
        }
    }
}

impl<T, const N: usize> CompactVec<T, N> {
    #[inline]
    pub(crate) fn as_slice(&self) -> &[T] {
        match self {
            Self::Inline { len, buf } => &buf[..*len as usize],
            Self::Heap(v) => v.as_slice(),
        }
    }

    #[inline]
    pub(crate) fn len(&self) -> usize {
        match self {
            Self::Inline { len, .. } => *len as usize,
            Self::Heap(v) => v.len(),
        }
    }

    #[inline]
    pub(crate) fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl<T, const N: usize> Deref for CompactVec<T, N> {
    type Target = [T];

    #[inline(always)]
    fn deref(&self) -> &[T] {
        self.as_slice()
    }
}

pub type AlleleBytes = CompactSlice<u8, 22>;

impl AlleleBytes {
    /// Fast byte-slice constructor avoiding generic `std::array::from_fn` closure overhead.
    #[inline(always)]
    pub fn from_bytes(src: &[u8]) -> Self {
        let len = src.len();
        if len <= 22 {
            let mut buf = [0u8; 22];
            buf[..len].copy_from_slice(src);
            Self::Inline {
                len: len as u8,
                buf,
            }
        } else {
            Self::Heap(src.into())
        }
    }
}

/// Bitflags for [`VariantRecord::flags`] (and Option E arena metadata).
pub const VAR_FLAG_PHASED: u8 = 1 << 0;
pub const VAR_FLAG_HAS_MIN_DP: u8 = 1 << 1;
pub const VAR_FLAG_HAS_PS: u8 = 1 << 2;

/// Combined inline byte capacity for `REF` + `ALT` inside a `64 B` [`VariantRecord`].
pub const INLINE_BASES_CAP: usize = 10;
pub const INLINE_NO_ALT: u8 = u8::MAX;

/// Heap-allocated payload for multiallelic (`>=2` ALT), oversized-array, or `REF+ALT > 10 bp` records.
#[derive(Debug, Clone, PartialEq)]
pub struct SpilledVariantPayload {
    pub ref_allele: AlleleBytes,
    pub alt_alleles: CompactSlice<AlleleBytes, 3>,
    pub ad: CompactSlice<u16, 10>,
    pub vaf: CompactSlice<f32, 5>,
    pub pl: CompactSlice<u16, 15>,
}

/// Zero-alloc `Copy` iterator over a variant's alternate alleles as `&[u8]`.
#[derive(Debug, Clone, Copy)]
pub enum AltIter<'a> {
    Empty,
    One(&'a [u8]),
    Slice(&'a [AlleleBytes]),
}

impl<'a> Iterator for AltIter<'a> {
    type Item = &'a [u8];

    #[inline(always)]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Empty => None,
            Self::One(b) => {
                let out = *b;
                *self = Self::Empty;
                Some(out)
            }
            Self::Slice(s) => {
                let (first, rest) = s.split_first()?;
                *s = rest;
                Some(first.as_slice())
            }
        }
    }

    #[inline(always)]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = self.len();
        (len, Some(len))
    }
}

impl<'a> DoubleEndedIterator for AltIter<'a> {
    #[inline(always)]
    fn next_back(&mut self) -> Option<Self::Item> {
        match self {
            Self::Empty => None,
            Self::One(b) => {
                let out = *b;
                *self = Self::Empty;
                Some(out)
            }
            Self::Slice(s) => {
                let (last, rest) = s.split_last()?;
                *s = rest;
                Some(last.as_slice())
            }
        }
    }
}

impl<'a> ExactSizeIterator for AltIter<'a> {
    #[inline(always)]
    fn len(&self) -> usize {
        match self {
            Self::Empty => 0,
            Self::One(_) => 1,
            Self::Slice(s) => s.len(),
        }
    }
}

impl<'a> PartialEq for AltIter<'a> {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.len() == other.len() && (*self).zip(*other).all(|(a, b)| a == b)
    }
}

impl<'a> Eq for AltIter<'a> {}

impl<'a> PartialOrd for AltIter<'a> {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<'a> Ord for AltIter<'a> {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        Iterator::cmp(*self, *other)
    }
}

impl<'a> Hash for AltIter<'a> {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.len().hash(state);
        for a in *self {
            a.hash(state);
        }
    }
}

/// Exact `40 B` storage union for [`VariantRecord`], packing common biallelic records
/// (`<=1` ALT, `REF.len() + ALT.len() <= 10`, `<=3` AD, `<=2` VAF, `<=6` PL) inline
/// with zero `AlleleBytes` wrappers and spilling rare records to a single heap box.
#[derive(Debug, Clone)]
pub enum VariantStorage {
    Inline {
        vaf: [f32; 2],
        pl: [u16; 6],
        ad: [u16; 3],
        bases: [u8; INLINE_BASES_CAP],
        ref_len: u8,
        alt_len: u8,
        packed_lens: u8,
    },
    Spill(Box<SpilledVariantPayload>),
}

const _: () = assert!(std::mem::size_of::<VariantStorage>() == 40);

#[inline(always)]
const fn pack_inline_lens(ad_len: usize, vaf_len: usize, pl_len: usize) -> u8 {
    ((ad_len as u8) & 0x03) | (((vaf_len as u8) & 0x03) << 2) | (((pl_len as u8) & 0x07) << 4)
}

impl VariantStorage {
    #[inline(always)]
    pub fn ref_bytes(&self) -> &[u8] {
        match self {
            Self::Inline { bases, ref_len, .. } => &bases[..*ref_len as usize],
            Self::Spill(s) => s.ref_allele.as_slice(),
        }
    }

    #[inline(always)]
    pub fn alt_count(&self) -> usize {
        match self {
            Self::Inline { alt_len, .. } => usize::from(*alt_len != INLINE_NO_ALT),
            Self::Spill(s) => s.alt_alleles.len(),
        }
    }

    #[inline(always)]
    pub fn alt_bytes(&self, idx: usize) -> &[u8] {
        match self {
            Self::Inline {
                bases,
                ref_len,
                alt_len,
                ..
            } => {
                assert!(idx == 0 && *alt_len != INLINE_NO_ALT, "alt index {idx} out of bounds");
                let r = *ref_len as usize;
                &bases[r..r + *alt_len as usize]
            }
            Self::Spill(s) => s.alt_alleles[idx].as_slice(),
        }
    }

    #[inline(always)]
    pub fn iter_alts(&self) -> AltIter<'_> {
        match self {
            Self::Inline {
                bases,
                ref_len,
                alt_len,
                ..
            } => {
                if *alt_len == INLINE_NO_ALT {
                    AltIter::Empty
                } else {
                    let r = *ref_len as usize;
                    AltIter::One(&bases[r..r + *alt_len as usize])
                }
            }
            Self::Spill(s) => AltIter::Slice(s.alt_alleles.as_slice()),
        }
    }

    #[inline(always)]
    pub fn ad(&self) -> &[u16] {
        match self {
            Self::Inline {
                ad, packed_lens, ..
            } => &ad[..(*packed_lens & 0x03) as usize],
            Self::Spill(s) => s.ad.as_slice(),
        }
    }

    #[inline(always)]
    pub fn vaf(&self) -> &[f32] {
        match self {
            Self::Inline {
                vaf, packed_lens, ..
            } => &vaf[..((*packed_lens >> 2) & 0x03) as usize],
            Self::Spill(s) => s.vaf.as_slice(),
        }
    }

    #[inline(always)]
    pub fn pl(&self) -> &[u16] {
        match self {
            Self::Inline {
                pl, packed_lens, ..
            } => &pl[..((*packed_lens >> 4) & 0x07) as usize],
            Self::Spill(s) => s.pl.as_slice(),
        }
    }

    #[inline]
    pub fn from_slices(
        ref_bytes: &[u8],
        alt_slice: &[AlleleBytes],
        ad: &[u16],
        vaf: &[f32],
        pl: &[u16],
    ) -> Self {
        let alt0_len = alt_slice.first().map_or(0, AlleleBytes::len);
        if alt_slice.len() <= 1
            && ref_bytes.len() + alt0_len <= INLINE_BASES_CAP
            && ad.len() <= 3
            && vaf.len() <= 2
            && pl.len() <= 6
        {
            let mut bases = [0u8; INLINE_BASES_CAP];
            bases[..ref_bytes.len()].copy_from_slice(ref_bytes);
            let alt_len = if let Some(a0) = alt_slice.first() {
                bases[ref_bytes.len()..ref_bytes.len() + a0.len()].copy_from_slice(a0.as_slice());
                a0.len() as u8
            } else {
                INLINE_NO_ALT
            };
            let mut ad_buf = [0u16; 3];
            ad_buf[..ad.len()].copy_from_slice(ad);
            let mut vaf_buf = [0.0f32; 2];
            vaf_buf[..vaf.len()].copy_from_slice(vaf);
            let mut pl_buf = [0u16; 6];
            pl_buf[..pl.len()].copy_from_slice(pl);
            Self::Inline {
                vaf: vaf_buf,
                pl: pl_buf,
                ad: ad_buf,
                bases,
                ref_len: ref_bytes.len() as u8,
                alt_len,
                packed_lens: pack_inline_lens(ad.len(), vaf.len(), pl.len()),
            }
        } else {
            Self::Spill(Box::new(SpilledVariantPayload {
                ref_allele: AlleleBytes::from_bytes(ref_bytes),
                alt_alleles: CompactSlice::from_slice(alt_slice),
                ad: CompactSlice::from_slice(ad),
                vaf: CompactSlice::from_slice(vaf),
                pl: CompactSlice::from_slice(pl),
            }))
        }
    }

    #[inline]
    pub fn from_parts(
        ref_allele: AlleleBytes,
        alt_alleles: CompactSlice<AlleleBytes, 1>,
        ad: CompactSlice<u16, 10>,
        vaf: CompactSlice<f32, 5>,
        pl: CompactSlice<u16, 15>,
    ) -> Self {
        let alt0_len = alt_alleles.first().map_or(0, AlleleBytes::len);
        if alt_alleles.len() <= 1
            && ref_allele.len() + alt0_len <= INLINE_BASES_CAP
            && ad.len() <= 3
            && vaf.len() <= 2
            && pl.len() <= 6
        {
            let mut bases = [0u8; INLINE_BASES_CAP];
            let rb = ref_allele.as_slice();
            bases[..rb.len()].copy_from_slice(rb);
            let alt_len = if let Some(a0) = alt_alleles.first() {
                bases[rb.len()..rb.len() + a0.len()].copy_from_slice(a0.as_slice());
                a0.len() as u8
            } else {
                INLINE_NO_ALT
            };
            let mut ad_buf = [0u16; 3];
            let ad_s = ad.as_slice();
            ad_buf[..ad_s.len()].copy_from_slice(ad_s);
            let mut vaf_buf = [0.0f32; 2];
            let vaf_s = vaf.as_slice();
            vaf_buf[..vaf_s.len()].copy_from_slice(vaf_s);
            let mut pl_buf = [0u16; 6];
            let pl_s = pl.as_slice();
            pl_buf[..pl_s.len()].copy_from_slice(pl_s);
            Self::Inline {
                vaf: vaf_buf,
                pl: pl_buf,
                ad: ad_buf,
                bases,
                ref_len: rb.len() as u8,
                alt_len,
                packed_lens: pack_inline_lens(ad_s.len(), vaf_s.len(), pl_s.len()),
            }
        } else {
            Self::Spill(Box::new(SpilledVariantPayload {
                ref_allele,
                alt_alleles: CompactSlice::from_iter(alt_alleles),
                ad,
                vaf,
                pl,
            }))
        }
    }

    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    pub fn from_biallelic_raw(
        ref_bytes: &[u8],
        alt_bytes: &[u8],
        ad: [u16; 3],
        ad_len: u8,
        vaf: [f32; 2],
        vaf_len: u8,
        pl: [u16; 6],
        pl_len: u8,
    ) -> Self {
        if ref_bytes.len() + alt_bytes.len() <= INLINE_BASES_CAP {
            let mut bases = [0u8; INLINE_BASES_CAP];
            bases[..ref_bytes.len()].copy_from_slice(ref_bytes);
            bases[ref_bytes.len()..ref_bytes.len() + alt_bytes.len()].copy_from_slice(alt_bytes);
            Self::Inline {
                vaf,
                pl,
                ad,
                bases,
                ref_len: ref_bytes.len() as u8,
                alt_len: alt_bytes.len() as u8,
                packed_lens: pack_inline_lens(ad_len as usize, vaf_len as usize, pl_len as usize),
            }
        } else {
            let mut alts = CompactSlice::<AlleleBytes, 3>::new();
            alts.push(AlleleBytes::from_bytes(alt_bytes));
            Self::Spill(Box::new(SpilledVariantPayload {
                ref_allele: AlleleBytes::from_bytes(ref_bytes),
                alt_alleles: alts,
                ad: CompactSlice::from_slice(&ad[..ad_len as usize]),
                vaf: CompactSlice::from_slice(&vaf[..vaf_len as usize]),
                pl: CompactSlice::from_slice(&pl[..pl_len as usize]),
            }))
        }
    }
}

impl PartialEq for VariantStorage {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.ref_bytes() == other.ref_bytes()
            && self.iter_alts() == other.iter_alts()
            && self.ad() == other.ad()
            && self.vaf() == other.vaf()
            && self.pl() == other.pl()
    }
}

/// Exact `64 B` (1 CPU cache line) representation of a DeepVariant variant site record.
///
/// Packs `REF`+`ALT` (up to `10` combined bytes), `AD[3]`, `VAF[2]`, `PL[6]`, and bitpacked
/// scalar `Option` flags inline, spilling rare multiallelic/long-allele records behind a single `Box`.
#[derive(Debug, Clone)]
pub struct VariantRecord {
    /// Inline biallelic or boxed spilled payload (`REF`, `ALT`, `AD`, `VAF`, `PL`).
    pub storage: VariantStorage,
    /// 1-based genomic coordinate.
    pub pos: u32,
    /// Phred-scaled variant quality (`QUAL`).
    pub qual: f32,
    /// Phase set identifier (`FORMAT/PS`) when [`VAR_FLAG_HAS_PS`] is set.
    pub ps_raw: u32,
    /// Called diploid genotype alleles (`0` = REF, `1..=m` = concrete ALT).
    pub gt: [GenotypeAllele; 2],
    /// Total read depth at site (`FORMAT/DP`).
    pub dp: u16,
    /// Minimum read depth at site (`FORMAT/MIN_DP`) when [`VAR_FLAG_HAS_MIN_DP`] is set.
    pub min_dp_raw: u16,
    /// Genotype quality (`FORMAT/GQ`).
    pub gq: u8,
    /// Filter status (`PASS`, `RefCall`, etc.).
    pub filter: FilterStatus,
    /// Bitflags (`VAR_FLAG_*`).
    pub flags: u8,
}

const _: () = assert!(std::mem::size_of::<VariantRecord>() == 64);

#[inline(always)]
const fn pack_var_flags(phased: bool, min_dp: Option<u16>, ps: Option<u32>) -> (u8, u16, u32) {
    let mut flags = 0u8;
    if phased {
        flags |= VAR_FLAG_PHASED;
    }
    let min_dp_raw = match min_dp {
        Some(v) => {
            flags |= VAR_FLAG_HAS_MIN_DP;
            v
        }
        None => 0,
    };
    let ps_raw = match ps {
        Some(v) => {
            flags |= VAR_FLAG_HAS_PS;
            v
        }
        None => 0,
    };
    (flags, min_dp_raw, ps_raw)
}

impl VariantRecord {
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn from_parts(
        pos: u32,
        qual: f32,
        filter: FilterStatus,
        ref_allele: AlleleBytes,
        alt_alleles: CompactSlice<AlleleBytes, 1>,
        ad: CompactSlice<u16, 10>,
        vaf: CompactSlice<f32, 5>,
        pl: CompactSlice<u16, 15>,
        gt: [GenotypeAllele; 2],
        phased: bool,
        gq: u8,
        dp: u16,
        min_dp: Option<u16>,
        ps: Option<u32>,
    ) -> Self {
        let (flags, min_dp_raw, ps_raw) = pack_var_flags(phased, min_dp, ps);
        Self {
            storage: VariantStorage::from_parts(ref_allele, alt_alleles, ad, vaf, pl),
            pos,
            qual,
            ps_raw,
            gt,
            dp,
            min_dp_raw,
            gq,
            filter,
            flags,
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn from_storage(
        pos: u32,
        qual: f32,
        filter: FilterStatus,
        storage: VariantStorage,
        gt: [GenotypeAllele; 2],
        phased: bool,
        gq: u8,
        dp: u16,
        min_dp: Option<u16>,
        ps: Option<u32>,
    ) -> Self {
        let (flags, min_dp_raw, ps_raw) = pack_var_flags(phased, min_dp, ps);
        Self {
            storage,
            pos,
            qual,
            ps_raw,
            gt,
            dp,
            min_dp_raw,
            gq,
            filter,
            flags,
        }
    }

    #[inline(always)]
    pub fn phased(&self) -> bool {
        (self.flags & VAR_FLAG_PHASED) != 0
    }

    #[inline(always)]
    pub fn set_phased(&mut self, v: bool) {
        if v {
            self.flags |= VAR_FLAG_PHASED;
        } else {
            self.flags &= !VAR_FLAG_PHASED;
        }
    }

    #[inline(always)]
    pub fn min_dp(&self) -> Option<u16> {
        if (self.flags & VAR_FLAG_HAS_MIN_DP) != 0 {
            Some(self.min_dp_raw)
        } else {
            None
        }
    }

    #[inline(always)]
    pub fn ps(&self) -> Option<u32> {
        if (self.flags & VAR_FLAG_HAS_PS) != 0 {
            Some(self.ps_raw)
        } else {
            None
        }
    }

    #[inline(always)]
    pub fn set_ps(&mut self, v: Option<u32>) {
        match v {
            Some(p) => {
                self.flags |= VAR_FLAG_HAS_PS;
                self.ps_raw = p;
            }
            None => {
                self.flags &= !VAR_FLAG_HAS_PS;
                self.ps_raw = 0;
            }
        }
    }

    #[inline(always)]
    pub fn ref_bytes(&self) -> &[u8] {
        self.storage.ref_bytes()
    }

    #[inline(always)]
    pub fn ref_len(&self) -> usize {
        self.storage.ref_bytes().len()
    }

    #[inline(always)]
    pub fn alt_count(&self) -> usize {
        self.storage.alt_count()
    }

    #[inline(always)]
    pub fn alt_bytes(&self, idx: usize) -> &[u8] {
        self.storage.alt_bytes(idx)
    }

    #[inline(always)]
    pub fn iter_alts(&self) -> AltIter<'_> {
        self.storage.iter_alts()
    }

    #[inline(always)]
    pub fn ad(&self) -> &[u16] {
        self.storage.ad()
    }

    #[inline(always)]
    pub fn vaf(&self) -> &[f32] {
        self.storage.vaf()
    }

    #[inline(always)]
    pub fn pl(&self) -> &[u16] {
        self.storage.pl()
    }

    /// Total number of alleles in the original gVCF record, including `REF`, concrete `ALT`s, and `<*>`.
    #[inline]
    pub fn total_gvcf_alleles(&self) -> usize {
        1 + self.alt_count() + 1
    }

    /// Inclusive 1-based end coordinate of this variant's reference span.
    #[inline]
    pub fn end_pos(&self) -> u32 {
        self.pos + (self.ref_len() as u32).saturating_sub(1)
    }

    /// Returns true if this record carries a haploid genotype (`gt[1] == GenotypeAllele::NONE`).
    #[inline]
    pub const fn is_haploid(&self) -> bool {
        self.gt[1].is_none()
    }
}

impl PartialEq for VariantRecord {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.pos == other.pos
            && self.qual == other.qual
            && self.filter == other.filter
            && self.gt == other.gt
            && self.phased() == other.phased()
            && self.gq == other.gq
            && self.dp == other.dp
            && self.min_dp() == other.min_dp()
            && self.ps() == other.ps()
            && self.storage == other.storage
    }
}

/// Fixed `52 B` `Copy` metadata header stored per variant in [`VariantArena`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArenaVariantMeta {
    pub pos: u32,
    pub qual: f32,
    pub ps_raw: u32,
    pub base_off: u32,
    pub ref_len: u32,
    /// When `num_alts == 1`: byte length of ALT 0 directly.
    /// When `num_alts >= 2`: start index into `VariantArena::multi_alt_lens` (cumulative ends relative to alt start).
    pub alt_len_or_off: u32,
    pub u16_off: u32,
    pub vaf_off: u32,
    pub gt: [GenotypeAllele; 2],
    pub dp: u16,
    pub min_dp_raw: u16,
    pub num_alts: u16,
    pub ad_len: u16,
    pub vaf_len: u16,
    pub pl_len: u16,
    pub gq: u8,
    pub filter: FilterStatus,
    pub flags: u8,
    pub _pad: u8,
}

const _: () = assert!(std::mem::size_of::<ArenaVariantMeta>() == 52);

impl ArenaVariantMeta {
    #[inline(always)]
    pub const fn phased(&self) -> bool {
        (self.flags & VAR_FLAG_PHASED) != 0
    }

    #[inline(always)]
    pub fn set_phased(&mut self, v: bool) {
        if v {
            self.flags |= VAR_FLAG_PHASED;
        } else {
            self.flags &= !VAR_FLAG_PHASED;
        }
    }

    #[inline(always)]
    pub const fn min_dp(&self) -> Option<u16> {
        if (self.flags & VAR_FLAG_HAS_MIN_DP) != 0 {
            Some(self.min_dp_raw)
        } else {
            None
        }
    }

    #[inline(always)]
    pub const fn ps(&self) -> Option<u32> {
        if (self.flags & VAR_FLAG_HAS_PS) != 0 {
            Some(self.ps_raw)
        } else {
            None
        }
    }

    #[inline(always)]
    pub fn set_ps(&mut self, v: Option<u32>) {
        match v {
            Some(p) => {
                self.flags |= VAR_FLAG_HAS_PS;
                self.ps_raw = p;
            }
            None => {
                self.flags &= !VAR_FLAG_HAS_PS;
                self.ps_raw = 0;
            }
        }
    }

    #[inline(always)]
    pub const fn ref_len(&self) -> usize {
        self.ref_len as usize
    }

    #[inline(always)]
    pub const fn alt_count(&self) -> usize {
        self.num_alts as usize
    }

    #[inline(always)]
    pub const fn total_gvcf_alleles(&self) -> usize {
        1 + (self.num_alts as usize) + 1
    }

    #[inline(always)]
    pub const fn end_pos(&self) -> u32 {
        self.pos + self.ref_len.saturating_sub(1)
    }

    #[inline(always)]
    pub const fn is_haploid(&self) -> bool {
        self.gt[1].is_none()
    }
}

/// Zero-alloc `Copy` iterator over alternate alleles inside a [`VariantArena`].
#[derive(Debug, Clone, Copy)]
pub enum ArenaAltIter<'a> {
    Empty,
    One(&'a [u8]),
    Multi {
        bases: &'a [u8],
        alt_base_start: usize,
        ends: &'a [u32],
        front: usize,
        back: usize,
    },
}

impl<'a> Iterator for ArenaAltIter<'a> {
    type Item = &'a [u8];

    #[inline(always)]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Empty => None,
            Self::One(b) => {
                let out = *b;
                *self = Self::Empty;
                Some(out)
            }
            Self::Multi {
                bases,
                alt_base_start,
                ends,
                front,
                back,
            } => {
                if *front >= *back {
                    return None;
                }
                let i = *front;
                *front += 1;
                let rel_start = if i == 0 { 0 } else { ends[i - 1] as usize };
                let rel_end = ends[i] as usize;
                Some(&bases[*alt_base_start + rel_start..*alt_base_start + rel_end])
            }
        }
    }

    #[inline(always)]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = self.len();
        (len, Some(len))
    }
}

impl<'a> DoubleEndedIterator for ArenaAltIter<'a> {
    #[inline(always)]
    fn next_back(&mut self) -> Option<Self::Item> {
        match self {
            Self::Empty => None,
            Self::One(b) => {
                let out = *b;
                *self = Self::Empty;
                Some(out)
            }
            Self::Multi {
                bases,
                alt_base_start,
                ends,
                front,
                back,
            } => {
                if *front >= *back {
                    return None;
                }
                *back -= 1;
                let i = *back;
                let rel_start = if i == 0 { 0 } else { ends[i - 1] as usize };
                let rel_end = ends[i] as usize;
                Some(&bases[*alt_base_start + rel_start..*alt_base_start + rel_end])
            }
        }
    }
}

impl<'a> ExactSizeIterator for ArenaAltIter<'a> {
    #[inline(always)]
    fn len(&self) -> usize {
        match self {
            Self::Empty => 0,
            Self::One(_) => 1,
            Self::Multi { front, back, .. } => back.saturating_sub(*front),
        }
    }
}

impl<'a> PartialEq for ArenaAltIter<'a> {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.len() == other.len() && (*self).zip(*other).all(|(a, b)| a == b)
    }
}

impl<'a> Eq for ArenaAltIter<'a> {}

impl<'a> PartialOrd for ArenaAltIter<'a> {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<'a> Ord for ArenaAltIter<'a> {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        Iterator::cmp(*self, *other)
    }
}

impl<'a> Hash for ArenaAltIter<'a> {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.len().hash(state);
        for a in *self {
            a.hash(state);
        }
    }
}

/// Zero-copy `Copy` view handle for a single variant stored in a [`VariantArena`].
#[derive(Debug, Clone, Copy)]
pub struct VariantView<'a> {
    meta: &'a ArenaVariantMeta,
    arena: &'a VariantArena,
}

impl<'a> Deref for VariantView<'a> {
    type Target = ArenaVariantMeta;

    #[inline(always)]
    fn deref(&self) -> &Self::Target {
        self.meta
    }
}

impl<'a> VariantView<'a> {
    #[inline(always)]
    pub fn ref_bytes(self) -> &'a [u8] {
        let s = self.meta.base_off as usize;
        &self.arena.bases[s..s + self.meta.ref_len as usize]
    }

    #[inline(always)]
    pub fn alt_bytes(self, idx: usize) -> &'a [u8] {
        let num = self.meta.num_alts as usize;
        assert!(idx < num, "alt index {idx} out of bounds for len {num}");
        let alt_start = self.meta.base_off as usize + self.meta.ref_len as usize;
        if num == 1 {
            &self.arena.bases[alt_start..alt_start + self.meta.alt_len_or_off as usize]
        } else {
            let off = self.meta.alt_len_or_off as usize;
            let ends = &self.arena.multi_alt_lens[off..off + num];
            let rel_s = if idx == 0 { 0 } else { ends[idx - 1] as usize };
            let rel_e = ends[idx] as usize;
            &self.arena.bases[alt_start + rel_s..alt_start + rel_e]
        }
    }

    #[inline(always)]
    pub fn iter_alts(self) -> ArenaAltIter<'a> {
        let num = self.meta.num_alts as usize;
        let alt_base_start = self.meta.base_off as usize + self.meta.ref_len as usize;
        if num == 0 {
            ArenaAltIter::Empty
        } else if num == 1 {
            ArenaAltIter::One(
                &self.arena.bases[alt_base_start..alt_base_start + self.meta.alt_len_or_off as usize],
            )
        } else {
            let off = self.meta.alt_len_or_off as usize;
            ArenaAltIter::Multi {
                bases: &self.arena.bases,
                alt_base_start,
                ends: &self.arena.multi_alt_lens[off..off + num],
                front: 0,
                back: num,
            }
        }
    }

    #[inline(always)]
    pub fn ad(self) -> &'a [u16] {
        let s = self.meta.u16_off as usize;
        &self.arena.u16_data[s..s + self.meta.ad_len as usize]
    }

    #[inline(always)]
    pub fn pl(self) -> &'a [u16] {
        let s = self.meta.u16_off as usize + self.meta.ad_len as usize;
        &self.arena.u16_data[s..s + self.meta.pl_len as usize]
    }

    #[inline(always)]
    pub fn vaf(self) -> &'a [f32] {
        let s = self.meta.vaf_off as usize;
        &self.arena.vaf_data[s..s + self.meta.vaf_len as usize]
    }
}

impl<'a, 'b> PartialEq<VariantView<'b>> for VariantView<'a> {
    #[inline]
    fn eq(&self, other: &VariantView<'b>) -> bool {
        self.meta.pos == other.meta.pos
            && self.meta.qual == other.meta.qual
            && self.meta.filter == other.meta.filter
            && self.meta.gt == other.meta.gt
            && self.meta.phased() == other.meta.phased()
            && self.meta.gq == other.meta.gq
            && self.meta.dp == other.meta.dp
            && self.meta.min_dp() == other.meta.min_dp()
            && self.meta.ps() == other.meta.ps()
            && self.ref_bytes() == other.ref_bytes()
            && self.iter_alts() == other.iter_alts()
            && self.ad() == other.ad()
            && self.vaf() == other.vaf()
            && self.pl() == other.pl()
    }
}

/// Iterator over [`VariantView<'a>`] entries in a [`VariantArena`].
pub struct VariantArenaIter<'a> {
    arena: &'a VariantArena,
    front: usize,
    back: usize,
}

impl<'a> Iterator for VariantArenaIter<'a> {
    type Item = VariantView<'a>;

    #[inline(always)]
    fn next(&mut self) -> Option<Self::Item> {
        if self.front >= self.back {
            return None;
        }
        let idx = self.front;
        self.front += 1;
        Some(VariantView {
            meta: &self.arena.records[idx],
            arena: self.arena,
        })
    }

    #[inline(always)]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = self.len();
        (len, Some(len))
    }
}

impl<'a> DoubleEndedIterator for VariantArenaIter<'a> {
    #[inline(always)]
    fn next_back(&mut self) -> Option<Self::Item> {
        if self.front >= self.back {
            return None;
        }
        self.back -= 1;
        Some(VariantView {
            meta: &self.arena.records[self.back],
            arena: self.arena,
        })
    }
}

impl<'a> ExactSizeIterator for VariantArenaIter<'a> {
    #[inline(always)]
    fn len(&self) -> usize {
        self.back.saturating_sub(self.front)
    }
}

/// Per-window flat columnar arena storing all variants for a sample window with zero
/// per-variant heap allocations and `O(1)` drop.
#[derive(Debug, Default, Clone)]
pub struct VariantArena {
    records: Vec<ArenaVariantMeta>,
    bases: Vec<u8>,
    multi_alt_lens: Vec<u32>,
    u16_data: Vec<u16>,
    vaf_data: Vec<f32>,
}

impl VariantArena {
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    #[inline(always)]
    pub fn len(&self) -> usize {
        self.records.len()
    }

    #[inline(always)]
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    #[inline]
    pub fn capacity(&self) -> usize {
        self.records.capacity()
    }

    #[inline]
    pub fn retain_headers<F>(&mut self, mut f: F)
    where
        F: FnMut(&ArenaVariantMeta) -> bool,
    {
        self.records.retain(|m| f(m));
    }

    #[inline]
    pub fn clear(&mut self) {
        self.records.clear();
        self.bases.clear();
        self.multi_alt_lens.clear();
        self.u16_data.clear();
        self.vaf_data.clear();
    }

    #[inline]
    pub fn reserve(&mut self, additional: usize) {
        self.records.reserve(additional);
        self.bases.reserve(additional.saturating_mul(4));
        self.u16_data.reserve(additional.saturating_mul(9));
        self.vaf_data.reserve(additional.saturating_mul(2));
    }

    #[inline]
    pub fn shrink_to_fit(&mut self) {
        self.records.shrink_to_fit();
        self.bases.shrink_to_fit();
        self.multi_alt_lens.shrink_to_fit();
        self.u16_data.shrink_to_fit();
        self.vaf_data.shrink_to_fit();
    }

    #[inline(always)]
    pub fn at(&self, idx: usize) -> VariantView<'_> {
        VariantView {
            meta: &self.records[idx],
            arena: self,
        }
    }

    #[inline(always)]
    pub fn get(&self, idx: usize) -> Option<VariantView<'_>> {
        self.records.get(idx).map(|meta| VariantView {
            meta,
            arena: self,
        })
    }

    #[inline]
    pub fn partition_point<P>(&self, pred: P) -> usize
    where
        P: FnMut(&ArenaVariantMeta) -> bool,
    {
        self.records.partition_point(pred)
    }

    #[inline]
    pub fn headers(&self) -> &[ArenaVariantMeta] {
        &self.records
    }

    #[inline]
    pub fn headers_mut(&mut self) -> &mut [ArenaVariantMeta] {
        &mut self.records
    }

    #[inline]
    pub fn iter(&self) -> VariantArenaIter<'_> {
        VariantArenaIter {
            arena: self,
            front: 0,
            back: self.records.len(),
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn append_meta<'a, I>(
        &mut self,
        pos: u32,
        qual: f32,
        filter: FilterStatus,
        ref_bytes: &[u8],
        alts: I,
        ad: &[u16],
        vaf: &[f32],
        pl: &[u16],
        gt: [GenotypeAllele; 2],
        phased: bool,
        gq: u8,
        dp: u16,
        min_dp: Option<u16>,
        ps: Option<u32>,
    ) -> ArenaVariantMeta
    where
        I: ExactSizeIterator<Item = &'a [u8]>,
    {
        let base_off = u32::try_from(self.bases.len()).expect("VariantArena bases overflow u32");
        self.bases.extend_from_slice(ref_bytes);
        let alt_start = self.bases.len();
        let num_alts = alts.len();
        let alt_len_or_off = if num_alts == 0 {
            0
        } else if num_alts == 1 {
            let mut it = alts;
            let a0 = it.next().unwrap();
            self.bases.extend_from_slice(a0);
            u32::try_from(a0.len()).expect("VariantArena alt len overflow u32")
        } else {
            let off = u32::try_from(self.multi_alt_lens.len())
                .expect("VariantArena multi_alt_lens overflow u32");
            for alt in alts {
                self.bases.extend_from_slice(alt);
                let rel_end = u32::try_from(self.bases.len() - alt_start)
                    .expect("VariantArena alt offset overflow u32");
                self.multi_alt_lens.push(rel_end);
            }
            off
        };
        let u16_off =
            u32::try_from(self.u16_data.len()).expect("VariantArena u16_data overflow u32");
        self.u16_data.extend_from_slice(ad);
        self.u16_data.extend_from_slice(pl);
        let vaf_off =
            u32::try_from(self.vaf_data.len()).expect("VariantArena vaf_data overflow u32");
        self.vaf_data.extend_from_slice(vaf);

        let (flags, min_dp_raw, ps_raw) = pack_var_flags(phased, min_dp, ps);
        ArenaVariantMeta {
            pos,
            qual,
            ps_raw,
            base_off,
            ref_len: u32::try_from(ref_bytes.len()).expect("VariantArena ref_len overflow u32"),
            alt_len_or_off,
            u16_off,
            vaf_off,
            gt,
            dp,
            min_dp_raw,
            num_alts: u16::try_from(num_alts).expect("VariantArena num_alts overflow u16"),
            ad_len: u16::try_from(ad.len()).expect("VariantArena ad_len overflow u16"),
            vaf_len: u16::try_from(vaf.len()).expect("VariantArena vaf_len overflow u16"),
            pl_len: u16::try_from(pl.len()).expect("VariantArena pl_len overflow u16"),
            gq,
            filter,
            flags,
            _pad: 0,
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn push_raw<'a, I>(
        &mut self,
        pos: u32,
        qual: f32,
        filter: FilterStatus,
        ref_bytes: &[u8],
        alts: I,
        ad: &[u16],
        vaf: &[f32],
        pl: &[u16],
        gt: [GenotypeAllele; 2],
        phased: bool,
        gq: u8,
        dp: u16,
        min_dp: Option<u16>,
        ps: Option<u32>,
    ) where
        I: ExactSizeIterator<Item = &'a [u8]>,
    {
        let meta = self.append_meta(
            pos, qual, filter, ref_bytes, alts, ad, vaf, pl, gt, phased, gq, dp, min_dp, ps,
        );
        self.records.push(meta);
    }

    #[inline]
    pub fn push_ref(&mut self, rec: &VariantRecord) {
        self.push_raw(
            rec.pos,
            rec.qual,
            rec.filter,
            rec.ref_bytes(),
            rec.iter_alts(),
            rec.ad(),
            rec.vaf(),
            rec.pl(),
            rec.gt,
            rec.phased(),
            rec.gq,
            rec.dp,
            rec.min_dp(),
            rec.ps(),
        );
    }

    #[inline]
    pub fn push_view(&mut self, v: VariantView<'_>) {
        let meta = *v.meta;
        let base_off = u32::try_from(self.bases.len()).expect("VariantArena bases overflow u32");
        self.bases.extend_from_slice(v.ref_bytes());
        let alt_start = self.bases.len();
        let num_alts = meta.num_alts as usize;
        let alt_len_or_off = if num_alts == 0 {
            0
        } else if num_alts == 1 {
            let a0 = v.alt_bytes(0);
            self.bases.extend_from_slice(a0);
            u32::try_from(a0.len()).expect("VariantArena alt len overflow u32")
        } else {
            let off = u32::try_from(self.multi_alt_lens.len())
                .expect("VariantArena multi_alt_lens overflow u32");
            for alt in v.iter_alts() {
                self.bases.extend_from_slice(alt);
                let rel_end = u32::try_from(self.bases.len() - alt_start)
                    .expect("VariantArena alt offset overflow u32");
                self.multi_alt_lens.push(rel_end);
            }
            off
        };
        let u16_off =
            u32::try_from(self.u16_data.len()).expect("VariantArena u16_data overflow u32");
        self.u16_data.extend_from_slice(v.ad());
        self.u16_data.extend_from_slice(v.pl());
        let vaf_off =
            u32::try_from(self.vaf_data.len()).expect("VariantArena vaf_data overflow u32");
        self.vaf_data.extend_from_slice(v.vaf());
        self.records.push(ArenaVariantMeta {
            base_off,
            alt_len_or_off,
            u16_off,
            vaf_off,
            ..meta
        });
    }

    #[inline]
    pub fn push(&mut self, rec: VariantRecord) {
        self.push_ref(&rec);
    }

    #[inline]
    pub fn insert(&mut self, idx: usize, rec: VariantRecord) {
        let meta = self.append_meta(
            rec.pos,
            rec.qual,
            rec.filter,
            rec.ref_bytes(),
            rec.iter_alts(),
            rec.ad(),
            rec.vaf(),
            rec.pl(),
            rec.gt,
            rec.phased(),
            rec.gq,
            rec.dp,
            rec.min_dp(),
            rec.ps(),
        );
        self.records.insert(idx, meta);
    }
}

impl PartialEq for VariantArena {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.len() == other.len() && self.iter().zip(other.iter()).all(|(a, b)| a == b)
    }
}

impl<'a> IntoIterator for &'a VariantArena {
    type Item = VariantView<'a>;
    type IntoIter = VariantArenaIter<'a>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<'a> IntoIterator for &'a mut VariantArena {
    type Item = &'a mut ArenaVariantMeta;
    type IntoIter = std::slice::IterMut<'a, ArenaVariantMeta>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.records.iter_mut()
    }
}

/// All DeepVariant records for a single sample within a single Micro-Window (e.g., 131,072 bp).
#[derive(Debug, Default, Clone, PartialEq)]
pub struct PackedWindowBuffer {
    pub ref_blocks: Vec<RefBlock>,
    pub variants: VariantArena,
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
    fn test_variant_record_inline_compact_slice_sizes_and_semantics() {
        assert_eq!(std::mem::size_of::<AlleleBytes>(), 24);
        assert_eq!(std::mem::size_of::<CompactSlice<u16, 10>>(), 24);
        assert_eq!(std::mem::size_of::<CompactSlice<f32, 5>>(), 24);
        assert_eq!(std::mem::size_of::<CompactSlice<AlleleBytes, 1>>(), 32);
        assert_eq!(std::mem::size_of::<VariantStorage>(), 40);
        assert_eq!(std::mem::size_of::<VariantRecord>(), 64);
        assert_eq!(std::mem::size_of::<ArenaVariantMeta>(), 52);

        use std::collections::hash_map::DefaultHasher;
        let hash_of = |a: &AlleleBytes| {
            let mut h = DefaultHasher::new();
            a.hash(&mut h);
            h.finish()
        };

        // Ensure cleared/shrunk inline buffers ignore trailing zeroed/stale slots.
        let mut a = AlleleBytes::from_slice(b"ACGTACGT");
        a.truncate(2);
        let b = AlleleBytes::from_slice(b"AC");
        assert_eq!(a, b);
        assert_eq!(hash_of(&a), hash_of(&b));

        let mut c = AlleleBytes::from_slice(b"A");
        for _ in 0..30 {
            c.push(b'G');
        }
        assert_eq!(c.len(), 31);
        assert!(matches!(c, CompactSlice::Heap(_)));
        c.truncate(4);
        assert!(matches!(c, CompactSlice::Inline { .. }));
        assert_eq!(c, b"AGGG");
    }
}
