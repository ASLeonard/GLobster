use crate::schema::PackedWindowBuffer;
use anyhow::{Context, Result, bail};
use std::path::Path;
use surrealkv::{Durability, LSMIterator, Mode, Tree, TreeBuilder};
use tempfile::TempDir;
use tokio::runtime::Runtime;

/// 10-byte big-endian composite key: `[contig_id: u16, window_id: u32, sample_id: u32]`.
///
/// Big-endian encoding guarantees that lexicographical byte order in `SurrealKV`'s
/// Adaptive Radix Tree (`vart`) matches `(contig_id, window_id, sample_id)` tuple order.
pub type WindowSampleKey = [u8; 10];

#[inline]
pub const fn encode_window_key(contig_id: u16, window_id: u32, sample_id: u32) -> WindowSampleKey {
    let c = contig_id.to_be_bytes();
    let w = window_id.to_be_bytes();
    let s = sample_id.to_be_bytes();
    [c[0], c[1], w[0], w[1], w[2], w[3], s[0], s[1], s[2], s[3]]
}

#[inline]
pub fn decode_window_key(key: &[u8]) -> Result<(u16, u32, u32)> {
    if key.len() != 10 {
        bail!(
            "Invalid WindowSampleKey length: {} (expected 10)",
            key.len()
        );
    }
    let contig_id = u16::from_be_bytes([key[0], key[1]]);
    let window_id = u32::from_be_bytes([key[2], key[3], key[4], key[5]]);
    let sample_id = u32::from_be_bytes([key[6], key[7], key[8], key[9]]);
    Ok((contig_id, window_id, sample_id))
}

/// Region-scoped `SurrealKV` staging store for `PackedWindowBuffer` records.
///
/// Uses an Adaptive Radix Tree (`vart`) memtable and WiscKey-style value-log (`VLog`)
/// separation with `Durability::Eventual` so concurrent Rayon ingest threads can stage
/// 100 kb window buffers without compaction write amplification or per-commit `fsync` stalls.
pub struct RegionStore {
    rt: Runtime,
    tree: Tree,
    _temp_dir: Option<TempDir>,
}

impl RegionStore {
    /// Creates an ephemeral `RegionStore` backed by a temporary directory that is automatically
    /// deleted when the store is dropped (e.g., at the end of a Macro-Region).
    pub fn new_ephemeral(max_memtable_bytes: usize) -> Result<Self> {
        let temp_dir = tempfile::tempdir().context("Failed to create temp dir for SurrealKV")?;
        let mut store = Self::open(temp_dir.path(), max_memtable_bytes)?;
        store._temp_dir = Some(temp_dir);
        Ok(store)
    }

    /// Opens a `RegionStore` at the specified directory path.
    pub fn open(path: &Path, max_memtable_bytes: usize) -> Result<Self> {
        let rt = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(2)
            .enable_all()
            .build()
            .context("Failed to build Tokio runtime for SurrealKV")?;

        let tree = {
            let _guard = rt.enter();
            TreeBuilder::new()
                .with_path(path.to_path_buf())
                .with_enable_vlog(true)
                .with_vlog_value_threshold(1024)
                .with_max_memtable_size(max_memtable_bytes)
                .with_versioning(false, 0)
                .with_flush_on_close(false)
                .build()
                .map_err(|e| anyhow::anyhow!("Failed to open SurrealKV tree: {e}"))?
        };

        Ok(Self {
            rt,
            tree,
            _temp_dir: None,
        })
    }

    /// Writes all non-empty Micro-Window buffers for `sample_id` within a Macro-Region
    /// in a single batched `Eventual`-durability transaction.
    pub fn put_sample_windows(
        &self,
        contig_id: u16,
        first_window_id: u32,
        sample_id: u32,
        windows: &[PackedWindowBuffer],
    ) -> Result<()> {
        if windows.iter().all(|w| w.is_empty()) {
            return Ok(());
        }

        let mut tx = self
            .tree
            .begin_with_mode(Mode::WriteOnly)
            .map_err(|e| anyhow::anyhow!("SurrealKV begin write error: {e}"))?;
        tx.set_durability(Durability::Eventual);

        for (offset, win_buf) in windows.iter().enumerate() {
            if win_buf.is_empty() {
                continue;
            }
            let window_id = first_window_id + (offset as u32);
            let key = encode_window_key(contig_id, window_id, sample_id);
            let encoded = win_buf.encode();
            tx.set(&key, encoded)
                .map_err(|e| anyhow::anyhow!("SurrealKV set error: {e}"))?;
        }

        self.rt
            .block_on(tx.commit())
            .map_err(|e| anyhow::anyhow!("SurrealKV commit error: {e}"))?;
        Ok(())
    }

    /// Writes a sparse list of `(window_id, PackedWindowBuffer)` pairs for `sample_id`
    /// in a single batched `Eventual`-durability transaction.
    pub fn put_sparse_sample_windows(
        &self,
        contig_id: u16,
        sample_id: u32,
        windows: &[(u32, PackedWindowBuffer)],
    ) -> Result<()> {
        if windows.is_empty() {
            return Ok(());
        }

        let mut tx = self
            .tree
            .begin_with_mode(Mode::WriteOnly)
            .map_err(|e| anyhow::anyhow!("SurrealKV begin write error: {e}"))?;
        tx.set_durability(Durability::Eventual);

        for (window_id, win_buf) in windows {
            if win_buf.is_empty() {
                continue;
            }
            let key = encode_window_key(contig_id, *window_id, sample_id);
            let encoded = win_buf.encode();
            tx.set(&key, encoded)
                .map_err(|e| anyhow::anyhow!("SurrealKV set error: {e}"))?;
        }

        self.rt
            .block_on(tx.commit())
            .map_err(|e| anyhow::anyhow!("SurrealKV commit error: {e}"))?;
        Ok(())
    }

    /// Performs a single ordered prefix range scan over `[contig_id, window_id, 0..num_samples)`
    /// and returns a vector of `PackedWindowBuffer`s indexed by `sample_id` (`0..num_samples`).
    pub fn load_window(
        &self,
        contig_id: u16,
        window_id: u32,
        num_samples: usize,
    ) -> Result<Vec<PackedWindowBuffer>> {
        let start_key = encode_window_key(contig_id, window_id, 0);
        let end_key = if let Some(next_win) = window_id.checked_add(1) {
            encode_window_key(contig_id, next_win, 0)
        } else {
            encode_window_key(contig_id.saturating_add(1), 0, 0)
        };

        let tx = self
            .tree
            .begin_with_mode(Mode::ReadOnly)
            .map_err(|e| anyhow::anyhow!("SurrealKV begin read error: {e}"))?;

        let mut iter = tx
            .range(&start_key, &end_key)
            .map_err(|e| anyhow::anyhow!("SurrealKV range error: {e}"))?;

        let mut sample_buffers = vec![PackedWindowBuffer::new(); num_samples];

        let has_first = iter
            .seek_first()
            .map_err(|e| anyhow::anyhow!("SurrealKV seek_first error: {e}"))?;
        if !has_first {
            return Ok(sample_buffers);
        }

        while iter.valid() {
            let key_ref = iter.key();
            if !key_ref.is_tombstone() {
                let (c_id, w_id, s_id) = decode_window_key(key_ref.user_key())?;
                if c_id == contig_id && w_id == window_id && (s_id as usize) < num_samples {
                    let val_cow = iter
                        .value_ref()
                        .map_err(|e| anyhow::anyhow!("SurrealKV value_ref error: {e}"))?;
                    sample_buffers[s_id as usize] = PackedWindowBuffer::decode(&val_cow)?;
                }
            }
            iter.next()
                .map_err(|e| anyhow::anyhow!("SurrealKV next error: {e}"))?;
        }

        Ok(sample_buffers)
    }

    /// Deletes all keys for a `[first_window_id ..= last_window_id]` range on `contig_id`
    /// using an $O(1)$ range tombstone.
    pub fn clear_window_range(
        &self,
        contig_id: u16,
        first_window_id: u32,
        last_window_id: u32,
    ) -> Result<()> {
        let start_key = encode_window_key(contig_id, first_window_id, 0);
        let end_key = if let Some(next_win) = last_window_id.checked_add(1) {
            encode_window_key(contig_id, next_win, 0)
        } else {
            encode_window_key(contig_id.saturating_add(1), 0, 0)
        };

        let mut tx = self
            .tree
            .begin_with_mode(Mode::WriteOnly)
            .map_err(|e| anyhow::anyhow!("SurrealKV begin delete_range error: {e}"))?;
        tx.set_durability(Durability::Eventual);
        tx.delete_range(&start_key, &end_key)
            .map_err(|e| anyhow::anyhow!("SurrealKV delete_range error: {e}"))?;
        self.rt
            .block_on(tx.commit())
            .map_err(|e| anyhow::anyhow!("SurrealKV commit delete_range error: {e}"))?;
        Ok(())
    }
}

impl Drop for RegionStore {
    fn drop(&mut self) {
        let _ = self.rt.block_on(self.tree.close());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schema::{AlleleBytes, FilterStatus, GenotypeAllele, RefBlock, VariantRecord};
    use smallvec::smallvec;

    #[test]
    fn test_window_key_lexicographical_ordering() {
        let k1 = encode_window_key(0, 10, 1);
        let k2 = encode_window_key(0, 10, 2);
        let k3 = encode_window_key(0, 11, 0);
        let k4 = encode_window_key(1, 0, 0);

        assert!(k1 < k2);
        assert!(k2 < k3);
        assert!(k3 < k4);
        assert_eq!(decode_window_key(&k2).unwrap(), (0, 10, 2));
    }

    #[test]
    fn test_surrealkv_region_store_put_and_prefix_scan() {
        let store = RegionStore::new_ephemeral(16 * 1024 * 1024).unwrap();

        // Sample 0 has a RefBlock in window 0 and a Variant in window 1
        let mut s0_w0 = PackedWindowBuffer::new();
        s0_w0
            .ref_blocks
            .push(RefBlock::new(1, 100_000, 30, 60, 900, 60, 0));

        let mut s0_w1 = PackedWindowBuffer::new();
        s0_w1.variants.push(VariantRecord {
            pos: 100_500,
            qual: 55.0,
            filter: FilterStatus::Pass,
            ref_allele: AlleleBytes::from_slice(b"A"),
            alt_alleles: smallvec![AlleleBytes::from_slice(b"G")],
            gt: [GenotypeAllele::REF, GenotypeAllele::allele(1)],
            phased: false,
            gq: 55,
            dp: 28,
            min_dp: None,
            ad: smallvec![14, 14],
            vaf: smallvec![0.5],
            pl: smallvec![550, 0, 520, 580, 550, 990],
            ps: None,
        });

        store
            .put_sample_windows(0, 0, 0, &[s0_w0.clone(), s0_w1.clone()])
            .unwrap();

        // Sample 1 has a RefBlock in window 1
        let s1_w0 = PackedWindowBuffer::new();
        let mut s1_w1 = PackedWindowBuffer::new();
        s1_w1
            .ref_blocks
            .push(RefBlock::new(100_001, 200_000, 25, 45, 450, 45, 0));

        store
            .put_sample_windows(0, 0, 1, &[s1_w0, s1_w1.clone()])
            .unwrap();

        // Prefix-scan Window 1 across 2 samples
        let loaded_w1 = store.load_window(0, 1, 2).unwrap();
        assert_eq!(loaded_w1.len(), 2);
        assert_eq!(loaded_w1[0], s0_w1);
        assert_eq!(loaded_w1[1], s1_w1);

        // Clear range and verify empty
        store.clear_window_range(0, 0, 1).unwrap();
        let cleared_w1 = store.load_window(0, 1, 2).unwrap();
        assert!(cleared_w1[0].is_empty());
        assert!(cleared_w1[1].is_empty());
    }
}
