# Memory & I/O Architecture

GLobster is designed to saturate modern multi-core CPUs and parallel cluster filesystems (such as Lustre) across 1,000+ whole-genome samples while keeping memory bounded and avoiding whole-genome RocksDB staging or file-descriptor exhaustion.

---

## 1. Three-Stage Pipelined Execution

1. **Startup Index Planning (`--file-list` / `.tbi` / `.csi`):**
   - Loads every sample's Tabix/CSI index once up front, coalesces contiguous virtual-offset spans, skips contigs with zero indexed chunks across the cohort, and partitions active contigs into **Macro-Regions** (`33,554,432 bp` default) subdivided into self-contained **Micro-Windows** (`131,072 bp` default).
2. **Stage 1 — Parallel Ingest, BGZF Decode & Single-Pass Parsing:**
   - Decodes input BGZF blocks via `sirocco`, parses DeepVariant reference blocks and variants in a single-pass hot/cold SWAR parser, clamps boundary-crossing `<*>` reference blocks and spanning deletions into compact 28-byte `#[repr(C)]` `RefBlock` and 64-byte single-cache-line `VariantRecord` `PackedWindowBuffer`s, and prefetches the next batch concurrently.
3. **Stage 2 — Genotype Projection & Columnar Encoding:**
   - Unifies alleles per window, projects `<*>` `PL` vectors into the cohort allele space, runs a two-pointer forward sweep into SIMD-friendly **Struct-of-Arrays (`SampleColumns`)** storage, and compresses site slices directly into BGZF blocks with `sirocco` (`--compression-level 4` default, `0..=9`).
4. **Stage 3 — Decoupled Async Writer & On-the-Fly Indexer:**
   - Dedicated background writer thread serializes encoded chunks and builds `.tbi`/`.csi` indexes concurrently with Stage 1/2.

---

## 2. Throughput-First Sizing & Opt-In `--memory-budget`

By default, GLobster uses **throughput-first defaults** rather than silently shrinking windows or buffers for larger cohorts:

- **Micro-Window size:** stays at `131,072 bp` across cohort sizes.
- **Batch width (auto):** targets `(num_threads / 2).clamp(12, 32)` windows per batch (`16` windows = `2.10 Mb` / `2,097,152 bp` per batch on 32 cores) so Rayon workers stay well fed.
- **Streaming ring buffer:** uses `4 MiB` read blocks (`--read-buffer-kb 4096`) with `1` block of async lookahead (`--read-ahead-blocks 1`).

To constrain memory on tighter nodes or containers, pass **`--memory-budget <SIZE|auto>`** (for example `--memory-budget 48G` or `--memory-budget auto`).

### How `--memory-budget` Filters Down

1. **Budget Resolution (`<SIZE|auto>`):**
   - Accepts binary (`1024`-based) sizes such as `64G`, `32GiB`, `16384M`, or a bare GiB integer (`64`).
   - Passing `auto` reads the Linux cgroup v2 (`memory.max` / `memory.high`) or v1 limit, falling back to `/proc/meminfo` `MemTotal` (non-Linux hosts fall back to uncapped throughput-first defaults).

2. **Allocation Partitioning & Kernel Headroom:**
   - Let $B$ be the resolved budget across $N$ samples and $T$ threads. GLobster reserves roughly **~5%** of $B$ for the active ingest batch (~10% while double-buffered with prefetch) and up to **~25%** of $B$ (clamped to `64 MiB..=16 GiB`) for the streaming read ring.
   - The remaining **~65–70% headroom** accommodates loaded `.tbi`/`.csi` index metadata, Stage 2 `SampleColumns` + BGZF encoder buffers, allocator arenas, and Linux/Lustre forward kernel page-cache readahead (which counts toward cgroup RSS).

3. **Step 1 — Micro-Window Size (`--window-size`):**
   - GLobster estimates per-sample per-window memory linearly from the `131,072 bp` baseline (exact `2 B/bp` scaling, `16 KiB` floor):
     $$\text{est\_win}(w) = \max\!\left(\left\lfloor \frac{256\text{ KiB} \times w}{131{,}072} \right\rfloor,\; 16\text{ KiB}\right) = \max\!\left(2 \times w,\; 16\text{ KiB}\right)$$
   - When `--window-size` is omitted, GLobster steps down `[131_072, 65_536, 32_768, 16_384, 8_192]` bp and selects the largest $w$ such that 4 buffered windows fit within `max(B / 20, 64 MiB)`:
     $$4 \times N \times \text{est\_win}(w) \le \max\!\left(\frac{B}{20},\; 64\text{ MiB}\right)$$
     falling back to `8,192 bp` if none fit.

4. **Step 2 — Batch Cap & Width:**
   - Uncapped runs target `target_windows = clamp(T / 2, 12, 32)` windows (`target_mb`, rounded up to `64 MiB` multiples, minimum `256 MiB`).
   - With `--memory-budget B`, the batch memory cap is bounded near `B / 20` (floored to `64 MiB` multiples, min `64 MiB`) while preserving at least `2` windows in memory whenever `B / 8` permits:
     - `cap_mb = max(floor_64(B_MiB / 20), 64)`
     - `hard_cap_mb = max(B_MiB / 8, 64)`
     - `two_win_mb = ceil_64(2 * N * est_win(w))`
     - Effective batch cap: `max(max(min(target_mb, cap_mb), min(two_win_mb, hard_cap_mb)), 64)` MiB
   - The resulting batch width is `clamp(batch_cap_bytes / per_win_bytes, 1, macro_region_size / window_size)` Micro-Windows per batch.

5. **Step 3 — Streaming Read Ring (`--read-buffer-kb` & `--read-ahead-blocks`):**
   - For whole-genome streaming with cached FDs, GLobster assigns `ring_budget = clamp(B / 4, 64 MiB, 16 GiB)` and `per_sample = ring_budget / N`:
     - If `per_sample < 128 KiB`, async ring lookahead disables automatically (`read_ahead_blocks = 0`, falling back to indexed mode with `64 KiB` read buffers).
     - Otherwise, GLobster picks a stripe-aligned power-of-two read block `buf_cap = floor_pow2(clamp(per_sample / 2, 64 KiB, 4 MiB))` and lookahead depth `read_ahead_blocks = clamp(per_sample / buf_cap - 1, 1, clamp(4 MiB / buf_cap, 1, 4))`.
   - Together, `1` active `cur_buf` plus `read_ahead_blocks` queued ring blocks per sample always obey `N * (read_ahead_blocks + 1) * buf_cap <= ring_budget`. (Non-stream / `--io-mode indexed` runs always use `64 KiB` buffers and `read_ahead_blocks = 0`.)

#### Worked Examples (32 Worker Threads, Streaming Mode)

| Cohort (`N`) | `--memory-budget` | `--window-size` | Batch Cap (batch width) | Read Block × Lookahead (ring + active) |
| :--- | :--- | :--- | :--- | :--- |
| `1,087` | *(none / default)* | `131,072 bp` | `4,352 MiB` (`16` win = `2.10 Mb` / `2,097,152 bp`) | `4096 KiB × 1` (`8.49 GiB`) |
| `1,087` | `64G` | `131,072 bp` | `3,264 MiB` (`12` win = `1.57 Mb` / `1,572,864 bp`) | `4096 KiB × 1` (`8.49 GiB`) |
| `1,087` | `16G` | `65,536 bp` | `768 MiB` (`5` win = `327,680 bp` / `320 Ki-bp`) | `1024 KiB × 2` (`3.18 GiB`) |
| `4,000` | `64G` | `65,536 bp` | `3,264 MiB` (`6` win = `393,216 bp` / `384 Ki-bp`) | `2048 KiB × 1` (`15.63 GiB`) |
| `4,000` | `16G` | `16,384 bp` | `768 MiB` (`6` win = `98,304 bp` / `96 Ki-bp`) | `512 KiB × 1` (`3.91 GiB`) |
| `8,000` | `2G` | `8,192 bp` | `256 MiB` (`2` win = `16,384 bp` / `16 Ki-bp`) | `64 KiB × 0` (indexed fallback, `~0.49 GiB`) |

#### Manual Override Precedence

Any explicit tuning flag (`--window-size`, `--read-buffer-kb`, or `--read-ahead-blocks`) overrides that parameter even when `--memory-budget` is set, and downstream auto-derived stages adapt to your override (for instance, an explicit `--window-size` feeds into automatic batch-cap sizing, and an explicit `--read-buffer-kb` feeds into automatic `--read-ahead-blocks` sizing).

---

## 3. Streaming Ring Prefetcher, Wave Dispatch & Adaptive Concurrency

For whole-genome merges and all `--regions`/`-r`/`-R` queries (sorted internally into cohort VCF contig and coordinate order) with monotonically ordered input gVCFs (scoped to targeted contigs when `--regions`/`-r`/`-R` is set), `--io-mode auto` runs the asynchronous **`RingPrefetcher`** over cached file descriptors (`Read + pread`). Targeted queries resolve sorted, coalesced BGZF spans per sample from `.tbi`/`.csi` (pruning post-target parent-bin chunks via binning-index upper bounds, merging spans separated by `<= min(read-block size, 256 KiB)`, and trimming span-end reads exactly at the closing BGZF frame), drop index bin tables, and stream normal `1–4 MiB` async blocks; `--io-mode indexed` is retained and selected automatically with a stderr warning if input gVCFs have non-monotonic contig orders (or non-monotonic target contigs when `--regions`/`-r`/`-R` is set):

- **Urgency & Runway Scheduling (`RingPrefetcher`):** Reader threads prioritize slots using a 3-tier queue:
  1. Consumers actively waiting in `refill_buf` (woken individually via 64-way striped condition variables),
  2. Current-batch `urgent` slots,
  3. Lowest buffered runway `(cur_buf_remaining + ring_ready_bytes) / ewma_batch_bytes`, ensuring dense/high-depth samples do not starve behind shallow samples.
- **Non-Starving Wave Dispatch:** Computes ready streams first (ordered by pure-CPU EWMA), dispatches remaining `cur_buf`-backed streams immediately in Wave 2 so samples holding enough bytes never block behind future read-ahead blocks (`wait=0`), and parks only truly empty (`cur_buf == 0`) slots on `wait_for_any_ready` without tying up Rayon compute threads.
- **Fixed Ring Concurrency by Default & Hysteretic `AdaptiveIoController` (opt-in `--adaptive-io`):** Phase 1 ingestion runs on its own dedicated `globster-ing` Rayon pool decoupled from Phase 2 genotyping/encoding, and stream mode defaults to fixed `min(threads, samples)` ring reader threads (`--no-adaptive-io` remains accepted for backwards compatibility). Passing `--adaptive-io` enables bounded dynamic scaling up to `2 * min(threads, samples)` (capped at `samples`): whenever 3 consecutive batches stall (`io_wait >= 5%` and `wait >= 50 ms`) and stalls persist through an unbiased 4-batch baseline window (aborting back to monitoring if stalls clear), it waits 1 settle batch and evaluates throughput using `min(wall_clock_bps, littles_law_bps)`. Probes are kept only when improving `>= +8%` over both the local baseline and the session high-watermark (`best_bps`), reverting with exponential cooldown (`32 -> 64 -> 128 -> 256` batches) otherwise, and stepping down `-8` readers (back toward `min(threads, samples)`) if sustained stalls drop throughput below `70%` of `best_bps`.

---

## 4. Linux Page-Cache Hygiene & HPC / Lustre Tuning

- **Bounded Input/Output Page-Cache Eviction:** On Linux, GLobster issues trailing `posix_fadvise(POSIX_FADV_DONTNEED)` strictly behind sequential input cursors (every `clamp(block_size, 1 MiB, 4 MiB)`) and behind a bounded lagging window on the output file so multi-terabyte cohorts do not flood the cgroup page cache.
- **HPC / Lustre Binary Staging:** Under multi-terabyte I/O and heavy cgroup page-cache pressure on network or parallel filesystems (Lustre, GPFS, NFS), the kernel can evict executable `.text` pages of a binary running directly from the shared filesystem and stall worker threads on metadata/read faults. In batch scripts, copy `globster` onto node-local storage before launching (for example, `cp /path/to/globster "$TMPDIR/globster" && "$TMPDIR/globster" ...`).
- **Tuning for 1 MiB Lustre Stripes:**
  - On clusters with `1 MiB` progressive Lustre stripes, the default `4 MiB` sequential read block (`--read-buffer-kb 4096 --read-ahead-blocks 1`) captures high per-RPC bandwidth while keeping ring memory bounded (`8 MiB/sample`, `~8.5 GiB` at 1,087 samples).
  - On tighter `<= 32–48 GiB` nodes or multi-thousand sample cohorts, pass `--memory-budget <SIZE|auto>` (or `--read-buffer-kb 2048 --read-ahead-blocks 1`) to step ring allocations down automatically.
  - For dedicated future input gVCF directories on Lustre, flat single-stripe `4 MiB` (`lfs setstripe -c 1 -S 4M`) avoids splitting `4 MiB` reads across 2 OSTs past `1 GiB`; keep output directories on default progressive PFL striping so large cohort `.bcf`/`.vcf.gz` files widen across multiple OSTs automatically.

---

## 5. `.glst` Binary Store & `--pVCF` Memory/I/O

- **Single-File `ornatus` v1 Tile Layout:** `--write-store` packs samples in `--store-batch-size` groups (`256` default) per Micro-Window tile compressed with `sirocco` DEFLATE level `2` (`--store-compression-level`), embedding the master tile directory at EOF (or in `<store>.glidx` with `--store-external-index`). When `--window-size` is omitted, GLobster pins the window size to the existing `.glst` store's native tile size for `--write-store` appends and for `--store` reads unless a tighter `--memory-budget` forces a smaller window on read-only `--store`.
- **Store Ingest, Prefetch & Async Writer Pools:** Reading from `--store` runs on an isolated store ingest pool with coalesced tile reads and multi-window prefetching (prefetch depth `4` by default, scaling to `2` under `--memory-budget < 16 GiB` and `1` under `< 8 GiB`). Writing via `--write-store` uses a dedicated async background writer queue (depth `6` by default, scaling to `2` under `--memory-budget < 16 GiB`) and issues Linux `posix_fadvise(POSIX_FADV_DONTNEED)` cache eviction across large `.glst` reads and writes.
- **Bounded-Memory & Parallel `--pVCF` Updates:** Incremental `--pVCF` updates split Macro-Regions into sub-regions sized to `--memory-budget` (falling back to `--store` or `.tbi`/`.csi` lookups only on dirty windows), reuse open file handles/headers across sub-regions, and decode base pVCF records in parallel.
