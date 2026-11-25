# Memory & I/O Architecture

GLobster is designed to saturate modern multi-core CPUs and parallel cluster filesystems (such as Lustre) across 1,000+ whole-genome samples while keeping memory bounded and avoiding whole-genome RocksDB staging or file-descriptor exhaustion.

---

## 1. Three-Stage Pipelined Execution

1. **Startup Index Planning (`--file-list` / `.tbi` / `.csi`):**
   - Loads every sample's Tabix/CSI index once up front, coalesces contiguous virtual-offset spans, skips contigs with zero indexed chunks across the cohort, and partitions active contigs into **Macro-Regions** (`30 Mb` default) subdivided into self-contained **Micro-Windows** (`100 kb` default).
2. **Stage 1 — Parallel Ingest, BGZF Decode & Single-Pass Parsing:**
   - Decodes input BGZF blocks via `sirocco`, parses DeepVariant reference blocks and variants in a single-pass hot/cold SWAR parser, clamps boundary-crossing `<*>` reference blocks and spanning deletions into compact 28-byte `#[repr(C)]` `RefBlock` / `VariantRecord` `PackedWindowBuffer`s, and prefetches the next batch concurrently.
3. **Stage 2 — Genotype Projection & Columnar Encoding:**
   - Unifies alleles per window, projects `<*>` `PL` vectors into the cohort allele space, runs a two-pointer forward sweep into SIMD-friendly **Struct-of-Arrays (`SampleColumns`)** storage, and compresses site slices directly into BGZF blocks with `libdeflater` (`--compression-level 4` default).
4. **Stage 3 — Decoupled Async Writer & On-the-Fly Indexer:**
   - Dedicated background writer thread serializes encoded chunks and builds `.tbi`/`.csi` indexes concurrently with Stage 1/2.

---

## 2. Throughput-First Sizing & Opt-In `--memory-budget`

By default, GLobster uses **throughput-first defaults** rather than silently shrinking windows or buffers for larger cohorts:

- **Micro-Window size:** stays at `100,000 bp` across cohort sizes.
- **Batch width (`--memtable-mb` auto):** targets `(num_threads / 2).clamp(12, 32)` windows per batch (`16` windows = `1.6 Mb` per batch on 32 cores) so Rayon workers stay well fed.
- **Streaming ring buffer:** uses `2 MiB` read blocks (`--read-buffer-kb 2048`) with `2` blocks of async lookahead (`--read-ahead-blocks 2`).

To constrain memory on tighter nodes or containers, pass **`--memory-budget <SIZE|auto>`** (for example `--memory-budget 48G` or `--memory-budget auto`).

### How `--memory-budget` Filters Down

1. **Budget Resolution (`<SIZE|auto>`):**
   - Accepts binary (`1024`-based) sizes such as `64G`, `32GiB`, `16384M`, or a bare GiB integer (`64`).
   - Passing `auto` reads the Linux cgroup v2 (`memory.max` / `memory.high`) or v1 limit, falling back to `/proc/meminfo` `MemTotal` (non-Linux hosts fall back to uncapped throughput-first defaults).

2. **Allocation Partitioning & Kernel Headroom:**
   - Let $B$ be the resolved budget across $N$ samples and $T$ threads. GLobster reserves roughly **~5%** of $B$ for the active ingest batch (~10% while double-buffered with prefetch) and up to **~25%** of $B$ (clamped to `64 MiB..=16 GiB`) for the streaming read ring.
   - The remaining **~65–70% headroom** accommodates loaded `.tbi`/`.csi` index metadata, Stage 2 `SampleColumns` + BGZF encoder buffers, allocator arenas, and Linux/Lustre forward kernel page-cache readahead (which counts toward cgroup RSS).

3. **Step 1 — Micro-Window Size (`--window-size`):**
   - GLobster estimates per-sample per-window memory linearly from the `100,000 bp` baseline:
     $$\text{est\_win}(w) = \max\!\left(\left\lfloor \frac{256\text{ KiB} \times w}{100{,}000} \right\rfloor,\; 16\text{ KiB}\right)$$
   - When `--window-size` is omitted, GLobster steps down `[100_000, 50_000, 25_000, 12_500, 6_250]` bp and selects the largest $w$ such that 4 buffered windows fit within `max(B / 20, 64 MiB)`:
     $$4 \times N \times \text{est\_win}(w) \le \max\!\left(\frac{B}{20},\; 64\text{ MiB}\right)$$
     falling back to `6,250 bp` if none fit.

4. **Step 2 — Batch Memtable Cap (`--memtable-mb` & Batch Width):**
   - Uncapped runs target `target_windows = clamp(T / 2, 12, 32)` windows (`target_mb`, rounded up to `64 MiB` multiples, minimum `256 MiB`).
   - With `--memory-budget B`, `--memtable-mb` is capped near `B / 20` (floored to `64 MiB` multiples, min `64 MiB`) while preserving at least `2` windows in memory whenever `B / 8` permits:
     - `cap_mb = max(floor_64(B_MiB / 20), 64)`
     - `hard_cap_mb = max(B_MiB / 8, 64)`
     - `two_win_mb = ceil_64(2 * N * est_win(w))`
     - Effective memtable limit: `max(max(min(target_mb, cap_mb), min(two_win_mb, hard_cap_mb)), 64)` MiB
   - The resulting batch width is `clamp(memtable_bytes / per_win_bytes, 1, macro_region_size / window_size)` Micro-Windows per batch.

5. **Step 3 — `SurrealKV` Spill-to-Disk Fallback:**
   - If even a single Micro-Window exceeds the effective `--memtable-mb` limit (or `--memtable-mb 0` is explicitly set), GLobster prints a notice, disables background batch prefetching, and spills that Macro-Region cleanly to an ephemeral on-disk `SurrealKV` store instead of OOMing.

6. **Step 4 — Streaming Read Ring (`--read-buffer-kb` & `--read-ahead-blocks`):**
   - For whole-genome streaming with cached FDs, GLobster assigns `ring_budget = clamp(B / 4, 64 MiB, 16 GiB)` and `per_sample = ring_budget / N`:
     - If `per_sample < 128 KiB`, async ring lookahead disables automatically (`--read-buffer-kb 64 --read-ahead-blocks 0`, synchronous streaming).
     - Otherwise, GLobster picks a stripe-aligned power-of-two read block `buf_cap = floor_pow2(clamp(per_sample / 2, 64 KiB, 2 MiB))` and lookahead depth `read_ahead_blocks = clamp(per_sample / buf_cap - 1, 1, clamp(4 MiB / buf_cap, 2, 4))`.
   - Together, `1` active `cur_buf` plus `read_ahead_blocks` queued ring blocks per sample always obey `N * (read_ahead_blocks + 1) * buf_cap <= ring_budget`. (Non-stream / `--io-mode indexed` runs always use `64 KiB` buffers and `read_ahead_blocks = 0`.)

#### Worked Examples (32 Worker Threads, Streaming Mode)

| Cohort (`N`) | `--memory-budget` | `--window-size` | `--memtable-mb` (batch width) | Read Block × Lookahead (ring + active) |
| :--- | :--- | :--- | :--- | :--- |
| `1,087` | *(none / default)* | `100,000 bp` | `4,352 MiB` (`16` win = `1.6 Mb`) | `2048 KiB × 2` (`6.37 GiB`) |
| `1,087` | `64G` | `100,000 bp` | `3,264 MiB` (`12` win = `1.2 Mb`) | `2048 KiB × 2` (`6.37 GiB`) |
| `1,087` | `16G` | `50,000 bp` | `768 MiB` (`5` win = `250 kb`) | `1024 KiB × 2` (`3.18 GiB`) |
| `4,000` | `64G` | `50,000 bp` | `3,264 MiB` (`6` win = `300 kb`) | `2048 KiB × 1` (`15.63 GiB`) |
| `4,000` | `16G` | `12,500 bp` | `768 MiB` (`6` win = `75 kb`) | `512 KiB × 1` (`3.91 GiB`) |
| `8,000` | `2G` | `6,250 bp` | `256 MiB` (`2` win = `12.5 kb`) | `64 KiB × 0` (sync, `~0.49 GiB`) |

#### Manual Override Precedence

Any explicit tuning flag (`--window-size`, `--memtable-mb`, `--read-buffer-kb`, or `--read-ahead-blocks`) overrides that parameter even when `--memory-budget` is set, and downstream auto-derived stages adapt to your override (for instance, an explicit `--window-size` feeds into automatic `--memtable-mb` sizing, and an explicit `--read-buffer-kb` feeds into automatic `--read-ahead-blocks` sizing).

---

## 3. Streaming Ring Prefetcher, Wave Dispatch & Adaptive Concurrency

For whole-genome merges without out-of-order `-r` targets, `--io-mode auto` selects **monotonic zero-seek streaming** over cached file descriptors (`Read + pread`):

- **Urgency & Runway Scheduling (`RingPrefetcher`):** Reader threads prioritize slots using a 3-tier queue:
  1. Consumers actively waiting in `refill_buf` (woken individually via 64-way striped condition variables),
  2. Current-batch `urgent` slots,
  3. Lowest buffered runway `(cur_buf_remaining + ring_ready_bytes) / ewma_batch_bytes`, ensuring dense/high-depth samples do not starve behind shallow samples.
- **Non-Starving Wave Dispatch:** Computes ready streams first (ordered by pure-CPU EWMA), dispatches remaining `cur_buf`-backed streams immediately in Wave 2 so samples holding enough bytes never block behind future read-ahead blocks (`wait=0`), and parks only truly empty (`cur_buf == 0`) slots on `wait_for_any_ready` without tying up Rayon compute threads.
- **Hysteretic `AdaptiveIoController` (`--adaptive-io`):** All ingest, genotyping, and compression share the single `-t` Rayon worker pool cleanly. By default (`--adaptive-io` off), ring stream mode spawns strictly `min(threads, samples)` ring reader threads with no extra adaptive threads. Passing `--adaptive-io` opts into dynamic concurrency scaling: it starts at `min(threads, samples)` spawned readers and lazily spawns `+8` readers on demand (up to `samples`) whenever 3 consecutive batches stall (`io_wait >= 5%` and `wait >= 50 ms`) and stalls persist through an unbiased 4-batch baseline window (aborting back to monitoring if stalls clear), waits 1 settle batch, keeps the step if Little's Law throughput over 4 live epoch-tagged `RingReaderStats` batches improves `>= +8%`, or reverts with exponential cooldown backoff (`32 -> 64 -> 128 -> 256` batches) once storage bandwidth saturates.

---

## 4. Linux Page-Cache Hygiene & HPC / Lustre Tuning

- **Bounded Input/Output Page-Cache Eviction:** On Linux, GLobster issues trailing `posix_fadvise(POSIX_FADV_DONTNEED)` strictly behind sequential input cursors (every `clamp(block_size, 1 MiB, 4 MiB)`) and behind a bounded lagging window on the output file so multi-terabyte cohorts do not flood the cgroup page cache.
- **Parallel-FS Binary `.text` Protection (`memfd` Re-exec):** When launched on Linux from a parallel/network filesystem (Lustre, NFS, GPFS, etc.), GLobster automatically clones its own binary into an anonymous `memfd` and re-execs so `.text` pages are never evicted or stalled against cluster metadata traffic.
- **Tuning for 1 MiB Lustre Stripes:**
  - On clusters where Lustre gives similar per-RPC latency for `4 MiB` vs `2 MiB` reads (e.g. Euler's `1 MiB` progressive stripes), `--read-buffer-kb 4096` can substantially boost I/O bandwidth per reader.
  - On tight `64 GiB` compute nodes across 1,000+ samples, `--read-buffer-kb 4096 --read-ahead-blocks 1` keeps the `4 MiB` read size while cutting ring memory by ~`4 MiB/sample` (~`4.3 GiB` saved at 1,087 samples).
  - For dedicated future input gVCF directories on Lustre, flat single-stripe `4 MiB` (`lfs setstripe -c 1 -S 4M`) avoids splitting `4 MiB` reads across 2 OSTs past `1 GiB`; keep output directories on default progressive PFL striping so large cohort `.bcf`/`.vcf.gz` files widen across multiple OSTs automatically.
