# GLobster Optimization Plan

## Current Baseline (`main` @ `f1c0437` + `perf_report_21673318.txt`)

Benchmark cohort on ETH Euler HPC (`32` cores AMD EPYC 9654, `64 GiB` RAM, Lustre HDD, `365` cattle WGS samples, `1,958` contigs, `71,349,296` variant sites, `522,545.9 MiB` compressed input -> `cohort_test6.bcf` + `.csi`):

| Revision | Key Settings | Wall-clock | Total CPU (Util) | `ingest` | `geno+bgzf` | `write+idx` | `pread_sum` | Slurm Peak |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pre-PR `main` (`4e1367f`) | `--memtable-mb 1024` | `28m 16s` (`1696s`) | `6h 07m 37s` (`40.6%`) | — | — | — | — | `51.1 GiB` |
| **New `main` (`f1c0437`)** | Defaults + `--memtable-mb 1024` (`2 MiB / 32 rd`, `ra=2`, `pf=1`, `z=4`) | **`8m 31s` (`499.88s`, `3.39x`)** | **`3h 25m 50s` (`75.5%`)** | `488.2s` | `477.2s` | `203.2s` | `4,585s` (`261.5k` reads) | **`31.4 GiB`** |
| **New `main` (`f1c0437`)** | Defaults + `--memtable-mb 2048` | **`8m 22s` (`485.00s`, `3.50x`)** | **`3h 24m 43s` (`76.5%`)** | `467.1s` | `445.2s` | `214.6s` | `7,013s` (`261.5k` reads) | **`32.2 GiB`** |

### Updated `perf_report_21673318.txt` Findings (60s `perf` @ 99 Hz + 10s `perf stat -d`, `perf_event_paranoid=2` ⇒ `:u`)
- **User-Space CPU Breakdown (`globster-wrk` = `99.79%` of `:u` cycles, `IPC = 3.06`, `0.24%` frontend / `0.63%` backend stalls, `5.00%` L1d miss, `1.77%` branch miss)**:
  - **Stage 1 read / parse / pack (`27.28%`)**: `SampleStreamState::read_region` (`10.44%`), `RegionWindowPacker::push_ref_block` (`9.81%`), `parse_gvcf_line_after_chrom` (`4.03%`), `process_non_canonical_same_contig_line` (`0.90%`), `parse_pl_slice` (`0.85%`), `memchr::find_avx2` (`0.73%`), `parse_vaf_slice` (`0.52%`).
  - **Output BGZF deflate (`25.70%`)**: `deflate_compress_greedy` (`21.87%`), `deflate_flush_block` (`2.10%`), Huffman header/tree helpers (`1.73%`).
  - **Stage 2 unify / geno / BCF (`21.21%`)**: `push_autosomal_ref_block_fast` (`4.54%`) + `push_ref` (`2.25%`) = `6.79%`, `encode_site_slice_indexed_for_format` (`3.55%`), `genotype_single_sample_at_site` (`3.07%`), `unify_window_sites_with_carriers` (`2.75%`), `project_variant_record_pl_with_ploidy` (`1.67%`), `format_bcf_site_record` (`1.36%`), `fill_from_variant_record_with_ploidy` (`1.11%`), `update_sample_allele_aq` (`0.91%`).
  - **Input BGZF inflate + shared CRC32 (`17.85%`)**: `deflate_decompress_bmi2` (`16.35%`), shared `crc32_x86_vpclmulqdq_avx512_vl512` (`0.90%`), `build_decode_table` (`0.60%`) — ~`17%` is near the irreducible decompression floor.
  - **`libc.so.6` (`4.64%` total)**: `__memmove_avx512_unaligned_erms` (`2.51%`), `__memcmp_evex_movbe` (`1.74%`, mostly `push_or_coalesce_ref_block` 17-byte `bytemuck` slice compare), all other `libc` (`0.39%`).

### Five Plan Corrections Discovered from `perf_report_21673318.txt`
1. **`globster-wr` is NOT idle on Lustre (refutes `write_wait=0.00s`)**: Across chr4 batches 467–490 (`6.40s` wall), `sum(write_wait) = 1.65s` (**`25.8%` of wall-clock**), with `prev_writer` averaging `263.1ms` (`max 880.9ms`). Yet `globster-wr` consumes `<= 0.21%` user CPU (`<= 13ms/batch`) and identical-site batches vary 12× (`74.1ms` vs `880.9ms`): **>94% of `globster-wr` wall time is kernel/Lustre syscall blocking** (`write(2)` + synchronous 4 KiB-aligned `sync_file_range(SYNC_FILE_RANGE_WRITE)` every 32 MiB + `sync_channel(1)`), NOT CSI indexing CPU. Writer decoupling and Lustre output striping must precede any `--compression-level` reduction.
2. **~`19–22 GiB` kernel page cache (`cg - anon`) is dominated by INPUT Lustre read-ahead, NOT output `.bcf` leak**: By batch 466 (`+106.7s`, 17.5% of run, only `~13–16 GiB` `.bcf` written), `cg - anon` is **already `19.0 GiB`** (`18.9–19.4 GiB` flat across chr4, rising only ~`3 GiB` to run peak). Most of it is input-side Lustre `ll_ra` read-ahead ahead of the read cursor (~`12–17 GiB`) + behind-cursor `8 MiB` drop lag (~`1.5 GiB`) + un-evicted `.tbi`/`.csi` files (~`0.4–1.1 GiB`), with ~`3–5 GiB` from late-writeback output `.bcf` leak and kernel slabs.
3. **`844,436` minor page faults / 10s did NOT drop — low CPU cost (`~0.4–1.0%`) and NOT from `noodles-bgzf` `mmap`s**: Glibc raises `M_MMAP_THRESHOLD` up to 32 MiB after the first `munmap`, so `libdeflater::Compressor::new()` (~`655 KiB`) allocates from arena heaps (per-block `mmap` across ~140k blocks/10s would produce `14M–23M` faults/10s, and non-`memmove`/`memcmp` `libc` user CPU is only `0.39%`). The `844k` faults/10s come from `mimalloc` v3's `1000ms` delayed purge (`v3/src/options.c:140`, despite a stale `(=10)` header comment) on cross-thread batch churn (`PackedWindowBuffer`, `EncodedWindowChunk`, `unifier` vecs). Upstream `noodles-bgzf` compressor caching is demoted.
4. **Stage 1 & Stage 2 ALREADY overlap via `pf=1` (`anon` is `7.7–9.6 GiB` with 3 live batches)**: Do zero-RAM scheduling wins first (deeper writer queue, LPT EWMA sample ordering, eliminate artificial 30 Mb `300 % 11 = 3` runt stubs, adaptive `SITE_PAR_CHUNK_SIZE`, throttled `format_memory_usage()`) before bounded-window Phase 2 wavefront (with a live-window semaphore — never `pf >= 2`, which would push `anon` to `12–15 GiB`).
5. **Reprioritized Phase 3 CPU targets**: `push_ref_block` + `memcmp` (`11.55%`), Stage 1 `read_region` + parser (`14.5%`), Stage 2 `SampleColumns` + `else`-branch run-fill (`6.8–9.9%`), biallelic projection + O(1) `AQ` (`3.7%`), and `unify_window_sites_with_carriers` (`2.75%` CPU + `211ms` critical-path hotspot) outweigh `parse_pl_slice`/`parse_vaf_slice` (`1.37%`) and `format_bcf_site_record` allele-loop specialization (`1.36%` total, `<0.2%` allele loop — dropped).

### Still Open Validation Check (Euler Baseline)
- **Phase 0.2 exact regression check**: Compare a full chromosome emitted by `f1c0437` against pre-PR `main` via `bcftools view` on Euler to verify field-level equivalence alongside the exact `71,349,296` site count.

---

## Prioritized Roadmap

### PR 1: Writer Decoupling, Observability & Cache Hygiene (`src/lib.rs`, `src/writer.rs`, `src/index.rs`, `src/main.rs`)
1. **Decouple `globster-wr` & expose syscall stalls**:
   - Raise `BatchWriter::Async` `sync_channel` capacity from `1` to `8` (`+~240 MiB` RAM, absorbs ~2s Lustre OST writeback jitter without stalling workers).
   - Split `prev_writer` verbose telemetry into `idx`, `write`, and `reclaim` (`ms`) so Euler logs separate CSI indexing, `write(2)`, and `sync_file_range`/`posix_fadvise`.
2. **4 MiB-aligned dual trailing output eviction cursor + opt-in A/B flags**:
   - Align `sync_end`/`evict_end` to `4 MiB` (`!(4 MiB - 1)`), add a second non-overlapping trailing `POSIX_FADV_DONTNEED` sweep cursor at `1.5 GiB` lag (`finish_with_index` sweeps `[last_sweep_offset, EOF)`), and expose `--no-output-sync-file-range` to A/B test removing synchronous `SYNC_FILE_RANGE_WRITE` on Lustre.
3. **Zero-risk input cache hygiene + `--input-fadvise-random` A/B flag**:
   - Drop clean page cache (`POSIX_FADV_DONTNEED`) for `.tbi`/`.csi` files immediately after `LoadedIndex::load_for_vcf` (`~0.4–1.1 GiB` saved).
   - Lower `INPUT_FADVISE_DROP_INTERVAL` from `8 MiB` to `4 MiB` (`~0.75 GiB` saved).
   - Add opt-in `--input-fadvise-random` on streaming input fds for controlled Euler A/B testing (`2 MiB / ra=2` and `4 MiB / ra=1`).

### PR 2: Zero-RAM Scheduling Wins (`src/lib.rs`, `src/index.rs`, `src/writer.rs`)
1. **CPU-aware LPT sample ordering (`ingest_batch_in_memory`)**:
   - Track per-sample EWMA `ns/window`; pop low-buffer (`< 512 KiB`) samples first, then largest EWMA CPU stragglers first so `35–70ms` samples start at `t=0` (~25–30s batch-size-invariant ingest tail).
2. **Eliminate artificial 30 Mb runt batches (`split_regions_for_batch_budget`)**:
   - Coalesce contiguous same-contig `MacroRegion`s before `max_batch_windows` slicing on `all_in_memory` so `300`-window blocks do not leave `300 % 11 = 3`-window stubs (~85×/run).
3. **Adaptive `SITE_PAR_CHUNK_SIZE` + verbose procfs throttling**:
   - Compute `(1_048_576 / (num_samples * 20))` aligned down to `TILE_SITES` (`32`), clamped `[32, 256]` (`128` @ 365 samples, prevents `1,000+` sample slice bloat).
   - Throttle `format_memory_usage()` `/proc` + cgroup reads in verbose mode to at most once per second (plus final batch).

### PR 3: Top Rust CPU Optimizations (Exact BCF/VCF Equivalence)
1. **`RegionWindowPacker::push_ref_block` (`src/parser.rs`, `~4–6%` CPU)**:
   - Replace 17-byte `bytemuck::bytes_of` `memcmp` with direct field comparison (never relying on `pub reserved` bytes), split `#[inline(always)]` same-window fast path from `#[cold]` slow path, remove redundant `blocks.is_empty()`, and relax `shrink_to_fit()` thresholds to `4×` over-allocation.
2. **Stage 1 parser cleanup (`src/parser.rs`, `src/index.rs`, `~3–4.5%` CPU)**:
   - Keep `GT:GQ:MIN_DP:MED_DP:PL` first in `try_parse_canonical_ref_block_after_chrom` (matches real DeepVariant gVCFs), eliminate double `\r` check and double canonical ref-block parse on non-canonical fallback, put `GT:GQ:DP:AD:VAF:PL` first in `parse_variant_record`, unroll 1–3 digit `parse_u8_delim`/`parse_u16_delim`, and eliminate per-digit float multiplication in `parse_f32_fast`.
3. **Stage 2 `SampleColumns` & `else`-branch run-fill (`src/genotyper.rs`, `src/writer.rs`, `~3–4.5%` CPU)**:
   - Pre-size `SampleColumns` via `prepare_for_site` + direct indexing (`write_autosomal_ref_block_fast_at`, `write_ref_at`), keep `dp`/`min_dp` as `Vec<i32>` (preserving `32768..=65535` vs `i32::MIN`), keep `ps`/`phased` lazy, skip `vaf_data` zeroing on ref blocks, and extend ref-block run-fill + `var_overlap_cursor == var_cursor` skip into the `else` branch.
4. **Biallelic variant projection + O(1) `AQ` (`src/pl.rs`, `src/genotyper.rs`, `~2–2.5%` CPU)**:
   - Fast-path diploid exact-match biallelic variants and reuse `cohort_to_sample` from a single allele-matching pass for `AD`/`VAF`; add O(1) biallelic diploid fast path in `update_sample_allele_aq`.
5. **`unify_window_sites_with_carriers` (`src/unifier.rs`, `~1%` CPU + critical-path `unify_max` tail)**:
   - Reuse `thread_local!` scratch (`qualifying_bits`, `flat_records`, `radix_scratch`, `multi_base_records`), filter `multi_base_records` to true deletions (`alt.len() < ref.len()`), hoist `is_autosomal` check, and skip Loop 4 `INFO/UNCALLED` scan when no uncalled alt was seen.

---

## ETH Euler Lustre Controlled A/B Matrix (Must Run on HPC, Not Mac)

| Exp | Experiment on Euler (365-sample cohort) | Primary Metrics | Decision Gate |
| :--- | :--- | :--- | :--- |
| **E0** | Baseline `f1c0437` + mid-run (`+120s`) `fincore`/`mincore` on output `.bcf` & sample `.g.vcf.gz`/`.tbi`, `memory.stat`, `lctl get_param llite.*.max_read_ahead_per_file_mb`, `lfs getstripe`, plus chr `bcftools` equivalence check | Input vs. output page-cache GiB split, slab, output stripe count | Proves exact page-cache source & OST striping |
| **E1** | PR 1 writer bundle (`sync_channel=8`, 4 MiB-aligned dual cursor) ± `--no-output-sync-file-range` ± `lfs setstripe -c 4 -S 4M` | `write_wait`, `write`/`reclaim` ms, Slurm peak, wall | Must drive `write_wait -> 0` before touching `--compression-level` |
| **E2** | Input cache: baseline vs `--input-fadvise-random` @ `2 MiB / ra=2` vs `@ 4 MiB / ra=1` | Slurm peak (`cg - anon`), `pread_avg`, `pread_sum`, `io_wait`, wall | Keep `--input-fadvise-random` default only if peak hits `12–16 GiB` with `<2%` wall regression |
| **E3** | PR 1+2+3 build: `--compression-level 4` vs `3` vs `2` (`1` only if E1 is striped & `write_wait = 0`) | Wall-clock, CPU time, `write+idx`, final `.bcf` size | Pick best wall-vs-size knee (`z=2` saves ~7–10% CPU for ~2–5% larger BCF) |
| **E4** | Optional micro-tuning: `TILE_SITES=16` vs `32`; `MIMALLOC_PURGE_DELAY=10000` (not `1000`!) vs default | `perf stat` (`cycles:u`, `page-faults:u`), `anon` peak, wall | Keep only if net Euler wall win `>= 1.5%` without RAM regression |

### Pre-Euler Section A Additions Implemented
1. **Direct `libdeflater` BGZF I/O**: Replaced `noodles-bgzf` per-block framing/decompressor allocation on the hot path with `DirectBgzfEncoder` (`ENCODE_TLS`, formatting directly into `65,280`-byte staging buffers) in `src/writer.rs` and `FastBgzfReader` (zero-copy buffer fast path + thread-local `Decompressor`) in `src/index.rs`.
2. **Remaining parser & BCF slice micro-optimizations**: Pre-sized `chunks_exact_mut` loops for `GT`/scalar `i16`/`VAF`/`FT` in `src/writer.rs`; 4-digit `parse_u16_delim`, unrolled `parse_two_u16_comma_end`, and single-pass `parse_vaf_slice` in `src/parser.rs`.
3. **Euler telemetry & scaling safeguards**: Added writer queue occupancy (`q=k/8`) in `src/lib.rs`, and `1,000+` sample `--window-size`/`--memtable-mb` auto-sizing + proportional `est_bytes_per_sample_window` in `src/lib.rs` and `src/main.rs`.

### Deferred / Secondary Watch-Items (Post-E1–E3 Re-Measure)
1. **Bounded-window Phase 2 wavefront** (`rayon::scope` + live-window semaphore + `globster-wr` reorder buffer, never `pf >= 2`) if Euler post-PR 1–3+A CPU utilization remains `< 88%`.
2. **Phase 4 `write+index` CSI bin pre-coalescing** if `idx=...ms` telemetry shows `OnTheFlyIndexer::add_record` becomes non-trivial at high throughput.
