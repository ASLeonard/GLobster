# Changelog

All notable changes to **GLobster** will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Provenance & Clean-Room Statement

`GLobster` is an original, **from-scratch** Rust implementation. No source code is copied, translated, or derived from existing gVCF merging tools (such as GLnexus, GATK GenomicsDBImport/CombineGVCFs, or `bcftools`). Domain conventions—such as VCF v4.5 / BCF v2.2 colexicographical `PL` indexing (`k(k+1)/2 + j`), symbolic `<*>` reference-confidence alleles, BGZF/Tabix/CSI indexing formats, and DeepVariant's `FORMAT` tag layout—follow their respective public specifications, while comparisons against tools like GLnexus are used strictly as external black-box benchmarks and behavioral reference points.

---

## [Unreleased]

---

## [0.10.0] - 2027-01-02

### Added
- **In-Memory `--fasta` Left-Alignment & Pure `.glst` Stores (`src/norm.rs`, `src/lib.rs`, `src/pl.rs`, `src/pvcf.rs`, `src/main.rs`, `tests/fasta_norm.rs`)**:
  - Added `--fasta <FILE>` (supporting indexed `.fa`/`.fasta` + `.fai` and BGZF `.fa.gz` + `.fai` + `.gzi`, scoped to `-r`/`-R` target contigs) across direct gVCF merges and `--store` re-merging/appending to perform Tan et al. (2015) / `bcftools norm -f` left-alignment and parsimony trimming in memory before site clustering while keeping `.glst` (`--write-store`) archives strictly raw and pure.
  - Prunes uncalled candidate `ALT` alleles (and degenerate `ALT == REF` alleles) that block multiallelic tandem-repeat left-alignment with exact `AD`/`VAF`/`PL` submatrix remapping (preserving saturated `PL = 65535`), splits divergent compound-het `1/2` records with non-overlapping sibling `ALT` `AD[0]` folding and `PL` min-marginalization, composes disjoint cis-phased / haploid / homozygous same-position collisions, bridges vacated `RefBlock` intervals, pads partial-contig `-r`/`-R` 3' ingest spans, migrates shifted records across Micro-Window and batch seams, stamps `##GLobster_fasta_norm=true`, and rejects `--pVCF` combined with `--fasta` or `##GLobster_fasta_norm=true` base pVCFs.
- **Whole-Contig `-r` / `-R` Support for `--write-store` (`src/store.rs`, `src/index.rs`, `src/lib.rs`, `src/pvcf.rs`)**:
  - Enabled creating and appending per-chromosome / whole-contig `.glst` stores directly from whole-genome gVCFs via `--write-store` with whole-contig `-r`/`-R` filters (rejecting partial-contig sub-ranges, validating positive contig lengths and incoming headers on append, and checking per-contig store backing in `--pVCF` mode).
- **Non-gVCF Input Guard, `--allow-vcf` Override & Zero-`RefBlock` Warnings (`src/parser.rs`, `src/lib.rs`, `src/main.rs`)**:
  - Added default validation rejecting regular VCF records missing `<*>` / `<NON_REF>` symbolic alleles (with opt-in `--allow-vcf` override) and added end-of-run `stderr` warnings (`InputCoverageWarnings`) when any ingested sample contains variant records with zero `<*>` / `<NON_REF>` reference blocks.
- **Downstream Usage Guidance (`docs/usage.md`)**:
  - Documented `bcftools norm -m -any` `VCFv4.5` `FORMAT/LAA` splitting caveats, FASTA-free `bcftools norm -d exact` duplicate-key merging caveats, and `.bcf` vs `.vcf.gz` compression/size trade-offs.

### Changed
- **Streaming Ring I/O for `--regions` / `-r` / `-R` (`src/index.rs`, `src/lib.rs`, `docs/cli-reference.md`, `docs/memory-and-io.md`)**:
  - Internally sorts all `-r`/`-R` target regions into cohort VCF contig/coordinate order and streams monotonic gVCFs (scoped to targeted contigs) through `RingPrefetcher` instead of falling back to random-access `indexed` reads, pruning post-target parent-bin chunks via binning-index upper bounds, capping span coalescing gaps at `min(read_block, 256 KiB)`, syncing coalesced span `end_offset` with `end_vpos`, and warning on non-monotonic inputs.
- **Safe 64-Byte `VariantRecord`, `CompactSlice` & System Allocator (`src/schema.rs`, `src/parser.rs`, `src/pvcf.rs`, `Cargo.toml`)**:
  - Replaced `smallvec` with a safe single-cache-line 64-byte `VariantRecord` (`VariantStorage` inline vs spilled payload) and `CompactSlice`/`CompactVec`/`StackVec`, dropped `mimalloc` in favor of the system allocator, and trimmed `bytemuck`'s `derive` feature.
- **Binary-Aligned `131,072` / `33,554,432 bp` Window Defaults & Cache Alignment (`src/lib.rs`, `src/store.rs`, `src/export.rs`, `src/main.rs`, `docs/`)**:
  - Switched default `--window-size` from `100,000` to `131,072 bp` ($2^{17}$, exact `2 B/bp` `--memory-budget` scaling along `[131_072, 65_536, 32_768, 16_384, 8_192]`) and `--macro-region-size` from `50,000,000` to `33,554,432 bp` ($2^{25}$, 256 windows), tightened ingest/query batch cache alignment, and auto-pinned `--store` reads to the store's native tile size unless a tighter `--memory-budget` forces a smaller window.
- **Thread-Local `.glst` `sirocco` Codec Reuse & Native VCF v4.5 Header Parsing (`src/store.rs`, `src/writer.rs`, `src/pvcf.rs`, `tests/`)**:
  - Reused thread-local `sirocco` DEFLATE encoders (with zero-allocation `Encoder::with_tables` level switching) and decoders across `.glst` store tile reads/writes, and removed custom VCF v4.5 `Number=LA/LR/LG` header-sanitization shims in favor of native `noodles 0.122.0` parsing (with BCF v2.2 format-version validation).
- **Rust `1.101` MSRV & Dependencies (`Cargo.toml`, `Cargo.lock`, `.github/workflows/ci.yml`, `docs/installation.md`, `src/`)**:
  - Raised `rust-version` MSRV to `1.101` (`trim-paths = "object"` in `[profile.release]`), adopted `<[u8]>::split_once`/`strip_suffix` idioms and `#[optimize(size)]` on rare cold fallbacks, consolidated `<*>` `PL` proxy padding (`pl::pad_non_ref_pl`), `index::pread_exact`, `index::read_exact_or_eof`, and `posix_fadvise(DONTNEED)` helpers, and updated `noodles` (`0.121.0` → `0.122.0`, dropping `noodles-bgzf`'s transitive `rayon` dependency), `sirocco` (`0.4.2` → `0.4.3`, accelerating whole-genome gVCF merging by ~10–14% and `.glst` store operations by ~5–6%), `anyhow` (`1.0.106`), `ryu` (`1.0.24`), and `libc` (`0.2.192`).

### Fixed
- **CSI Index Depth Sizing for Contigs `> 512 MiB` (`src/writer.rs`)**:
  - Sized on-the-fly CSI `(min_shift, depth)` from contig lengths (`(14, 5)` when all contigs have known length `<= 2^29`, stepping to `(14, 6)` covering up to $2^{32}$ bp when any contig exceeds `512 MiB` or omits `length`), fixing `EndExceedsMaxPosition` errors past $2^{29}$ bp across `.bcf`, `.vcf.gz --csi`, and `--write-gvcfs`.

---

## [0.9.0] - 2026-12-17

### Added
- **Single-File `.glst` (`ornatus` v1) Lossless Binary gVCF Store (`src/store.rs`, `src/lib.rs`, `src/pvcf.rs`, `src/main.rs`)**:
  - Added `--write-store` and `--store` (alongside `--store-batch-size` default `256`, `--store-compression-level` default `2`, `--store-no-raw-headers`, and `--store-external-index` `.glidx` sidecar) to archive parsed `<*>` reference blocks, variants, caller provenance, and raw headers in a single-file tile store.
  - Supports re-merging/subsetting from `--store` without raw `.g.vcf.gz` files, in-place or cloned appending (`--store ... --write-store ...`) with automatic `--window-size` tile pinning, isolated store ingest pool with coalesced/prefetched tile reads, async background `.glst` writer, Linux `posix_fadvise(DONTNEED)` reclaim, and store-backed exact sparse `--pVCF` updates.
- **Per-Sample `.g.vcf.gz` Export from `.glst` (`src/export.rs`, `src/store.rs`, `src/main.rs`)**:
  - Added `--write-gvcfs` (`--write-gVCFs`), optional indexed `--fasta` (falling back to `REF=N` when omitted), `--samples`, and `--samples-file` to reconstruct per-sample `.g.vcf.gz` + `.tbi`/`.csi` files via selective sample tile decoding and tile-boundary `RefBlock` stitching.
- **Opt-In VCF v4.5 Local Alleles & Wide Allele Indices (`src/genotyper.rs`, `src/writer.rs`, `src/pvcf.rs`, `src/schema.rs`)**:
  - Added `--local-alleles` to emit VCF v4.5 `FORMAT/LAA`, `LAD`, `LVAF`, and `LPL` with $O(1)$ `RefBlock`/spanning-deletion handling and dense ↔ local cross-mode `--pVCF` support.
  - Widened `GenotypeAllele` to `u16` (supporting up to 65,533 cohort `ALT` alleles), upgraded BCF `FORMAT/GT` to `Int16` above 62 ALTs, and encoded BCF `FORMAT/LAA` as `Int32` above 32,767 ALTs without sentinel collision.
- **Docker Release Image & CI/GHCR Workflows (`Dockerfile`, `.github/workflows/release.yml`, `.github/workflows/ci.yml`)**:
  - Added multi-stage `linux/amd64` `Dockerfile` (with `BUILD_PORTABLE=1` build arg), automated GHCR container publishing on `v*` tags, Node 24 CI actions, and a main-branch Docker smoke test.
- **Downstream QC Docs, Benchmarks & Parity/Fuzz Test Suites (`docs/benchmarks.md`, `docs/usage.md`, `tests/parity_matrix.rs`, `tests/export_gvcf.rs`)**:
  - Added `bcftools 1.24+` and Hail `0.2.x` recipes (including `VCFv4.5` header patching), `N=2,507` 1000 Genomes `chr20` benchmarks vs GLnexus `v1.2.7`, cross-mode parity matrix (including `--write-gvcfs` export-then-remerge round-trips), and a randomized `.glst` store fuzz suite.
- **Micro-Window Boundary Summary Warnings (`src/lib.rs`)**:
  - Added `WindowBoundaryWarnings` and `MergeStats::boundary_warnings` across fresh, `--store`, and `--pVCF` merges, printing end-of-run `stderr` summary warnings for `-r`/`-R` omitted upstream spanning variants (`left_omitted_sites`) and for right-clamped sites (`right_clamped_sites`, emitted on `stderr` under `-r`/`-R` or `--verbose`).

### Changed
- **Default VCF v4.2 Output (`src/writer.rs`, `src/main.rs`)**:
  - Emits `##fileformat=VCFv4.2` with dense `AD`/`VAF`/`PL` by default for broad downstream tool compatibility; `##fileformat=VCFv4.5` is opt-in via `--local-alleles`.
- **Dedicated Ingest Pool & Fixed Default Ring Concurrency (`src/lib.rs`, `src/main.rs`)**:
  - Decoupled Phase 1 batch ingestion onto a dedicated `globster-ing` Rayon pool and switched streaming mode back to fixed `min(threads, samples)` ring readers by default with opt-in `--adaptive-io` (eliminating the adaptive I/O ratchet; `--no-adaptive-io` retained for compatibility).
- **Bounded-Memory & Parallel `--pVCF` Updates (`src/pvcf.rs`, `src/lib.rs`, `src/index.rs`)**:
  - Bounded memory per sub-region in `--pVCF` mode, reused open file handles and headers across sub-regions, and parallelized base pVCF record parsing.
- **Aggregate Cohort Provenance Headers (`src/writer.rs`, `src/pvcf.rs`)**:
  - Dropped `--sample-headers` in favor of compact aggregate `##GLobster_input_profile` summary headers on heterogeneous cohorts (with misaligned partial pVCF reconciliation).
- **Per-ALT `INFO/HWE` & `INFO/ExcHet`, and Homopolymer Filter Default (`src/genotyper.rs`, `src/writer.rs`, `src/main.rs`)**:
  - Updated `INFO/HWE` and `INFO/ExcHet` to `Number=A` per-ALT emission matching `bcftools +fill-tags`; defaulted `--max-homopolymer-alleles` to `0` (disabled) and excluded `INFO/UNCALLED` from homopolymer allele counting.
- **Dependencies (`Cargo.toml`, `Cargo.lock`, `docs/installation.md`)**:
  - Updated `noodles` (`0.120.0` → `0.121.0`), `sirocco` (`0.4.1` → `0.4.2`), `memchr` (`2.8.3` → `2.8.4`), and transitive lockfile dependencies (`zlib-rs 0.6.10`, `serde 1.0.230`, `indexmap 2.15.0`, `getrandom 0.4.4`, `borsh 1.9.0`, `cc 1.14.0`, etc.); updated documented Rust MSRV in `docs/installation.md` to `rustc >= 1.91`.

### Fixed
- **Target Region (`-r`/`-R`) Spanning Coverage (`src/index.rs`, `src/pvcf.rs`, `src/store.rs`)**:
  - Expanded `-r`/`-R` target fetches to full overlapped Micro-Windows across direct gVCF, `--pVCF`, and `--store` modes so multi-base deletions inside overlapped windows preserve reference coverage.
- **Spanning Deletions & Phasing (`src/genotyper.rs`, `src/pl.rs`, `src/pvcf.rs`)**:
  - Converted hemizygous `1/1` calls under `0/1` upstream deletions to `1/*`; masked deletion-overlapped samples without a local called variant under `--no-spanning-deletions` (`./.` / `.` with `RNC` `--`/`-`); projected multiallelic upstream spanning deletions across `AD`, `VAF`, and `PL`; prevented `*` corruption and preserved phased spanning-deletion `PS` in `--pVCF` even when the upstream deletion is unphased; scoped multi-base missing calls in `--pVCF` so they do not poison overlapping `0/0` sites.
- **Sex-Aware Ploidy & Haploid `PL` (`src/ploidy.rs`, `src/pl.rs`, `src/pvcf.rs`)**:
  - Added support for DeepVariant sex-aware homozygous diploid records (`0/0`/`1/1`/`./.`) in configured haploid regions, RefBlock `PL` coercion, per-site PAR checks, zero-ploidy `.` preservation on bridged deletions, and haploid local-to-dense `PL` conversion.

---

## [0.8.0] - 2026-11-26

### Added
- **Unified `sirocco` BGZF Input & Output (`src/index.rs`, `src/writer.rs`)**:
  - Replaced `libdeflater` (`libdeflate-sys`) and `noodles-bgzf` input/output paths with pure-Rust `sirocco` (`0.4.1`) DEFLATE compression/decompression and `crc32fast`, eliminating C compression build dependencies.
- **`x86-64-v3` Default `x86_64` Build & Lustre Staging Docs (`.cargo/config.toml`, `docs/installation.md`, `docs/memory-and-io.md`)**:
  - Replaced `build-zen4` / `[profile.zen4]` with default `x86-64-v3` (AVX2/BMI2/FMA) `rustflags` for `x86_64` targets in `.cargo/config.toml` plus a `cargo build-portable` fallback alias for pre-AVX2 CPUs, documented `target-cpu=native` local builds, and documented node-local `$TMPDIR`/`/tmp` binary staging for Lustre/GPFS/NFS jobs.

### Changed
- **Default `4096 KiB × 1` Streaming Ring Buffer (`src/lib.rs`, `src/main.rs`)**:
  - Updated default streaming ring parameters from `2048 KiB × 2` (`6 MiB/sample`) to `4096 KiB × 1` (`8 MiB/sample`) and raised the budgeted `buf_cap` ceiling to `4096 KiB`, reducing Lustre/storage RPC counts and pread latency while keeping per-sample ring memory bounded.
- **Throttled `-v` Batch & Region Logging (`src/lib.rs`)**:
  - Added `VerboseLogGate` so large `-v` runs (`> 20` batches/regions) log progress at the first/last items, 5% milestones, and `>= 10 s` intervals instead of emitting thousands of lines.
- **Adaptive Streaming I/O Enabled by Default (`src/lib.rs`, `src/main.rs`)**:
  - Enabled `AdaptiveIoController` (`adaptive_io: true`) by default and replaced `--adaptive-io` with the `--no-adaptive-io` opt-out flag.
- **Streamlined Execution & Compaction (`-16.4%` Prod LOC, `-58.5%` Cargo Packages)**:
  - Removed the unused `SurrealKV` + `tokio` disk-spill fallback (`src/store.rs`, `--memtable-mb`), keeping `--memory-budget <SIZE|auto>` window/batch/ring scaling; moved `--pVCF` dirty-window staging in-memory.
  - Removed Linux `memfd` auto-reexec, plain-text `.vcf` output (`.vcf.gz --compression-level 0` or `.bcf` recommended), synchronous writer/non-prefetch fallbacks (`--no-async-writer`, `--prefetch-batches`), and `--bgzf-decoder`; updated `--compression-level` range to `0..=9`.
  - Deduplicated and pruned dead paths across `ploidy.rs`, `pl.rs`, `unifier.rs`, `parser.rs`, `genotyper.rs`, `index.rs`, `writer.rs`, `pvcf.rs`, and `schema.rs`, and moved `tempfile` to `[dev-dependencies]`.

---

## [0.7.0] - 2026-11-24

### Added
- **Incremental `N+M` Cohort Updates (`--pVCF` / `--pvcf`)**:
  - Added `--pVCF` support for exact sparse updates (querying existing sample gVCFs only at novel sites/alleles) and fast pVCF-only updates for rapid cohort expansion.
- **High-Throughput Streaming I/O, BGZF Acceleration & Opt-In Adaptive Concurrency**:
  - Added streaming macro-region ingestion with runway/urgency-scheduled async `RingPrefetcher`, non-starving wave dispatch, shared `-t` Rayon execution pool, and opt-in hysteretic `AdaptiveIoController` concurrency scaling (`--adaptive-io` with lazy reader thread spawning, alongside `--read-buffer-kb` and `--read-ahead-blocks`).
  - Added `sirocco` BGZF input decompression by default, decoupled async writer with direct `libdeflater` BGZF compression (`--compression-level`), Linux trailing `posix_fadvise(DONTNEED)` cache eviction, and Linux `memfd` auto-reexec on parallel/network filesystems.
  - Added throughput-first default sizing paired with opt-in `--memory-budget <SIZE|auto>`.
- **Per-Sample Masking, `FORMAT/RNC`, Rich `INFO`, Variant `ID` Modes & Caller Provenance**:
  - Added `--min-sample-dp` / `--min-sample-gq` genotype masking, conditional `FORMAT/RNC` no-call reason codes (`--rnc`), opt-in population `INFO` annotations (`--info`: `MAF`, `F_MISSING`, `AC_Hom`, `AC_Het`, `AC_Hemi`, `HWE`, `ExcHet`, `AB`, `PASS_AC`, `HP`), configurable `--id-mode` (`allele`, `none`, `hash`, `sequential`), and `##GLobster_*` / deduplicated `##DeepVariant_*` provenance headers (preserved across `--pVCF`).
- **Documentation & CI**:
  - Added modular guides under `docs/` (`installation.md`, `usage.md`, `cli-reference.md`, `memory-and-io.md`), a streamlined CLI surface, and GitHub Actions CI with synthetic CLI smoke/integration tests (`tests/cli_synthetic.rs`).
- **Branding**:
  - Added vector project logo and icon (`assets/globster-logo.svg`, `assets/globster-icon.svg`).

### Changed
- **Explicit-Only Ploidy & Strict Upstream Validation (`src/ploidy.rs`, `src/lib.rs`, `src/main.rs`)**:
  - Removed all built-in genome build presets (`--genome-build`, `GenomeBuild`), automatic contig-length/prefix PAR inference (`resolve_with_contigs`), and default `chrM`/`MT` haploid assumptions; `GLobster` now preserves native gVCF ploidy unless `--sex-map`, `--par-bed`, or `--haploid-contigs` is explicitly supplied.
  - Added strict validation rejecting diploid upstream gVCF records in configured haploid regions (`--haploid-contigs` or male non-PAR `X`/`Y` when `--sex-map` is used) so non-sex-aware calls are never silently coerced to missing `.`.
- **Single-Pass Parser, VCF v4.5 / BCF v2.2 Output & SoA Columnar Sample Storage (`src/parser.rs`, `src/genotyper.rs`, `src/writer.rs`)**:
  - Refactored gVCF parsing into a single-pass hot/cold SWAR parser.
  - Upgraded population output to `##fileformat=VCFv4.5` (with BCF v2.2 §6.3.3.9 explicit first-allele `GT` phasing bits for phased diploid and called haploid calls).
  - Refactored `MergedSiteRecord::samples` from AoS (`Vec<SampleGenotypeCall>`) to SIMD-friendly columnar Struct-of-Arrays (`SampleColumns`), enabling branchless SIMD width reductions, zero-copy `Int16`/`Int32` BCF emission, SIMD `Int16 -> Int8` narrowing, a `0/0` `RefBlock` VCF formatting fast path, and an `INFO/AQ` short-circuit when `PL[0] == 0`.

---

## [0.2.0] - 2026-11-16

### Added
- **Architecture & Design Specification (`PLAN.md`) & Documentation (`README.md`)**:
  - Defined the 5-pillar architecture for bounded-memory, high-core-count DeepVariant gVCF merging across 1,000+ whole-genome samples, and added `README.md` with installation, usage, CLI options, and output specification.
- **Compact Binary Schema (`src/schema.rs`)**:
  - 28-byte `#[repr(C)]` `Pod`/`Zeroable` `RefBlock` struct for zero-allocation reference-confidence interval storage (`DP`, `MIN_DP`, `PL[0..=2]`, `GQ`, `PS`, `FilterStatus`, flags) and window boundary clamping.
  - Stack-inlined (`SmallVec`) `VariantRecord` and compact binary `PackedWindowBuffer` encoder/decoder supporting diploid/haploid genotypes, phase sets (`PS`), and per-record filters (`PASS`, `RefCall`, `LowQual`, `NoCall`).
- **`<*>`-Aware `PL` Projection, Allele Normalization & Reference Block Aggregation (`src/pl.rs`, `src/unifier.rs`)**:
  - VCF 4.3 colexicographical diploid and haploid genotype index calculation (`diploid_pl_index`, `haploid_pl_index`).
  - Zero-allocation right-padded local `REF`/`ALT` allele matching (`allele_matches_padded`), right-suffix trimming, uncalled `ALT` pruning with `INFO/UNCALLED`, and spanning deletion (`*`) projection across overlapping intervals and window boundaries.
  - Conservative multi-block reference confidence aggregation across multi-base deletion spans (`aggregate_ref_blocks`), preserving non-zero `PL[0]` and `GQ` on `./.` `<*>` reference blocks while zeroing `PL` for `./.` variant records whose alleles map solely to `<*>`.
- **Zero-Allocation DeepVariant gVCF Parser & Window Packer (`src/parser.rs`)**:
  - Direct byte-slice parser (`parse_gvcf_line`) for DeepVariant reference blocks (`GT:GQ:MIN_DP:MED_DP:PL` and `GT:GQ:MIN_DP:PL`) and variant records with positional `FORMAT` fast paths and fast ASCII float parsing (`parse_f32_fast`).
  - `RegionWindowPacker` to slice sample records into self-contained 100 kb Micro-Windows and split boundary-crossing `RefBlock`s and spanning deletions.
- **Ephemeral Macro-Region `SurrealKV` Store (`src/store.rs`)**:
  - `RegionStore` backed by `surrealkv` (`vart` Adaptive Radix Tree memtable + WiscKey `VLog` value separation) with 10-byte big-endian composite keys `[contig_id: u16, window_id: u32, sample_id: u32]`.
  - Batched `Durability::Eventual` sample window writes (`put_sparse_sample_windows`) and single-pass ordered prefix scans (`load_window`).
- **Two-Pointer Sample Sweep Genotyper, Phase Consistency & Cohort Filtering (`src/genotyper.rs`)**:
  - Cache-local two-pointer forward sweep (`genotype_window`) bridging short `0/0`/`./.` variant records with downstream `RefBlock`s across multi-base `REF` spans and checking within-sample `PS` phase-set consistency on compound heterozygotes.
  - Cohort annotations (`INFO/DP`, `INFO/NS`, `INFO/AN`, `INFO/AC`, `INFO/AF`, `INFO/AQ`, `INFO/UNCALLED`), per-sample `FORMAT/FT`, separate `DP`/`MIN_DP`, and `FORMAT/PS` tracking.
  - Configurable site-level filtering (`RefCall`, `LowQual`, `LowDP`, `LowCallRate`, `Homopolymer`).
- **Sex Chromosome, PAR & Haploid Contig Ploidy (`src/ploidy.rs`)**:
  - Sample sex-map / PLINK `.ped`/`.fam` parsing (`-S`/`--sex-map`), `GRCh38`/`GRCh37` built-in and custom BED PAR1/PAR2 definitions (`--genome-build`, `--par-bed`), and haploid contig support (`--haploid-contigs`).
- **In-Memory Tabix/CSI Index Loader, Empty-Contig Skipping & Target Region Filtering (`src/index.rs`)**:
  - Automatic `.tbi` and `.csi` index loading (`LoadedIndex`) into memory, skipping empty contigs (`has_contig_data`, `active_contigs`) and querying coalesced BGZF virtual-offset ranges via stateless positional reads.
  - Target genomic interval and BED file filtering (`-r`/`--regions`, `-R`/`--regions-file`).
- **Fast VCF v4.5 / BCF v2.2 Serializer, Parallel BGZF Block Compressor & On-the-Fly Indexer (`src/writer.rs`)**:
  - Automatic output format detection for `.bcf` (BCF v2.2), `.vcf.gz`/`.bgz`, and `.vcf` (VCF v4.5) with worker-thread BGZF compression and on-the-fly `.tbi`/`.csi` indexing.
- **Parallel Pipeline Coordinator & CLI (`src/lib.rs`, `src/main.rs`)**:
  - End-to-end Rayon-parallel Macro-Region pipeline (`run_merge_pipeline`) and `globster` CLI supporting `-L`, `-o`, `-r`, `-R`, `-S`/`--ped`, `--genome-build`, `--par-bed`, `--haploid-contigs`, `--min-qual`, `--min-aq`, `--min-dp`, `--min-call-rate`, `--max-homopolymer-alleles`, `--csi`, `--no-index`, `-t`, `--macro-region-size`, `--window-size`, and `--memtable-mb`.
