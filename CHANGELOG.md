# Changelog

All notable changes to **GLobster** will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Provenance & Clean-Room Statement

`GLobster` is an original, **from-scratch** Rust implementation. No source code is copied, translated, or derived from existing gVCF merging tools (such as GLnexus, GATK GenomicsDBImport/CombineGVCFs, or `bcftools`). Domain conventions—such as VCF v4.5 / BCF v2.2 colexicographical `PL` indexing (`k(k+1)/2 + j`), symbolic `<*>` reference-confidence alleles, BGZF/Tabix/CSI indexing formats, and DeepVariant's `FORMAT` tag layout—follow their respective public specifications, while comparisons against tools like GLnexus are used strictly as external black-box benchmarks and behavioral reference points.

---

## [Unreleased]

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
