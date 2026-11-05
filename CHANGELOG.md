# Changelog

All notable changes to **GLobster** will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Provenance & Clean-Room Statement

`GLobster` is an original, **from-scratch** Rust implementation. No source code is copied, translated, or derived from existing gVCF merging tools (such as GLnexus, GATK GenomicsDBImport/CombineGVCFs, or `bcftools`). Domain conventions—such as VCF v4.2/v4.3 colexicographical `PL` indexing (`k(k+1)/2 + j`), symbolic `<*>` reference-confidence alleles, BGZF/Tabix/CSI indexing formats, and DeepVariant's `FORMAT` tag layout—follow their respective public specifications, while comparisons against tools like GLnexus are used strictly as external black-box benchmarks and behavioral reference points.

---

## [Unreleased]

### Added
- **Architecture & Design Specification (`PLAN.md`)**:
  - Defined the 5-pillar architecture for bounded-memory, high-core-count DeepVariant gVCF merging across 1,000+ whole-genome samples.
- **Compact Binary Schema (`src/schema.rs`)**:
  - 16-byte `#[repr(C)]` `Pod`/`Zeroable` `RefBlock` struct for zero-allocation reference-confidence interval storage and window boundary clamping.
  - Stack-inlined (`SmallVec`) `VariantRecord` and compact binary `PackedWindowBuffer` encoder/decoder.
- **`<*>`-Aware `PL` Projection & Reference Block Aggregation (`src/pl.rs`)**:
  - VCF 4.3 colexicographical diploid genotype index calculation (`diploid_pl_index`).
  - Zero-allocation right-padded local `REF`/`ALT` allele matching (`allele_matches_padded`).
  - Conservative multi-block reference confidence aggregation across multi-base deletion spans (`aggregate_ref_blocks`).
  - Exact diploid `PL` projection from 3-element `RefBlock` likelihoods and `<*>`-augmented `VariantRecord` likelihoods into unified multi-allelic cohort allele spaces.
- **Zero-Allocation DeepVariant gVCF Parser & Window Packer (`src/parser.rs`)**:
  - Direct byte-slice parser (`parse_gvcf_line`) for DeepVariant reference blocks (`ALT=<*>`, `INFO/END`) and variant records.
  - `RegionWindowPacker` to slice sample records into self-contained 100 kb Micro-Windows and split boundary-crossing `RefBlock`s and spanning deletions.
- **Ephemeral Macro-Region `SurrealKV` Store (`src/store.rs`)**:
  - `RegionStore` backed by `surrealkv` (`vart` Adaptive Radix Tree memtable + WiscKey `VLog` value separation) with 10-byte big-endian composite keys `[contig_id: u16, window_id: u32, sample_id: u32]`.
  - Batched `Durability::Eventual` sample window writes (`put_sparse_sample_windows`) and single-pass ordered prefix scans (`load_window`).
- **Micro-Window Site Discovery & Allele Unification (`src/unifier.rs`)**:
  - Cohort variant discovery (`unify_window_sites`) with automatic suppression of `0/0` `RefCall`-only sites (`is_qualifying_variant`).
  - Local `REF` allele extension and right-padding for co-occurring SNPs and indels at identical coordinates.
- **Two-Pointer Sample Sweep Genotyper & Modular `FormatAggregator` (`src/genotyper.rs`)**:
  - Cache-local two-pointer forward sweep (`genotype_window`) over each sample's sorted variants and reference blocks.
  - Pluggable `FormatAggregator` trait (`DefaultDeepVariantAggregator`) isolating `GT`, `GQ`, `DP`/`MIN_DP`, `AD`, `VAF`, and `PL` population rules.
- **In-Memory Tabix/CSI Index Loader, Virtual-Offset Reader & Target Region Filtering (`src/index.rs`)**:
  - Automatic `.tbi` and `.csi` index loading (`LoadedIndex`) into memory to avoid file-descriptor exhaustion on 1,000+ sample cohorts.
  - Coalesced BGZF virtual-offset chunk querying and Macro-Region scheduling (`plan_macro_regions`, `plan_macro_regions_with_targets`, `read_sample_macro_region`).
  - Target genomic interval and BED file filtering (`TargetRegions`, `TargetInterval`) supporting `-r` / `--regions` (`chr1`, `chr1:1000-2000`, `chr1:1000`, `chr1:1000-`) and `-R` / `--regions-file` (0-based half-open `.bed` files), skipping off-target contigs, macro-regions, micro-windows, and BGZF chunks.
- **Fast VCF/BCF2 Serializer, Parallel BGZF Block Compressor & On-the-Fly Indexer (`src/writer.rs`)**:
  - Automatic output format detection (`OutputFormat::from_path`) for `.bcf` (binary BCF v2.2), `.vcf.gz` / `.bgz` (BGZF-compressed VCF v4.2), and `.vcf` (uncompressed VCF v4.2).
  - Zero-allocation integer (`itoa`) and float (`ryu`) VCF record formatting (`format_site_record`) and direct binary BCF v2.2 record encoding (`format_bcf_header`, `format_bcf_site_record`).
  - Worker-thread BGZF frame compression (`encode_indexed_window_records_for_format`) capturing per-record local BGZF `VirtualPosition` spans for both `.vcf.gz` and `.bcf`.
  - Sequential block concatenation (`CohortVcfWriter`) with on-the-fly `.tbi` (Tabix) and `.csi` (CSI) index generation via virtual-offset shifting (`shift_virtual_position`), automatic `.bcf.csi` indexing for `.bcf` outputs, and automatic `.tbi` $\to$ `.csi` promotion for contigs $> 2^{29}$ bp.
- **Parallel Pipeline Coordinator & CLI (`src/lib.rs`, `src/main.rs`)**:
  - End-to-end Rayon-parallel Macro-Region pipeline (`run_merge_pipeline`) with sparse empty-window and target-region skipping.
  - Command-line interface (`globster`) supporting positional `.g.vcf.gz` inputs, `--file-list` (`-L`), `--output` (`-o`), `--regions` (`-r`), `--regions-file` (`-R`), `--csi`, `--no-index`, `--threads` (`-t`), `--macro-region-size`, `--window-size`, and `--memtable-mb`.
