<p align="center">
  <img src="assets/globster-logo.svg" alt="GLobster" width="240">
</p>

# GLobster

[![CI](https://github.com/ASLeonard/GLobster/actions/workflows/ci.yml/badge.svg)](https://github.com/ASLeonard/GLobster/actions/workflows/ci.yml)

Fast, clean-room Rust merger for indexed **DeepVariant gVCFs** (`.g.vcf.gz`) into squared-off **VCF v4.2 (default) / VCF v4.5 (`--local-alleles`) / BCF v2.2** cohorts at 1,000+ whole-genome scale.

> **v0.10.0:** See [CHANGELOG.md](CHANGELOG.md) for release notes and recent performance updates.

## Highlights

- **Exact `<*>` `PL` Projection & Normalization:** Colexicographical diploid/haploid `PL` projection, `INFO/UNCALLED` pruning, spanning deletions (`*`), and strongly recommended in-memory `--fasta` left-alignment/parsimony trimming for indels and tandem repeats before site clustering (keeping `.glst` stores raw and pure; `DeepVariant 1.10+` and legacy gVCFs).
- **Streaming I/O & Dedicated Ingest Pool:** Zero-seek ring prefetching with fixed `min(threads, samples)` readers by default (opt-in `--adaptive-io`), dedicated ingest Rayon pool decoupled from genotyping/encoding, `sirocco` BGZF compression & decompression, single-pass SWAR parsing, and columnar genotyping.
- **Throughput-First with Opt-In Memory Budgets:** Uses fast `131,072 bp` windows and `4 MiB × 1` read rings by default, or scales windows, batch width, and read rings to fit `--memory-budget <SIZE|auto>`.
- **Lossless `.glst` Binary Store & gVCF Export (`--write-store`, `--store`, `--write-gvcfs`):** Archives cohort reference blocks, variants, provenance, and raw headers into a single-file `ornatus` v1 `.glst` store for fast re-merging, region subsetting, store appending, and on-demand per-sample `.g.vcf.gz` reconstruction (`--write-gvcfs`).
- **Incremental `N+M` Updates (`--pVCF`):** Updates existing raw (un-normalized) cohorts in $O(M)$ time via sparse `.tbi`/`.csi` index lookups, `--store`-backed sparse lookups without retaining thousands of raw `.g.vcf.gz` files, or fast pVCF-only merging. For `--fasta`-normalized `N+M` waves, append raw gVCFs to `.glst` via `--store` + `--write-store` and emit with `--fasta`.
- **Strict Explicit Ploidy:** Supports `--sex-map`/`--ped`, `--par-bed`, and `--haploid-contigs` without hidden genome-build or `chrM` assumptions.
- **Masking, Provenance & Rich Annotations:** Opt-in `--min-sample-dp`/`--min-sample-gq` genotype masking, conditional `FORMAT/RNC` no-call reason codes (`--rnc`), opt-in population `INFO` annotations (`--info`), `--local-alleles` VCF v4.5 `LAA`/`LAD`/`LVAF`/`LPL` encoding (supporting up to 65,533 cohort `ALT` alleles without quadratic `PL` blowup), and heterogeneity-safe DeepVariant caller provenance headers.

## Quick Start

```bash
cargo build --release

# Merge indexed DeepVariant gVCFs into a BCF2 cohort (+ .csi index)
# passing --fasta (strongly recommended) to left-align indels/repeats in memory,
# and optionally archive raw input records into a single-file .glst store
globster -L gvcfs.txt --fasta ref.fa -t 32 --write-store cohort.glst -o cohort.bcf

# Store-backed incremental N+M wave (appends raw new samples into cohort.glst, emits left-aligned BCF)
globster --store cohort.glst --fasta ref.fa -L new_M_gvcfs.txt \
  --write-store cohort.glst -t 32 -o cohort_N_plus_M.bcf

# Re-merge a region or export per-sample .g.vcf.gz files from a .glst store
globster --store cohort.glst --fasta ref.fa -r chr20 --local-alleles -o chr20.bcf
globster --store cohort.glst --write-gvcfs exported_gvcfs/ --fasta ref.fa --samples S1,S2
```

## Documentation

- **[Installation](docs/installation.md)**
- **[Usage & Output Format](docs/usage.md)**
- **[CLI Reference](docs/cli-reference.md)**
- **[Memory, I/O & HPC Tuning](docs/memory-and-io.md)**
- **[Benchmarks](docs/benchmarks.md)**
- **[Changelog](CHANGELOG.md)**

## License

Released under the [MIT License](LICENSE). Copyright (c) 2026 Alexander S. Leonard.
