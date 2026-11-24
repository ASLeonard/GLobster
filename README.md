<p align="center">
  <img src="assets/globster-logo.svg" alt="GLobster — DeepVariant gVCF to pVCF Cohort Merger" width="760">
</p>

# GLobster

**GLobster** is a fast, memory-bounded Rust tool for merging indexed single-sample **DeepVariant gVCFs** (`.g.vcf.gz` with `<*>` reference-confidence blocks and `.tbi`/`.csi` indexes) into a squared-off population VCF/BCF (pVCF).

GLobster is an original, clean-room Rust implementation built to scale to large whole-genome cohorts on multi-core machines without whole-genome RocksDB staging or file-descriptor exhaustion.

---

## Features

- **Exact `<*>`-Aware Genotype Likelihood (`PL`) Projection**
  - Projects sample-local diploid and haploid `PL` vectors (`[REF, ALT_1, ..., ALT_m, <*>]`) into the unified cohort allele space `[REF, ALT_1, ..., ALT_K]` using VCF v4.5 colexicographical indexing.
  - Prunes uncalled candidate `ALT` alleles (recording them in `INFO/UNCALLED`), trims shared right-suffixes, and normalizes mixed SNPs/indels via local `REF` extension without requiring an external reference FASTA.
  - Projects overlapping spanning deletions (`*`) across downstream sites and window boundaries.
  - Preserves sample-called `GT` indices without re-calling genotypes, and enforces within-sample `FORMAT/PS` phase-set consistency across compound heterozygotes.

- **DeepVariant 1.10+ & Legacy gVCF Support**
  - Supports both `GT:GQ:MIN_DP:MED_DP:PL` (DeepVariant 1.10+) and `GT:GQ:MIN_DP:PL` reference-confidence blocks.
  - Preserves true non-zero `PL[0]` (`0/0` Phred likelihood) and `GQ` on `./.` `<*>` reference blocks while zeroing `PL` (`0,0,0`) on uncalled/unseen `./.` variant sites.
  - Conservatively aggregates multi-block reference intervals across multi-base cohort `REF` spans (`min(GQ)`, `min(MIN_DP)`, `min(PL)`), including bridging short `0/0`/`./.` variant records with downstream reference blocks.
  - Propagates per-sample filters (`PASS`, `RefCall`, `LowQual`, `NoCall`) into `FORMAT/FT`.

- **Cohort Annotations & Filtering**
  - Computes standard cohort `INFO` fields: `DP`, `NS`, `AN`, `AC`, `AF`, `AQ` (per-allele Phred quality computed across non-missing genotypes), and `UNCALLED`.
  - Computes per-sample `FORMAT` fields: `GT`, `GQ`, `DP`, `MIN_DP`, `AD`, `VAF`, `PL`, `FT`, and `PS` (emitted on phased sites).
  - Supports site-level `FILTER` classification: `PASS`, `RefCall`, `LowQual` (`--min-qual`, `--min-aq`), `LowDP` (`--min-dp`), `LowCallRate` (`--min-call-rate`), and `Homopolymer` (`--max-homopolymer-alleles`).

- **Sex Chromosomes, PARs & Haploid Contigs**
  - Supports male/female/unknown sample sex maps or PLINK `.ped`/`.fam` files (`-S` / `--sex-map` / `--ped`), custom PAR BED files (`--par-bed`), and explicit haploid contig lists (`--haploid-contigs`). No genome build, PAR coordinates, or mitochondrial haploidy are assumed unless explicitly provided, and `--sex-map` / `--haploid-contigs` rejects upstream gVCFs with diploid records in haploid regions instead of coercing calls.

- **Bounded-Memory Macro-Region Architecture & Fast I/O**
  - Loads all sample `.tbi`/`.csi` indexes into memory once at startup, automatically skipping contigs with zero indexed chunks across the cohort, and reads exact compressed BGZF ranges via stateless positional `pread`s.
  - Processes one genomic **Macro-Region** (default 30 Mb) at a time using ephemeral `SurrealKV` staging (`100 kb` self-contained **Micro-Windows**) before resetting state, bounding both RAM and scratch disk usage.
  - Emits BGZF-compressed VCF v4.5 (`.vcf.gz` / `.bgz`), binary BCF v2.2 (`.bcf`), or uncompressed VCF v4.5 (`.vcf`) with parallel worker compression and on-the-fly `.tbi`/`.csi` indexing.

- **Incremental `N+M` Cohort Updates (`--pVCF` / `--pvcf`)**
  - Accepts an existing indexed population VCF/BCF via `--pVCF` (`--pvcf`) alongside gVCFs, updating unchanged cohort sites in $O(M)$ time directly from the pVCF.
  - Automatically selects **Exact Sparse Lookup Mode** (querying existing sample `.g.vcf.gz` files via `.tbi`/`.csi` only on windows/intervals with novel sites or novel alleles) when existing gVCFs are included, or **Fast pVCF-Only Mode** (reconstructing existing alleles from the pVCF and setting omitted existing samples to `./.` at brand-new sites) when only new gVCFs are passed.

---

## Installation

### Prerequisites

- Rust toolchain supporting **Rust 2024 edition** (e.g., `rustc >= 1.85`).

### Build from Source

Standard build (compiles for the current host CPU; safe to compile and run on older Intel login nodes):

```bash
git clone https://github.com/ASLeonard/GLobster.git
cd GLobster
cargo build --release
```

The compiled binary will be located at `target/release/globster`.

To cross-build for **AMD Zen 4 (AVX-512)** compute nodes from an older Intel login node without triggering `Illegal instruction` during proc-macro / `build.rs` execution on the login node, use the `build-zen4` alias configured in `.cargo/config.toml`:

```bash
cargo build-zen4
```

This passes `--target x86_64-unknown-linux-gnu` together with `target.x86_64-unknown-linux-gnu.rustflags=['-C', 'target-cpu=znver4']`, so Cargo keeps host `build.rs` scripts and proc-macros compiled for the login node while optimizing `target/x86_64-unknown-linux-gnu/zen4/globster` for Zen 4 compute nodes.

To install it into your Cargo binary path (`~/.cargo/bin`):

```bash
cargo install --path .
```

---

## Usage

Input gVCF files must be block-gzipped (`.g.vcf.gz`) and accompanied by `.tbi` or `.csi` indexes.

### Basic Cohort Merge

```bash
globster -o cohort.vcf.gz sample1.g.vcf.gz sample2.g.vcf.gz sample3.g.vcf.gz
```

Or pass a file list (one gVCF path per line, `#` comments allowed) for large cohorts:

```bash
globster -L gvcfs.txt -o cohort.vcf.gz
```

### Incremental Cohort Update (`N+1` / `N+M`)

Pass an existing indexed cohort VCF/BCF with `--pVCF` (`--pvcf`). `GLobster` automatically detects whether existing samples' gVCFs are present:

```bash
# Exact sparse update (existing + new gVCFs: queries old gVCFs only on novel sites/alleles)
globster --pVCF cohort_N.vcf.gz -L all_N_plus_M_gvcfs.txt -o cohort_N_plus_M.vcf.gz

# Fast pVCF-only update (only new gVCFs: zero random I/O on old gVCFs; ./. at brand-new sites)
globster --pVCF cohort_N.bcf new_sample1.g.vcf.gz new_sample2.g.vcf.gz -o cohort_N_plus_M.bcf
```

### BCF Output & Target Regions

Output format is inferred automatically from the `-o` extension (`.vcf.gz`/`.bgz`, `.bcf`, or `.vcf`):

```bash
# Write binary BCF2 with automatic cohort.bcf.csi index, restricted to chr1 and a chr2 interval
globster -L gvcfs.txt -r chr1,chr2:1000000-2000000 -o cohort.bcf

# Restrict to targets in a 0-based half-open BED file
globster -L gvcfs.txt -R targets.bed -o cohort.vcf.gz --csi
```

### Sex Chromosomes & Filtering

```bash
globster \
  -L gvcfs.txt \
  --sex-map cohort.ped \
  --par-bed par.bed \
  --min-qual 20 \
  --min-aq 20 \
  --min-dp 10 \
  --min-call-rate 0.9 \
  -t 16 \
  -o cohort.vcf.gz
```

---

## CLI Options

| Flag | Description | Default |
| :--- | :--- | :--- |
| `[GVCF]...` | Positional paths to indexed single-sample `.g.vcf.gz` files | — |
| `-L`, `--file-list <FILE>` | Text file with one `.g.vcf.gz` path per line | — |
| `-o`, `--output <PATH>` | Output path (`.vcf.gz`, `.bgz`, `.bcf`, or `.vcf`) | *Required* |
| `--pvcf`, `--pVCF <PATH>` | Existing indexed population VCF/BCF (`.vcf.gz`/`.bgz`/`.bcf`) for incremental `N+M` updates | — |
| `-r`, `--regions <REGIONS>` | Comma-separated target regions (`chr1`, `chr1:1000-2000`, `chr1:1000`, `chr1:1000-`) | All non-empty contigs |
| `-R`, `--regions-file <FILE>` | BED file (0-based half-open) or region list file | — |
| `-S`, `--sex-map`, `--ped <FILE>` | Sample sex map (`sample\tsex`) or 6-column PLINK `.ped`/`.fam` (requires sex-aware upstream gVCFs) | Unknown sex |
| `--par-bed <FILE>` | Custom 0-based half-open BED defining PAR intervals on `chrX`/`chrY` | — |
| `--haploid-contigs <CONTIGS>` | Comma-separated always-haploid contigs (requires haploid upstream gVCF records) | — |
| `--min-qual <FLOAT>` | Minimum cohort `QUAL` for `PASS` (`LowQual` otherwise) | `0.0` |
| `--min-aq <INT>` | Minimum max(`INFO/AQ`) for `PASS` (`LowQual` otherwise) | `0` (disabled) |
| `--min-dp <INT>` | Minimum cohort `INFO/DP` for `PASS` (`LowDP` otherwise) | `0` (disabled) |
| `--min-call-rate <FLOAT>` | Minimum called sample fraction (`0.0`–`1.0`) for `PASS` (`LowCallRate` otherwise) | `0.0` |
| `--max-homopolymer-alleles <N>` | Minimum same-motif 1-bp homopolymer indel alleles across `ALT` + `UNCALLED` triggering `Homopolymer` | `2` (`0` disables) |
| `--csi` | Write `.csi` instead of `.tbi` for `.vcf.gz` output | `.tbi` (auto-promotes `.csi` for contigs `> 512 Mb`) |
| `--no-index` | Disable output `.tbi`/`.csi` generation | Enabled |
| `-t`, `--threads <N>` | Number of Rayon worker threads | All logical cores |
| `--macro-region-size <INT>` | Macro-Region span in base pairs | `30000000` |
| `--window-size <INT>` | Micro-Window span in base pairs | `100000` |
| `--memtable-mb <INT>` | Max SurrealKV in-memory memtable size (MiB) per Macro-Region | `256` |
| `--io-mode <MODE>` | Input reading strategy (`auto`, `stream`, `indexed`) | `auto` |
| `--read-buffer-kb <KIB>` | Per-sample read buffer size in KiB | Auto (up to `2048` in stream mode, `64` in indexed) |
| `--io-concurrency <N>` | Max concurrent OS read threads/syscalls (`0` = unlimited) | Auto (up to `32` in ring stream mode) |
| `--read-ahead-blocks <N>` | Per-sample async read-ahead ring buffer depth (`0` = disabled) | Auto (up to `4` blocks within `2 GiB`) |
| `--prefetch-batches <N>` | Future batches prefetched asynchronously (`0` = inline) | `1` |
| `--no-async-writer` | Disable background writer/indexer thread offloading | Async enabled |
| `--compression-level`, `--compress-level <LEVEL>` | BGZF output compression level (`0`–`12`) | `4` |
| `-v`, `--verbose` | Emit detailed per-batch I/O, timing, and memory diagnostics | Off |

---

## Output Format Overview

- **Site `FILTER`**: `PASS`, `RefCall`, `LowQual`, `LowDP`, `LowCallRate`, `Homopolymer`
- **`INFO` tags**:
  - `DP` (`Number=1, Integer`): Combined read depth across samples
  - `NS` (`Number=1, Integer`): Number of samples with called genotypes
  - `AN` (`Number=1, Integer`): Total number of alleles in called genotypes
  - `AC` (`Number=A, Integer`): Allele count per `ALT` allele
  - `AF` (`Number=A, Float`): Allele frequency per `ALT` allele (across non-missing genotypes)
  - `AQ` (`Number=A, Integer`): Per-allele Phred quality score across non-missing genotypes
  - `UNCALLED` (`Number=., String`): Pruned uncalled candidate alleles observed at the site
- **`FORMAT` tags**: `GT`, `GQ`, `DP`, `MIN_DP`, `AD`, `VAF`, `PL`, `FT`, `PS` (when phased calls exist at the site)

For architectural details, see [`PLAN.md`](PLAN.md).

---

## Testing

```bash
cargo test
```

---

## License

Released under the [MIT License](LICENSE). Copyright (c) 2026 Alexander S. Leonard.
