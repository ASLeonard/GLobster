# CLI Reference

## Input, Output & Target Regions

| Flag | Description | Default |
| :--- | :--- | :--- |
| `[GVCF]...` | Positional paths to indexed single-sample DeepVariant `.g.vcf.gz` files (must have `.tbi` or `.csi`) | — |
| `-L`, `--file-list <FILE>` | Text file with one `.g.vcf.gz` path per line (`#` comments allowed; recommended for 1,000+ samples) | — |
| `-o`, `--output <PATH>` | Output path (`.vcf.gz`/`.bgz` or `.bcf`; `--compression-level 0` writes uncompressed BGZF) | *Required* |
| `--pvcf`, `--pVCF <PATH>` | Existing indexed population VCF/BCF (`.vcf.gz`, `.bgz`, or `.bcf`) for incremental `N+M` updates | — |
| `-r`, `--regions <REGIONS>` | Comma-separated target regions (`chr1`, `chr1:1000-2000`, `chr1:1000`, `chr1:1000-`) | All non-empty contigs |
| `-R`, `--regions-file <FILE>` | 0-based half-open BED file or region list file | — |
| `--csi` | Write a `.csi` index instead of `.tbi` for `.vcf.gz` output | `.tbi` (auto-promotes `.csi` if any contig `> 512 Mb`) |
| `--no-index` | Disable on-the-fly `.tbi`/`.csi` index generation | Enabled |

## Ploidy & Site Filtering

| Flag | Description | Default |
| :--- | :--- | :--- |
| `-S`, `--sex-map`, `--ped <FILE>` | Sample sex map (`sample\tsex` with `M`/`F`/`1`/`2`) or 6-column PLINK `.ped`/`.fam` (accepts native haploid and DeepVariant sex-aware homozygous `0/0`/`1/1` records; rejects heterozygous diploid calls outside PAR) | Unknown sex |
| `--par-bed <FILE>` | Custom 0-based half-open BED defining Pseudoautosomal Regions (`PAR1`, `PAR2`) on `chrX`/`chrY` | None |
| `--haploid-contigs <CONTIGS>` | Comma-separated contigs that are always haploid across all samples (accepts native haploid and DeepVariant homozygous `0/0`/`1/1` records; rejects heterozygous diploid calls) | None |
| `--min-qual <FLOAT>` | Minimum cohort `QUAL` required for `PASS` (`LowQual` otherwise) | `0.0` |
| `--min-aq <INT>` | Minimum max(`INFO/AQ`) required for `PASS` (`0` = disabled) | `0` |
| `--min-dp <INT>` | Minimum cohort `INFO/DP` required for `PASS` (`LowDP` otherwise; `0` = disabled) | `0` |
| `--min-call-rate <FLOAT>` | Minimum fraction (`0.0`–`1.0`) of eligible samples with called genotypes (`INFO/NS`) for `PASS` | `0.0` |
| `--max-homopolymer-alleles <N>` | Minimum called 1-bp homopolymer indel `ALT` alleles of the same motif triggering `Homopolymer` (`0` = disabled; fixed allele-count cutoffs scale with cohort size) | `0` |
| `--no-spanning-deletions` | Disable symbolic spanning deletion (`*`) allele emission at sites overlapped by upstream deletions | Enabled |

## Per-Sample Masking, `RNC` & Rich `INFO` Annotations

| Flag | Description | Default |
| :--- | :--- | :--- |
| `--min-sample-dp <INT>` | Mask individual sample genotypes with sample `DP` below this threshold to missing (`./.` or `.`; `0` = disabled) | `0` |
| `--min-sample-gq <INT>` | Mask individual sample genotypes with sample `GQ` below this threshold to missing (`./.` or `.`; `0` = disabled) | `0` |
| `--local-alleles` | Emit **VCF v4.5** (`##fileformat=VCFv4.5`) with per-sample localized `FORMAT/LAA`, `LAD`, `LVAF`, `LPL` (`Number=LA`/`LR`/`LG`) instead of dense `AD`/`VAF`/`PL`, avoiding $O(K^2)$ `PL` expansion on high-multiallelic sites (both `.vcf.gz` and `.bcf`, plus `--pVCF` updates; requires VCF v4.5-aware tools such as `bcftools 1.20+`, `htslib`/`pysam`, or `PLINK2`) | Off (`VCFv4.2` dense `AD`/`VAF`/`PL`) |
| `--sample-headers` | Emit per-sample `##SAMPLE=<ID=...,InputProfile=...>` and `##META` header lines on heterogeneous cohorts (compact `##GLobster_input_profile` summaries are still emitted without it) | Off |
| `--rnc` | Emit conditional per-sample `FORMAT/RNC` reason-for-no-call codes (`I`, `D`, `Q`, `M`, `P`, `-`, `L`, `C`, `Z`) on sites with at least one no-call reason | Off |
| `--info <FIELDS>` | Comma-separated optional site-level `INFO` annotations (`NONE`, `ALL`, `MAF`, `F_MISSING`, `AC_Hom`, `AC_Het`, `AC_Hemi`, `HWE`, `ExcHet`, `AB`, `PASS_AC`, `HP`) | `NONE` |
| `--id-mode <MODE>` | Variant `ID` format: `allele` (`<CHROM>_<POS>_<REF>_<ALT>`, `;`-separated on multiallelics), `none` (`.`), `hash` (`v_<20 base36>`), or `sequential` (`1,2,3,...`) | `allele` |

## Parallelism, Batching & Memory

| Flag | Description | Default |
| :--- | :--- | :--- |
| `-t`, `--threads <N>` | Number of Rayon worker threads across ingest, genotyping, and BGZF compression | All logical cores |
| `--macro-region-size <INT>` | Genomic Macro-Region span in base pairs | `30000000` |
| `--window-size <BP>` | Genomic Micro-Window span in base pairs (scales down only when `--memory-budget` is set) | `100000` |
| `--memory-budget <SIZE\|auto>` | Optional total process memory budget (`64G`, `32GiB`, `16384M`, bare GiB integer, or `auto` for cgroup/host RAM) — see [How `--memory-budget` Filters Down](memory-and-io.md#how---memory-budget-filters-down) | Uncapped (throughput-first) |
| `-v`, `--verbose` | Print per-batch coordinates, timings, I/O telemetry, adaptive concurrency changes, and RSS to stderr | Off |

## I/O & Compression

| Flag | Description | Default |
| :--- | :--- | :--- |
| `--io-mode <MODE>` | Input strategy: `auto` (sequential whole-genome stream if monotonic, else indexed), `stream`, or `indexed` | `auto` |
| `--read-buffer-kb <KIB>` | Per-sample sequential read block size in KiB | `4096` in stream mode (unless `--memory-budget` scales down); `64` in indexed mode |
| `--adaptive-io` | Opt in to adaptive streaming I/O concurrency (scales ring readers up to `2 * min(threads, samples)` when wall-clock throughput improves; steps down on sustained congestion) | Off (fixed `min(threads, samples)` readers) |
| `--no-adaptive-io` | Explicitly pin ring readers to `min(threads, samples)` (default behavior; kept for compatibility) | Default |
| `--read-ahead-blocks <N>` | Per-sample async read-ahead ring buffer depth in blocks (`0` = disabled/synchronous) | `1` in stream mode (unless `--memory-budget` scales down) |
| `--compression-level`, `--compress-level <LEVEL>` | BGZF output compression level (`0` = uncompressed BGZF, `1` = fastest, `4` = fast default, `6` = zlib default, up to `9` via `sirocco` DEFLATE) | `4` |
