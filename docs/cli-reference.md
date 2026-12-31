# CLI Reference

## Input, Output & Target Regions

| Flag | Description | Default |
| :--- | :--- | :--- |
| `[GVCF]...` | Positional paths to indexed single-sample DeepVariant `.g.vcf.gz` files (must have `.tbi` or `.csi`) | — |
| `-L`, `--file-list <FILE>` | Text file with one `.g.vcf.gz` path per line (`#` comments allowed; recommended for 1,000+ samples) | — |
| `-o`, `--output <PATH>` | Output path (`.vcf.gz`/`.bgz` or `.bcf`; `--compression-level 0` writes uncompressed BGZF) | *Required* (unless `--write-gvcfs`) |
| `--pvcf`, `--pVCF <PATH>` | Existing indexed raw (non-`--fasta`) population VCF/BCF (`.vcf.gz`, `.bgz`, or `.bcf`) for incremental `N+M` updates (incompatible with `--fasta` and `##GLobster_fasta_norm=true` base pVCFs; use `--store` + `--write-store` + `--fasta` instead) | — |
| `--allow-vcf` | Allow non-gVCF single-sample VCF inputs missing `<*>` / `<NON_REF>` symbolic alleles (non-carrier sites without reference blocks become `./.` and inflate `AF`) | Off (rejects non-gVCF records) |
| `-r`, `--regions <REGIONS>` | Comma-separated target regions (`chr1`, `chr1:1000-2000`, `chr1:1000`, `chr1:1000-`). Sorted internally into cohort VCF order and streamed via `RingPrefetcher` (coalescing gaps `<= --read-buffer-kb` and jumping cleanly across larger gaps). | All non-empty contigs |
| `-R`, `--regions-file <FILE>` | 0-based half-open BED file or region list file (sorted internally into cohort VCF order and streamed via `RingPrefetcher` when input gVCFs are monotonic) | — |
| `--csi` | Write a `.csi` index instead of `.tbi` for `.vcf.gz` output | `.tbi` (auto-promotes `.csi` if any contig `> 512 Mb`) |
| `--no-index` | Disable on-the-fly `.tbi`/`.csi` index generation | Enabled |

## `.glst` Binary Store & gVCF Export

| Flag | Description | Default |
| :--- | :--- | :--- |
| `--store <FILE>` | Existing `.glst` binary gVCF store file to read samples from | — |
| `--write-store <FILE>` | Output `.glst` binary gVCF store file to create or append during merge/update (supports whole-contig `-r`/`-R`, e.g. `-r chr20`; partial-contig ranges are rejected) | — |
| `--store-batch-size <N>` | Number of samples grouped per `.glst` sample batch | `256` |
| `--store-compression-level <LEVEL>` | Compression level for `.glst` store payloads (`0` = raw, `1..=9` = DEFLATE) | `2` |
| `--store-no-raw-headers` | Omit verbatim raw VCF header templates from `.glst` store headers | Off |
| `--store-external-index` | Write the `.glst` master tile directory to a separate `<store>.glidx` sidecar file instead of embedding at EOF | Off |
| `--write-gvcfs`, `--write-gVCFs <DIR>` | Export per-sample `.g.vcf.gz` (+ `.tbi`/`.csi`) files from `--store` into `<DIR>` | — |
| `--fasta <FILE>` | Indexed reference FASTA (`.fa`/`.fasta` with `.fai`, or BGZF `.fa.gz` with `.fai` + `.gzi`). **Strongly recommended** for cohort merging (`-o`, `--store`, `--write-store`) to left-align indels and tandem repeats in memory before site clustering (`.glst` stores always archive raw input records; incompatible with `--pVCF`), and for `--write-gvcfs` (exact `REF` bases on `<*>` blocks) | Optional (prints a `stderr` note in non-`--pVCF` merge modes; `REF=N` fallback in `--write-gvcfs`) |
| `--samples <SAMPLES>` | Comma-separated sample names to export with `--write-gvcfs` | All samples in `--store` |
| `--samples-file <FILE>` | Text file with one sample name per line (`#` comments allowed) for `--write-gvcfs` | — |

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
| `--no-spanning-deletions` | Disable symbolic spanning deletion (`*`) allele emission; deletion-overlapped samples without a local called variant are masked to missing (`./.` or `.`, with `RNC` `--`/`-` if `--rnc` is enabled) | Enabled |

## Per-Sample Masking, `RNC` & Rich `INFO` Annotations

| Flag | Description | Default |
| :--- | :--- | :--- |
| `--min-sample-dp <INT>` | Mask individual sample genotypes with sample `DP` below this threshold to missing (`./.` or `.`; `0` = disabled) | `0` |
| `--min-sample-gq <INT>` | Mask individual sample genotypes with sample `GQ` below this threshold to missing (`./.` or `.`; `0` = disabled) | `0` |
| `--local-alleles` | Emit **VCF v4.5** (`##fileformat=VCFv4.5`) with per-sample localized `FORMAT/LAA`, `LAD`, `LVAF`, `LPL` (`Number=LA`/`LR`/`LG`) instead of dense `AD`/`VAF`/`PL`, avoiding $O(K^2)$ `PL` expansion on high-multiallelic sites (both `.vcf.gz` and `.bcf`, plus `--pVCF` updates; requires VCF v4.5-aware tools such as `bcftools 1.20+` (`1.24+` recommended), `htslib`/`pysam`, or `PLINK2`) | Off (`VCFv4.2` dense `AD`/`VAF`/`PL`) |
| `--rnc` | Emit conditional per-sample `FORMAT/RNC` reason-for-no-call codes (`I`, `D`, `Q`, `M`, `P`, `-`, `L`, `C`, `Z`) on sites with at least one no-call reason | Off |
| `--info <FIELDS>` | Comma-separated optional site-level `INFO` annotations (`NONE`, `ALL`, `MAF`, `F_MISSING`, `AC_Hom`, `AC_Het`, `AC_Hemi`, `HWE`, `ExcHet` [per-ALT, `Number=A`], `AB`, `PASS_AC`, `HP`) | `NONE` |
| `--id-mode <MODE>` | Variant `ID` format: `allele` (`<CHROM>_<POS>_<REF>_<ALT>`, `;`-separated on multiallelics), `none` (`.`), `hash` (`v_<20 base36>`), or `sequential` (`1,2,3,...`) | `allele` |

## Parallelism, Batching & Memory

| Flag | Description | Default |
| :--- | :--- | :--- |
| `-t`, `--threads <N>` | Number of Rayon worker threads across ingest, genotyping, and BGZF compression | All logical cores |
| `--macro-region-size <INT>` | Genomic Macro-Region span in base pairs | `33554432` |
| `--window-size <BP>` | Genomic Micro-Window span in base pairs (scales down only when `--memory-budget` is set; pins to the store's native tile size when omitted for `--write-store` appends or `--store` reads unless a tighter `--memory-budget` forces a smaller window on read-only `--store`) | `131072` |
| `--memory-budget <SIZE\|auto>` | Optional total process memory budget (`64G`, `32GiB`, `16384M`, bare GiB integer, or `auto` for cgroup/host RAM) — see [How `--memory-budget` Filters Down](memory-and-io.md#how---memory-budget-filters-down) | Uncapped (throughput-first) |
| `-v`, `--verbose` | Print per-batch coordinates, timings, I/O telemetry, adaptive concurrency changes, RSS, and right-edge window-boundary warnings to stderr | Off |

## I/O & Compression

| Flag | Description | Default |
| :--- | :--- | :--- |
| `--io-mode <MODE>` | Input strategy: `auto` (ring stream in VCF order for whole-genome and `-r`/`-R` regions when gVCFs are monotonic; warns and falls back to `indexed` if non-monotonic), `stream`, or `indexed` | `auto` |
| `--read-buffer-kb <KIB>` | Per-sample sequential read block size in KiB | `4096` in stream mode (unless `--memory-budget` scales down); `64` in indexed mode |
| `--adaptive-io` | Opt in to adaptive streaming I/O concurrency (scales ring readers up to `2 * min(threads, samples)` when wall-clock throughput improves; steps down on sustained congestion) | Off (fixed `min(threads, samples)` readers) |
| `--no-adaptive-io` | Explicitly pin ring readers to `min(threads, samples)` (default behavior; kept for compatibility) | Default |
| `--read-ahead-blocks <N>` | Per-sample async read-ahead ring buffer depth in blocks (`0` = fallback to indexed mode) | `1` in stream mode (unless `--memory-budget` scales down) |
| `--compression-level`, `--compress-level <LEVEL>` | BGZF output compression level (`0` = uncompressed BGZF, `1` = fastest, `4` = fast default, `6` = zlib default, up to `9` via `sirocco` DEFLATE) | `4` |
