# Usage & Output Format

Input files must be block-gzipped single-sample DeepVariant gVCFs (`.g.vcf.gz`) accompanied by `.tbi` or `.csi` indexes. By default, GLobster rejects non-gVCF records lacking `<*>` / `<NON_REF>` symbolic alleles (pass `--allow-vcf` to explicitly override this check, noting that non-carrier sites without reference blocks become `./.` and inflate `AF`) and prints a `stderr` warning if any ingested sample contains variant records with zero `<*>` / `<NON_REF>` reference blocks. Output format is inferred automatically from `-o` (`.vcf.gz`/`.bgz` or `.bcf`; pass `--compression-level 0` for uncompressed BGZF), using `sirocco` for BGZF compression & decompression with fixed `min(threads, samples)` ring readers by default (opt-in `--adaptive-io` for dynamic scaling) and on-the-fly `.tbi`/`.csi` index generation enabled by default.

---

## Common Workflows

### Basic Cohort Merge

Pass gVCF paths positionally or via a file list (`#` comments and blank lines ignored; recommended for 1,000+ samples). Passing an indexed reference FASTA (`--fasta ref.fa`, plain `.fa` + `.fai` or BGZF `.fa.gz` + `.fai` + `.gzi`) is **strongly recommended** so indels and tandem repeats are left-aligned and parsimony-trimmed in memory before site clustering:

```bash
globster --fasta ref.fa -o cohort.vcf.gz sample1.g.vcf.gz sample2.g.vcf.gz sample3.g.vcf.gz

# Large cohort via file list -> binary BCF2 with .csi index
globster -L gvcfs.txt --fasta ref.fa -o cohort.bcf
```

### Incremental `N+M` Cohort Updates (`--pVCF`)

Pass an existing indexed population VCF/BCF via `--pVCF` (`--pvcf`). GLobster automatically updates unchanged cohort sites in $O(M)$ time and selects between three modes:

```bash
# 1. Exact Sparse Lookup Mode (existing + new gVCFs passed):
# queries old gVCFs via .tbi/.csi only in windows containing novel sites or alleles
globster --pVCF cohort_N.vcf.gz -L all_N_plus_M_gvcfs.txt -o cohort_N_plus_M.vcf.gz

# 2. Store-Backed Exact Sparse Mode (--store + new gVCFs, optionally appending --write-store):
# reads existing samples' reference confidence sparsely on dirty windows from a single .glst archive
globster --pVCF cohort_N.bcf --store cohort.glst -L new_M_gvcfs.txt \
  --write-store cohort.glst -o cohort_N_plus_M.bcf

# 3. Fast pVCF-Only Mode (only new gVCFs passed, no --store):
# zero random I/O on old samples; omitted existing samples receive ./. at brand-new sites
globster --pVCF cohort_N.bcf new1.g.vcf.gz new2.g.vcf.gz -o cohort_N_plus_M.bcf
```

> **`--pVCF` and `--fasta`:** `--pVCF` updates only support raw (non-`--fasta`-normalized) base pVCFs. Combining `--pVCF` with `--fasta` or passing a base pVCF stamped with `##GLobster_fasta_norm=true` is rejected, because incremental dirty-interval updates cannot reliably left-align raw right-anchored indels across macro-region boundaries or arbitrary repeat tracts. For `--fasta`-normalized `N+M` waves, append raw gVCFs with `--store cohort.glst --write-store cohort.glst --fasta ref.fa`.

> **Incremental missingness trade-off:** Because population VCFs do not retain `<*>` reference blocks, Fast pVCF-Only Mode leaves omitted existing samples as `./.` at brand-new singleton sites discovered in the new samples. Use Exact Sparse Lookup Mode (passing existing gVCFs or `--store` alongside `--pVCF`) when complete `0/0` fill-in at novel sites is required.

### Target Regions & Indexing

Target fetches via `-r` / `-R` expand to the full overlapped Micro-Windows across direct gVCF, `--pVCF`, and `--store` modes so multi-base deletions inside those windows preserve reference coverage. If a long deletion crosses past a window boundary, GLobster emits an end-of-run `stderr` warning (pad `-r`/`-R` and slice back to the target interval if stricter boundary parity with a whole-genome merge is needed):

```bash
# Comma-separated regions (uses index chunks and skips empty contigs)
globster -L gvcfs.txt -r chr1,chr2:1000000-2000000 -o subset.bcf

# 0-based half-open BED targets, forcing CSI index on BGZF VCF output
globster -L gvcfs.txt -R targets.bed -o cohort.vcf.gz --csi
```

### Lossless `.glst` Binary Store (`--write-store` / `--store`)

GLobster can archive all parsed `<*>` reference blocks, variant calls, caller provenance, and per-sample raw headers into a single-file `.glst` (`ornatus` v1) binary store alongside a cohort merge, avoiding thousands of open `.g.vcf.gz` files during downstream re-merges, subsetting, or `N+M` updates:

```bash
# Build a .glst store alongside an initial whole-genome merge
# (defaults: --store-batch-size 256, --store-compression-level 2, embedded EOF index)
# Note: .glst stores always archive raw input caller records even when --fasta is passed.
globster -L gvcfs.txt --fasta ref.fa -t 32 --write-store cohort.glst -o cohort.bcf

# Or build a per-chromosome .glst store directly from whole-genome gVCFs
# (whole-contig -r / -R only; partial-contig ranges are rejected)
globster -L gvcfs.txt --fasta ref.fa -r chr20 -t 32 --write-store chr20.glst -o chr20.bcf

# Re-merge, re-filter, or extract a target region from --store without raw .g.vcf.gz files
globster --store cohort.glst --fasta ref.fa -r chr20 --local-alleles --min-aq 10 -t 32 -o chr20.bcf

# Append new samples in-place (or to a new --write-store path) without re-parsing old gVCFs
globster --store cohort.glst --fasta ref.fa -L new_M_gvcfs.txt --write-store cohort.glst -t 32 -o cohort_N_plus_M.bcf
globster --store cohort_N.glst --fasta ref.fa -L new_M_gvcfs.txt --write-store cohort_N_plus_M.glst -t 32 -o cohort_N_plus_M.bcf
```

> **Store options & tile sizing:** By default, `.glst` stores group 256 samples per tile batch (`--store-batch-size`), compress payloads at DEFLATE level `2` (`--store-compression-level`), embed the master tile directory at EOF (pass `--store-external-index` to write a `<store>.glidx` sidecar instead), and preserve raw per-sample VCF headers (pass `--store-no-raw-headers` to omit them). When `--window-size` is omitted, GLobster automatically pins the Micro-Window size to the existing store's native tile size when appending via `--write-store` or reading `--store` (unless a tighter `--memory-budget` forces a smaller window on read-only `--store`). Stores created with whole-contig `-r`/`-R` record only the requested contig(s), and later appends require matching `-r`/`-R` (new inputs cannot introduce active data on contigs absent from the existing store).

### Exporting Per-Sample gVCFs from a `.glst` Store (`--write-gvcfs`)

When a `.glst` store has been created with `--write-store`, individual or cohort-wide `.g.vcf.gz` + `.tbi`/`.csi` files can be reconstructed on demand. Passing an indexed reference FASTA (`--fasta`, `.fai` plus `.gzi` for BGZF-compressed `.fa.gz`) is **strongly recommended** so `<*>` reference blocks receive exact `1`-bp `REF` bases (required for identical round-trips and downstream tools like GATK or `bcftools norm`); when `--fasta` is omitted, GLobster emits a warning and falls back to `REF=N` (which is still valid for GLobster re-merging):

```bash
# Export selected samples
globster --store cohort.glst --write-gvcfs exported_gvcfs/ \
  --fasta ref.fa --samples S1,S2

# Export samples listed in a file for a target region with .csi indexes
globster --store cohort.glst --write-gvcfs exported_gvcfs/ \
  --fasta ref.fa.gz --samples-file keep.txt -r chr20 --csi
```

> **Round-trip scope:** Exact `1`-bp `REF` bases on `<*>` reference blocks are populated from `--fasta` (or `N` if omitted), adjacent `RefBlock`s split across `.glst` tile boundaries are stitched back together, and per-sample raw VCF headers are restored when stored (or synthesized when `--store-no-raw-headers` was used). Input variant records are expected to carry `<*>`/`<NON_REF>` (standard DeepVariant gVCFs) so `AD`/`VAF`/`PL` lengths match the emitted `ALT` list. Extra caller-specific `INFO` tags beyond `END` and non-`.` `ID` fields unused by GLobster genotyping are not stored in `.glst` tiles and are omitted on export, and custom `FILTER` values outside `PASS`/`.`/`RefCall`/`LowQual`/`NoCall` map to `LowQual`.

### Sex Chromosomes, PARs, Haploid Contigs & Filtering

```bash
globster \
  -L gvcfs.txt \
  --sex-map cohort.ped \
  --par-bed par.bed \
  --haploid-contigs chrM \
  --min-qual 20 \
  --min-aq 20 \
  --min-dp 10 \
  --min-call-rate 0.9 \
  -t 32 \
  -o cohort.bcf
```

> **Explicit-only ploidy:** GLobster assumes no genome build, PAR coordinates, or default `chrM`/`MT` haploidy unless explicitly provided via `--sex-map`/`--ped`, `--par-bed`, or `--haploid-contigs`. Native gVCF ploidy is preserved, and when `--sex-map` or `--haploid-contigs` is given, both native haploid records (`0`/`1`/`.`) and DeepVariant sex-aware homozygous diploid records (`0/0`/`1/1`/`./.`) are coerced to haploid, while heterozygous diploid calls (`0/1`, `1/2`, etc.) in configured haploid regions are rejected.

---

## Variant Normalization, `PL` Projection & Output Schema

- **DeepVariant `1.10+` & Legacy gVCFs:** Supports both `GT:GQ:MIN_DP:MED_DP:PL` and `GT:GQ:MIN_DP:PL` reference blocks, mapping `MED_DP` to `FORMAT/DP` on `RefBlock`s when present (while preserving `MIN_DP` in `FORMAT/MIN_DP`), preserving non-zero `PL[0]` and `GQ` on `./.` `<*>` reference blocks, and zeroing `PL` on `./.` variant records whose alleles map solely to `<*>`.
- **In-Memory `--fasta` Left-Alignment & Pure `.glst` Stores:** Passing `--fasta` (plain `.fa` + `.fai` or BGZF `.fa.gz` + `.fai` + `.gzi`) is strongly recommended during merging and `--store` re-merging/appending (incompatible with `--pVCF`). GLobster applies Tan et al. (2015) / `bcftools norm -f` left-alignment and parsimony trimming in memory before site clustering, prunes uncalled candidate `ALT` alleles that block multiallelic TR left-alignment (remapping `AD`/`VAF`/`PL` to the exact submatrix), splits compound-het `1/2` records only when the two called alleles normalize to distinct coordinates (folding non-target concrete `ALT` read depths into `AD[0]` alongside min-marginalizing `PL`), composes disjoint cis-phased same-position collisions (falling back to unphased `1/2` when edits overlap), bridges vacated `RefBlock` intervals to prevent spurious `./.` calls, pads partial-contig `-r`/`-R` 3' ingest boundaries by at least `window_size / 2` (snapped to whole Micro-Windows) while filtering emission to exact unpadded target intervals, and migrates shifted alleles across Micro-Window and batch boundaries (with a 1-window cross-batch lookbehind limit that warns if any record is clamped, plus upfront notes for partial-contig `-r`/`-R` or tiny `--window-size`). `.glst` archives (`--write-store`) are **always written from raw, unmodified input caller records**, preserving verbatim `--write-gvcfs` round-trips and original joint `Number=G` `PL` vectors regardless of `--fasta`. Outputs normalized with `--fasta` record `##GLobster_fasta_norm=true` in the VCF/BCF header. When `--fasta` is omitted in non-`--pVCF` merge modes, GLobster prints a `stderr` recommendation and performs FASTA-free right-trimming/local `REF` extension only.
- **`<*>` `PL` Projection & Normalization:** Projects sample-local diploid and haploid `PL` vectors (`[REF, ALT_1, ..., ALT_m, <*>]`) into the unified cohort allele space `[REF, ALT_1, ..., ALT_K]` via colexicographical indexing (supporting up to 65,533 alternate alleles per site). Uncalled `ALT` alleles are pruned and preserved in `INFO/UNCALLED`, shared right-suffixes are trimmed, mixed SNPs/indels normalize via local `REF` extension, and spanning deletions (`*`) are projected across overlapping downstream sites and window boundaries (including converting hemizygous `1/1` calls under `0/1` upstream deletions to `1/*`, or masking deletion-overlapped samples without local calls to `./.` / `.` with `RNC` `--` / `-` when `--no-spanning-deletions` is enabled).
- **Output Standards:** By default emits **VCF v4.2** (or **BCF v2.2**) with dense `FORMAT/AD`, `VAF`, and `PL` for broad downstream tool compatibility (`GATK`/`htsjdk`, `vcftools`, `bcftools`, `PLINK2`, evaluators). Passing `--local-alleles` explicitly switches output to **VCF v4.5** (`##fileformat=VCFv4.5`) Local Alleles (`FORMAT/LAA`, `LAD`, `LVAF`, `LPL` with `Number=.`/`LR`/`LA`/`LG`), projecting `LPL` directly per sample without quadratic $O(K^2)$ expansion on high-multiallelic sites (and supporting `--pVCF` reads/updates in both same-mode and dense <-> local cross-mode; requires VCF v4.5-aware downstream tools such as `bcftools 1.20+` (`1.24+` recommended), `htslib`/`pysam`, or `PLINK2`). Explicit first-allele `GT` phasing bits and within-sample `FORMAT/PS` consistency are enforced in both modes.
  - **`ID`:** Configurable via `--id-mode` (`allele` default: right-trimmed `<CHROM>_<POS>_<REF>_<ALT>` joined by `;` on multiallelic sites; `none` for `.`; `hash` for deterministic `v_<20 base36>` IDs; `sequential` for 1-based integers `1, 2, 3, ...`)
  - **`FILTER`:** `PASS`, `RefCall`, `LowQual`, `LowDP`, `LowCallRate`, `Homopolymer`
  - **`INFO`:** `DP`, `NS`, `AN`, `AC`, `AF`, `AQ`, `UNCALLED`; plus opt-in `--info` tags (`MAF`, `F_MISSING`, `AC_Hom`, `AC_Het`, `AC_Hemi`, per-ALT `Number=A` `HWE` and `ExcHet`, `AB`, `PASS_AC`, `HP`)
  - **`FORMAT`:** `GT`, `GQ`, `DP`, `MIN_DP`, `AD`, `VAF`, `PL` (or `LAA`, `LAD`, `LVAF`, `LPL` under `--local-alleles`), `FT`, `PS` (emitted on sites with phased calls), and opt-in `RNC` (`--rnc`, `Number=1,Type=String`, emitted only on sites with at least one missing-allele reason: `I` = uncalled input with `DP > 0`, `D` = `DP=0` or masked by `--min-sample-dp`, `Q` = masked by `--min-sample-gq`, `M` = missing locus coverage, `P` = partial multi-base `REF` span coverage, `-` = unrepresentable spanning deletion, `L` = lost unrepresented allele, `C` = ploidy/overlapping variant conflict, `Z` = zero effective ploidy, `.` = called)
  - **Provenance Headers:** Always emits `##GLobster_version` and `##GLobster_config`. Input `##DeepVariant_*` and `##reference` headers are emitted at top level when identical across all samples, or deduplicated into compact `##GLobster_input_profile` summary lines when cohorts are heterogeneous (preserved across `--pVCF` updates).
  - **File Size (`BCF` vs `VCF.gz`):** For compact cohort storage, prefer `--local-alleles` with `.bcf` output. Both `.bcf` and `.vcf.gz` outputs use fast default BGZF `--compression-level 4` (and opt-in `--info ALL` adds extra `INFO` tags), so you can try a higher `--compression-level` (e.g., `6`) and compare sizes if optimizing compressed output size (especially `.vcf.gz`).

---

## Downstream Tools (`bcftools` & Hail)

- **Lossless defaults:** By default, GLobster does not drop sites or mask sample genotypes (`--min-aq 0`, `--min-sample-gq 0`). Site filters such as `--min-aq` apply soft `FILTER` labels (e.g., `LowQual`) rather than removing records. See [Benchmarks](benchmarks.md) for human 1000 Genomes `chr20` soft-QC observations.
- **`bcftools` (`1.24+` recommended):** Use `bcftools 1.24+` with `--local-alleles` (`VCFv4.5`) outputs and `+fill-tags` (`bcftools 1.23` fixed `F_MISSING` `Number=.` in `samtools/bcftools#2442`; `bcftools 1.24` fixed local-allele merging in `samtools/bcftools#2520`).
- **Splitting `--local-alleles` (`VCFv4.5`) records with `bcftools norm -m -any`:** As of `bcftools 1.25`, splitting multiallelic `VCFv4.5` records directly can leave out-of-range `FORMAT/LAA` indices (for example, `LAA=2` on a biallelic split record). Keep records unsplit for depth/likelihood analyses; for GT-only allele statistics, strip non-GT fields first (`bcftools annotate -x INFO,^FORMAT/GT`) before running `bcftools norm -m -any`.
- **FASTA-free mode & `bcftools norm -d exact`:** When `--fasta` is omitted (FASTA-free mode), rare adjacent indel records (`pos` and `pos+1`) can left-align to the same `(POS, REF, ALT)` key under `bcftools norm -f ref.fa` (especially after splitting multiallelics with `-m -any`) with disjoint carriers in each row. Pass `--fasta ref.fa` to `globster` to left-align and merge these up front; if normalizing downstream instead, inspect duplicate normalized keys before passing `-d exact` (which keeps only the first matching record without merging genotypes).
- **Counting biallelic sites with spanning deletions (`*`):** Standard `N_ALT == 1` filters skip biallelic sites whose `ALT` list is `<allele>,*`. Count non-`*` ALT alleles instead, and exclude `*` when evaluating per-allele HWE.
- **Hail (`0.2.x`):** Default `VCFv4.2` outputs import directly with strict `hl.import_vcf(..., array_elements_required=True)`. For `--local-alleles` (`VCFv4.5`) outputs, Hail `0.2.133`'s `htsjdk` parser rejects raw `VCFv4.5` headers, so pass a patched header via `header_file=` without rewriting the VCF:

```bash
# 1. Extract and patch only the VCF header
gzip -dc cohort.v45.vcf.gz | awk '
  /^##fileformat=VCFv4\.5/ { print "##fileformat=VCFv4.2"; next }
  { gsub(/Number=L[ARG],/, "Number=.,"); print }
  /^#CHROM/ { exit }
' > v45_hail_header.vcf
```

```python
# 2. Import directly with header_file=
mt = hl.import_vcf(
    "cohort.v45.vcf.gz",
    force_bgz=True,
    reference_genome="GRCh38",
    header_file="v45_hail_header.vcf",
)
```

Note: `LAA`, `LAD`, `LPL`, and `LVAF` import as typed arrays and `variant_qc` and `split_multi_hts` both succeed, but `hl.split_multi_hts` passes `VCFv4.5` `LAA`-indexed fields through unchanged rather than remapping them per split allele.
