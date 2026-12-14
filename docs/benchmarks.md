# Benchmarks

## Human 1000 Genomes (`chr20`, `N=2,507`, Illumina 30x)

### Setup

- **Cohort:** `2,504` NYGC 1000 Genomes 30x samples + GIAB Ashkenazim trio (`HG002`/`HG003`/`HG004`) on `chr20`, called with DeepVariant `1.10.0`.
- **Machine:** GCP `n2-highmem-96` (96 vCPU).
- **Tools:** GLobster (`bedd7c5`), GLnexus `v1.2.7`, PacBio Aardvark `1.3.0` (GIAB `v5.0q` and `v4.2.1` truth sets).

### Runtime, Memory & Accuracy

| Merger & Mode | Wall Time | Peak RAM | Output Size (`.vcf.gz`) | Mean `F_MISSING` | `HG002` `v5.0q` SNV / INDEL Err | `HG002` `v4.2.1` SNV / INDEL Err |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **GLobster `--local-alleles` (`VCFv4.5`)** | **58.9s** | **112.4 GiB** | **20.4 GiB** | **0.0169** | **800 / 1,030** | **343 / 67** |
| **GLobster default (`VCFv4.2`)** | 79.3s | 124.5 GiB | 32.3 GiB | **0.0169** | **800 / 1,030** | **343 / 67** |
| GLnexus `v1.2.7` (`DeepVariant_unfiltered`) | 3,315.9s | 573.8 GiB | 20.6 GiB | 0.0275 | 925 / 1,524 | 352 / 111 |
| GLnexus `v1.2.7` (`DeepVariantWGS`) | 2,988.8s | 572.1 GiB | 19.2 GiB | 0.0174 | 959 / 1,571 | 358 / 119 |

- **Speed & memory:** Under `--local-alleles`, GLobster was `56.3x` faster (`58.9s` vs `3,315.9s`) and used `5.1x` less peak RAM (`112.4` vs `573.8 GiB`) than GLnexus `DeepVariant_unfiltered`, with comparable output size (`20.4` vs `20.6 GiB`).
- **Accuracy:** GLobster matched single-sample DeepVariant `1.10.0` exactly (`0` differences between `VCFv4.2` and `VCFv4.5`). Over `80%` of the error reduction vs GLnexus occurred in tandem repeats and homopolymers (`AllTR_and_HP`: `-21.5%` SNV and `-32.7%` INDEL errors on `v5.0q`), where spanning deletions (`*`) and no 31-ALT allele cap avoid bubble-collapse false negatives.

### Soft-QC Observations (Human Illumina `chr20`)

These observations are specific to the `N=2,507` human Illumina `chr20` cohort above (not universal defaults across species, instruments, or downstream tasks):

- **Site-level `--min-aq 10` (`FILTER=LowQual`):** Removed most low-QUAL pericentromeric `AC=2` noise (`AC=2` SNP Ti/Tv `1.45 -> 2.13`, mean `F_MISSING` `0.0169 -> 0.0125`, Mendelian violations `3.38% -> 2.88%`) with minor `HG002` error change (`+4` SNV / `+5` INDEL on `v5.0q`; `+1` / `0` on `v4.2.1`). On small trios (`N=3`), `AQ >= 10` dropped sensitivity noticeably, supporting lossless defaults (`--min-aq 0`).
- **Blanket genotype `GQ` masking (`GQ < 10` or `GQ < 20`, on top of `AQ >= 10`):** Substantially increased `HG002` `v5.0q` errors (`+51%` to `+219%` vs `AQ >= 10` on `N=2,507`, with similar regressions on Illumina, PacBio HiFi, and ONT `N=3` trios).
- **Hard `ExcHet < 1e-6` filtering (on top of `AQ >= 10`):** Added `847` `v5.0q` INDEL errors (`+835` FN, `+12` FP; mostly in tandem repeats and homopolymers) while barely reducing pericentromeric HWE violations.
