# GLobster — Architecture & Implementation Plan

`GLobster` is a high-throughput, memory-bounded Rust tool for merging single-sample **DeepVariant gVCFs** (with `<*>` reference-confidence blocks) into a squared-off population VCF/BCF (pVCF).

---

## 1. Design Goals & Scope

1. **Tuned Strictly for Indexed DeepVariant gVCFs**
   - Requires `.g.vcf.gz` (or `.bcf`) inputs accompanied by `.tbi` or `.csi` indexes.
   - Exploits DeepVariant's fixed record schema (`RefBlock` with `ALT=<*>` and `END`; `VariantRecord` with trailing `<*>`) to use compact, zero-allocation binary layouts instead of generic VCF key-value maps.
2. **Accurate `PL` / `GL` Propagation Over Genotype Revision**
   - Focuses on exact projection of Phred-scaled genotype likelihoods (`PL`) from sample-local alleles `[REF, ALT_1, ..., ALT_m, <*>]` into the unified cohort allele list `[REF, ALT_1, ..., ALT_K]`.
   - Preserves sample-called `GT` indices without re-calling or heuristic filtering, leaving downstream phasing, imputation, and filtering to dedicated tools (`bcftools`, Beagle, GLIMPSE, Hail).
   - Keeps `FORMAT` tag aggregation (`DP`/`MIN_DP`, `AD`, `GQ`, `VAF`) modular so field-specific rules can be refined independently.
3. **Scale to 1,000+ Whole-Genome Samples & High Core Counts (64–256+ Cores)**
   - Eliminates the need for users to manually shard inputs by chromosome and `bcftools concat` outputs.
   - Bounds both peak RAM and scratch disk usage to a single **Macro-Region** (e.g., 20–50 Mb) at a time, regardless of genome size or cohort scale.
   - Avoids OS file-descriptor exhaustion (`ulimit -n`) even when merging thousands of samples.

---

## 2. System Architecture

```mermaid
flowchart TD
    Startup["1. Startup: Load .tbi/.csi Indexes into RAM\nBuild Contig & Macro-Region Schedule (e.g. 30 Mb chunks)"] --> MacroLoop

    subgraph MacroLoop["2. Macro-Region Pipeline (30 Mb per iteration, 300 x 100 kb Micro-Windows)"]
        direction LR
        Ingest["Parallel Sample Ingest (Rayon)\npread exact BGZF byte range ->\nParse DV records -> Clamp window boundaries"] --> SKV[("Region-Scoped SurrealKV\nKey: (contig, win, sample)\nVal: PackedWindowBuffer")]
        SKV --> Unify["Parallel Micro-Window Merge (Rayon)\nPrefix scan (contig, win, 0..N) ->\nUnify alleles -> Remap PL & FORMAT tags"]
        Unify --> BGZF["Worker-Local BGZF Compression\nFormat VCF/BCF + compress 100 kb window\ninto independent BGZF blocks"]
    end

    BGZF --> Writer["3. Ordered Stream Appender\nWrite pre-compressed BGZF buffers in genomic order\nReset SurrealKV region store before next Macro-Region"]
```

### Pillar 1: In-Memory Index Table & Stateless `pread` I/O
- **Index Preloading**: A human WGS `.tbi` index is ~120 KB (~120 MB total for 1,000 samples). At startup, `GLobster` loads virtual-offset tables for all samples into memory and closes all index file descriptors.
- **Bounded File Descriptors**: During each 30 Mb Macro-Region, worker threads look up the exact compressed BGZF byte range `[c_start .. c_end]` (~10–15 MB) for a sample, open the `.g.vcf.gz`, read the contiguous slice via stateless positional reads (`pread`), and close the file. With $T$ threads, at most $T$ file descriptors are open simultaneously across any cohort size $N$.
- **Automatic Spanning-Block Retrieval**: Because Tabix/CSI bins index records by `[POS, INFO/END]`, querying `[macro_start, macro_end]` automatically retrieves upstream `RefBlock`s (`<*>`) or deletions whose `END` extends into the region.

### Pillar 2: DeepVariant Compact Binary Schema
Every record in a DeepVariant gVCF maps to one of two compact structures inside a sample's 100 kb `PackedWindowBuffer`:
- **`RefBlock` (16 bytes, `#[repr(C)]`)**:
  - `start: u32`, `end: u32`, `min_dp: u16`, `pl_01: u16`, `pl_11: u16`, `gq: u8`, `flags: u8` (e.g., `./.` vs `0/0`).
- **`VariantRecord` (Variable-length packed binary)**:
  - `pos: u32`, `qual: f32`, `ref_allele: SmallBytes`, `alt_alleles: SmallVec<[SmallBytes; 2]>` (excluding the implicit trailing `<*>`), `gt: [u8; 2]`, `gq: u8`, `dp: u16`, `ad: SmallVec<[u16; 3]>`, `vaf: SmallVec<[f32; 2]>`, `pl: SmallVec<[u16; 6]>`.

### Pillar 3: Region-Scoped `SurrealKV` Staging Engine
Instead of GLnexus's whole-genome RocksDB database:
- **Pure-Rust `SurrealKV` Backend**: Uses an arena-allocated concurrent Adaptive Radix Tree (`vart`) memtable and WiscKey-style value-log separation (preventing LSM compaction from rewriting record payloads).
- **Window-Packed Granularity**: Writes **one KV entry per sample per 100 kb Micro-Window** rather than one entry per variant:
  - **Key (10 bytes, big-endian)**: `[contig_id: u16, window_id: u32, sample_id: u32]`
  - **Value**: `PackedWindowBuffer` (optionally LZ4-compressed) containing all `RefBlock`s and `VariantRecord`s for that sample in that 100 kb window.
- **Self-Contained Micro-Windows (Boundary Clamping)**: Any `RefBlock` or spanning deletion crossing a 100 kb boundary is clamped and duplicated into the next window's buffer during ingestion so every 100 kb window can be genotyped independently in parallel.
- **Region Reset**: Once a 30 Mb Macro-Region is genotyped and written out, its `SurrealKV` state is dropped/reset, capping scratch disk usage at a few gigabytes.

### Pillar 4: Exact `PL` Projection & Two-Pointer `RefBlock` Interpolation
Within each 100 kb Micro-Window:
1. **Cohort Site Discovery & Local `REF` Normalization**:
   - Collect all positions where at least one sample has a `VariantRecord`.
   - At positions with mixed SNPs and indels, determine the longest `REF` allele at that coordinate and right-pad shorter sample alleles using the trailing bases of the longest local `REF` (requiring no external FASTA).
   - Build the unified cohort allele list $\mathcal{A}^{\text{cohort}} = [\text{REF}, \text{ALT}_1, \dots, \text{ALT}_K]$.
2. **Two-Pointer Sample Sweep**:
   - For each sample $s \in [0..N)$, advance a forward cursor through sample $s$'s sorted `RefBlock`s and `VariantRecord`s against the window's sorted cohort variant sites.
   - When a cohort site has a multi-base `REF` (e.g., a deletion spanning `[pos .. pos + ref_len - 1]`) and sample $s$ is covered by multiple `RefBlock`s across that span, aggregate conservatively across overlapping blocks:
     $$\text{GQ} = \min_b \text{GQ}_b, \quad \text{DP} = \min_b \text{MIN\_DP}_b, \quad \text{PL}(0/\texttt{<*>}) = \min_b \text{PL}_b(0/\texttt{<*>}), \quad \text{PL}(\texttt{<*>}/\texttt{<*>}) = \min_b \text{PL}_b(\texttt{<*>}/\texttt{<*>})$$
3. **Colexicographical `PL` Remapping**:
   - Map each cohort allele $c \in \{0, \dots, K\}$ to sample $s$'s local allele index `map_s[c]` (`0` for `REF`, $1..=m_s$ for a matching called `ALT`, or $m_s + 1$ for `<*>` if unobserved in sample $s$).
   - Populate cohort `PL` for every diploid pair $0 \le j \le k \le K$ at index $\text{idx}(j, k) = \frac{k(k+1)}{2} + j$:
     $$\text{PL}^{\text{cohort}}_s(\text{idx}(j, k)) = \text{PL}^{(s)}\!\left(\frac{v(v+1)}{2} + u\right), \quad u = \min(\text{map}_s[j], \text{map}_s[k]),\; v = \max(\text{map}_s[j], \text{map}_s[k])$$

### Pillar 5: Parallel BGZF Compression, Zero-Copy Concatenation & On-the-Fly Indexing
- Worker threads encode their assigned 100 kb Micro-Window from columnar `SampleColumns` (SoA) records into either VCF v4.5 text (`.vcf.gz` / `.vcf`) or binary BCF v2.2 records (`.bcf`), compress the buffer into valid RFC 1952 BGZF blocks on the worker thread, and record each site's worker-local BGZF `VirtualPosition` span.
- Output format (`OutputFormat::VcfText`, `OutputFormat::VcfBgzf`, `OutputFormat::Bcf`) is automatically detected by `CohortVcfWriter` from the output path extension (`.bcf` vs `.vcf.gz`/`.bgz` vs `.vcf`).
- The ordered writer thread receives compressed `EncodedWindowChunk`s in window sequence, shifts each site's local virtual position by the running compressed file byte offset (`shift_virtual_position`), feeds the global `Chunk` into a Tabix (`.tbi`) or CSI (`.csi`) indexer on the fly (automatically using `.bcf.csi` for `.bcf`), and appends the pre-compressed bytes directly to the output file with `write_all()`.

---

## 3. Crate Layout

```text
GLobster/
├── Cargo.toml
├── PLAN.md
└── src/
    ├── main.rs          # CLI (clap) & high-level Macro-Region pipeline coordinator
    ├── schema.rs        # RefBlock, VariantRecord, PackedWindowBuffer & binary codec
    ├── pl.rs            # Allele normalization, <*>-aware PL projection & multi-block aggregation
    ├── parser.rs        # Zero-alloc DeepVariant gVCF record parser
    ├── index.rs         # In-memory .tbi/.csi loader & stateless BGZF byte-range reader
    ├── store.rs         # SurrealKV region store, 10-byte key encoding & boundary clamping
    ├── unifier.rs       # Micro-window cohort site discovery & allele unification
    ├── genotyper.rs     # Two-pointer sample sweep & modular FORMAT tag aggregator
    └── writer.rs        # Parallel BGZF block compressor & ordered stream writer
```

