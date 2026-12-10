# Installation

## Prerequisites

- **Rust toolchain supporting Rust 2024 edition** (`rustc >= 1.89`).

## Build from Source

Standard release build (on `x86_64` Linux/macOS targets, [`.cargo/config.toml`](../.cargo/config.toml) enables **`x86-64-v3`** — AVX2/BMI2/FMA, supported by Intel Haswell+ and AMD Zen 1+–Zen 4 without AVX-512 assumptions; on `aarch64`, it uses the native baseline):

```bash
git clone https://github.com/ASLeonard/GLobster.git
cd GLobster
cargo build --release
```

The compiled binary is written to `target/release/globster`.

For single-microarchitecture or local source builds targeting the current host CPU (including AVX-512 on Zen 4 / modern Intel):

```bash
RUSTFLAGS="-C target-cpu=native" cargo build --release
```

## Baseline Fallback (`x86_64` Without AVX2)

If you need a pre-AVX2 `x86_64` baseline binary (SSE2-only, e.g. for legacy pre-2013 nodes), use the `build-portable` Cargo alias configured in [`.cargo/config.toml`](../.cargo/config.toml):

```bash
cargo build-portable
```

This runs `cargo build --release` with the `x86-64-v3` target `rustflags` cleared, writing the baseline binary to `target/release/globster`.

> **HPC / Parallel Filesystem Staging:** When running on Lustre, GPFS, or NFS, copy the `globster` binary onto node-local storage (`$TMPDIR` or `/tmp`) in your batch script before launching to prevent executable `.text` page eviction under heavy I/O — see [Memory & I/O Architecture](memory-and-io.md#4-linux-page-cache-hygiene--hpc--lustre-tuning).

## Install Locally

To install `globster` into `~/.cargo/bin`:

```bash
cargo install --path .
```

## Docker

Tagged `linux/amd64` (`x86-64-v3`, AVX2+) release images are published to GitHub Container Registry (`ghcr.io/asleonard/globster`) on `v*` releases:

```bash
docker pull ghcr.io/asleonard/globster:latest
docker run --rm -v "$PWD:/data" -w /data ghcr.io/asleonard/globster:latest \
  globster -L gvcfs.txt -t 8 -o cohort.bcf
```

Entries in `gvcfs.txt` must use container-visible paths (for example, paths relative to `$PWD` or under `/data/...`; host absolute paths outside the mount are not visible inside the container).

To build the image locally from source (pass `--build-arg BUILD_PORTABLE=1` for pre-AVX2 `x86_64` CPUs):

```bash
docker build -t globster:local .
docker run --rm globster:local globster --version
```

The image omits `ENTRYPOINT` so workflow engines (Nextflow, WDL, Snakemake) can invoke `globster` inside shell task scripts directly.

## Verification

Run the full unit and integration test suite:

```bash
cargo test
```
