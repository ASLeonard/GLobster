# Installation

## Prerequisites

- **Rust toolchain supporting Rust 2024 edition** (`rustc >= 1.89`).

## Build from Source

Standard release build (compiles a portable baseline binary for the target architecture, NOT the current host CPU, so it is safe to build and run across heterogeneous login and compute nodes):

```bash
git clone https://github.com/ASLeonard/GLobster.git
cd GLobster
cargo build --release
```

The compiled binary is written to `target/release/globster`.

For single-microarchitecture or local source builds targeting the current host CPU:

```bash
RUSTFLAGS="-C target-cpu=native" cargo build --release
```

## Portable x86-64-v3 (AVX2) Cross-Builds

On HPC clusters with heterogeneous compute nodes (e.g. Intel Haswell+ and AMD Zen 1+ through Zen 4), building with `x86-64-v3` enables AVX2/BMI2/FMA instructions without AVX-512 assumptions that can trigger `Illegal instruction` on non-AVX-512 nodes, while keeping host build scripts and proc-macros portable for the login node. Use the `build-x86-v3` Cargo alias configured in [`.cargo/config.toml`](../.cargo/config.toml):

```bash
cargo build-x86-v3
```

This runs `cargo build --release --target x86_64-unknown-linux-gnu` with `-C target-cpu=x86-64-v3` applied strictly to the target binary, writing the resulting binary to `target/x86_64-unknown-linux-gnu/release/globster`.

> **HPC / Parallel Filesystem Staging:** When running on Lustre, GPFS, or NFS, copy the `globster` binary onto node-local storage (`$TMPDIR` or `/tmp`) in your batch script before launching to prevent executable `.text` page eviction under heavy I/O — see [Memory & I/O Architecture](memory-and-io.md#4-linux-page-cache-hygiene--hpc--lustre-tuning).

## Install Locally

To install `globster` into `~/.cargo/bin`:

```bash
cargo install --path .
```

## Verification

Run the full unit and integration test suite:

```bash
cargo test
```
