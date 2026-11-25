# Installation

## Prerequisites

- **Rust toolchain supporting Rust 2024 edition** (`rustc >= 1.85`).

## Build from Source

Standard release build (compiles for the current host CPU; safe to build and run across heterogeneous login/compute nodes):

```bash
git clone https://github.com/ASLeonard/GLobster.git
cd GLobster
cargo build --release
```

The compiled binary is written to `target/release/globster`.

## Cross-Building for AMD Zen 4 (AVX-512)

On HPC clusters where the login node is older Intel hardware and compute nodes are **AMD Zen 4**, building natively for `znver4` on the login node can trigger `Illegal instruction` inside proc-macros or `build.rs`. Use the `build-zen4` Cargo alias configured in [`.cargo/config.toml`](../.cargo/config.toml):

```bash
cargo build-zen4
```

This runs `cargo build --profile zen4 --target x86_64-unknown-linux-gnu` with `-C target-cpu=znver4` applied strictly to the target binary while keeping host build scripts and proc-macros portable for the login node. The resulting binary is at `target/x86_64-unknown-linux-gnu/zen4/globster`.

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
