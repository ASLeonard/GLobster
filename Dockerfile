# Multi-stage build for GLobster (DeepVariant gVCF to population VCF/BCF merger).
# Set --build-arg BUILD_PORTABLE=1 for pre-AVX2 x86_64 CPUs (clears target rustflags).
FROM rust:1-bookworm AS builder

ARG BUILD_PORTABLE=0
WORKDIR /src

COPY .cargo .cargo
COPY Cargo.toml Cargo.lock README.md ./
COPY src src

RUN if [ "${BUILD_PORTABLE}" = "1" ]; then \
      RUSTFLAGS="" cargo build --locked --release; \
    else \
      cargo build --locked --release; \
    fi \
    && strip target/release/globster

FROM debian:bookworm-slim

# procps provides `ps` for Nextflow/cloud workflow resource tracing.
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /src/target/release/globster /usr/local/bin/globster

LABEL org.opencontainers.image.source="https://github.com/ASLeonard/GLobster" \
      org.opencontainers.image.description="Fast, low-memory DeepVariant gVCF to population VCF/BCF merger" \
      org.opencontainers.image.licenses="MIT"

# Omit ENTRYPOINT so workflow engines (Nextflow, WDL, Snakemake) can run shell scripts directly.
CMD ["globster", "--help"]
