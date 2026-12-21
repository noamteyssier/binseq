# BINSEQ

[![MIT licensed](https://img.shields.io/badge/license-MIT-blue.svg)](./LICENSE.md)
![actions status](https://github.com/noamteyssier/binseq/workflows/CI/badge.svg)
[![Crates.io](https://img.shields.io/crates/d/binseq?color=orange&label=crates.io)](https://crates.io/crates/binseq)
[![docs.rs](https://img.shields.io/docsrs/binseq?color=green&label=docs.rs)](https://docs.rs/binseq/latest/binseq/)

## Overview

BINSEQ is a binary file format family for efficient storage and processing of DNA sequences.
It uses two-bit encoding for nucleotides and is optimized for high-performance parallel processing.

The recommended variant is **CBQ** (`*.cbq`): a columnar, block-compressed format for variable-length records with optional quality scores and headers.
It is lossless by default (native `N` support), compresses well, and decodes fast.
For details on its structure see the [documentation](https://docs.rs/binseq/latest/binseq/cbq/).

Two earlier variants remain readable:

- **BQ** (`*.bq`): fixed-length records without quality scores. Minimal and fast for uniform reads, but lossy: it cannot store qualities, headers or `N` bases. Reading BQ stays supported, but writing it is deprecated since 0.12 and will be removed.
- **VBQ** (`*.vbq`): variable-length records with optional quality scores and headers. Superseded by CBQ, which improves on its compression and decoding speed. Reading VBQ stays supported, but writing it is deprecated since 0.12 and will be removed.

BQ and VBQ store single or paired sequences. CBQ stores any number of segments per record (for example R1, R2 and an index read), and a key-value metadata section such as segment names.

CBQ records can also carry ordered SAM/BAM auxiliary fields shared by their segments.
See the [CBQ tag specification](./docs/cbq-tags.md) for types, validation and storage, and the [`tags` example](./examples/tags.rs) for writing and reading them.

## Compatibility

binseq 0.12 writes CBQ format version 2, which records the codec of every column and lets new codecs be added without another format change.
Version 2 also stores the number of segments per record and an optional metadata section.
binseq 0.12 reads both version 1 and version 2 files.

**binseq 0.11 and earlier cannot open files written by 0.12**, so upgrade readers before writers.
0.12 does not write version 1; if a downstream tool still reads with 0.11, keep writing with binseq 0.11 until that tool upgrades.

## Getting Started

This is a **library** for reading and writing BINSEQ files; for a **command-line interface** see [bqtools](https://github.com/noamteyssier/bqtools).

To get started please refer to our [documentation](https://docs.rs/binseq/latest/binseq/).
The [examples](./examples) are short and run without arguments (`cargo run --example <name>`):

- [`write`](./examples/write.rs): write a CBQ file with several segments per record and metadata
- [`read`](./examples/read.rs): read any BINSEQ file in parallel, in full or over a range of records
- [`filter`](./examples/filter.rs): keep the records that contain a sequence, filtering and compressing on every core
- [`stream`](./examples/stream.rs): read CBQ from a pipe while it is still being written
- [`tags`](./examples/tags.rs): write records with SAM-style tags and read them back by key
- [`encode_fastx`](./examples/encode_fastx.rs): encode FASTQ files (one per segment) to CBQ (needs `-F paraseq`)

For more information about the BINSEQ file family, please refer to our [preprint](https://www.biorxiv.org/content/10.1101/2025.04.08.647863v2).

## Development

Commits are checked with [`prek`](https://github.com/j178/prek), which runs `cargo fmt --check` and `cargo clippy --all-targets --all-features -- -D warnings`.
Register the hooks once per clone:

```bash
uv tool install prek && prek install
```
