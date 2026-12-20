//! # CBQ Format
//!
//! CBQ is the recommended BINSEQ variant: a binary format built around blocked
//! columnar storage, optimized for storage efficiency and parallel processing.
//!
//! ## Overview
//!
//! Records are grouped into blocks; within each block every record attribute
//! (lengths, sequences, quality scores, headers, flags, tags) is stored as a separate
//! column, and each column is compressed independently with its own codec. Compared to the
//! row-based VBQ this gives better compression ratios, faster reads
//! (pay-per-use decompression), and simpler record parsing.
//!
//! Sequences are two-bit encoded and lossless by default: the positions of
//! non-`ACGT` bytes are tracked in an Elias-Fano encoded column. When any such
//! byte differs from `N`, the NChar column preserves the original bytes. Lowercase
//! (soft-masked) runs are kept as the Elias-Fano encoded positions where the case changes.
//!
//! ## Usage
//!
//! Write CBQ files through [`crate::BinseqWriterBuilder`]
//! (or [`ColumnarBlockWriter`](crate::cbq::ColumnarBlockWriter) directly), and read
//! them with [`MmapReader`](crate::cbq::MmapReader) via the
//! [`crate::ParallelProcessor`] trait — see the crate-level example.
//!
//! ## File Structure
//!
//! A CBQ file consists of a [`FileHeader`](crate::cbq::FileHeader), an optional
//! [`Metadata`](crate::cbq::Metadata) section of key-value strings, then record
//! blocks and an embedded [`Index`](crate::cbq::Index). Each record block is a
//! [`BlockHeader`](crate::cbq::BlockHeader) with block metadata followed by a
//! [`ColumnarBlock`](crate::cbq::ColumnarBlock) of data. The
//! [`IndexHeader`](crate::cbq::IndexHeader) and [`IndexFooter`](crate::cbq::IndexFooter)
//! locate the index for memory-mapped reading; the index header carries an xxh3-64
//! checksum of the compressed index. The file header records the library that wrote the
//! file ([`FileHeader::writer`](crate::cbq::FileHeader::writer)); each zstd column records
//! its level ([`Column::codec_param`](crate::cbq::Column::codec_param)).
//!
//! ```text
//! ┌───────────────────┐
//! │    File Header    │ 64 bytes
//! ├───────────────────┤
//! │     Metadata      │ FileHeader::metadata_len bytes (0 if none)
//! ├───────────────────┤
//! │   Block Header    │ 40 + 32 bytes per column
//! ├───────────────────┤
//! │                   │
//! │   Block Records   │ Variable size
//! │                   │
//! ├───────────────────┤
//! │       ...         │ More blocks
//! ├───────────────────┤
//! │    Index Header   │ 32 bytes (24 in version 1, without the checksum)
//! ├───────────────────┤
//! │ Compressed Index  │ Variable size
//! ├───────────────────┤
//! │    Index Footer   │ 16 bytes
//! └───────────────────┘
//! ```
//!
//! ## Block Format
//!
//! Each block is a [`BlockHeader`](crate::cbq::BlockHeader) followed by the stored bytes of
//! its columns. The header carries a column directory: one entry per column naming its
//! [`Attribute`](crate::cbq::Attribute) (what the bytes mean) and
//! [`Codec`](crate::cbq::Codec) (how to read them), with its stored and decoded sizes and
//! an xxh3-64 checksum of its stored bytes. The header has its own checksum.
//!
//! ```text
//! [BlockHeader | directory][col 1][col 2]...[BlockHeader | directory][col 1]...
//! ```
//!
//! Columns appear in ascending attribute order, at most once each; an attribute the file
//! does not store has no column. The codec is chosen per column per block, so a reader
//! follows the directory and never needs writer settings; a writer picks codecs with a
//! [`CodecPolicy`](crate::cbq::CodecPolicy) per attribute (by default zstd, and for quality
//! scores whichever of zstd and the phrase codec is smaller on its first block, for headers
//! the name tokenizer, and for tags [`Codec::TagCols`](crate::cbq::Codec::TagCols)). Attributes:
//!
//! 1. `SeqLen` - sequence lengths
//! 2. `Seq` - sequence data (2-bit encoded)
//! 3. `NPos` - Elias-Fano encoded positions of non-`ACGT` bytes such as N's (only if the block has any)
//! 4. `Flags` - flags (optional)
//! 5. `Headers` - header lengths followed by the headers (optional)
//! 6. `Quality` - quality scores (optional)
//! 7. `NChar` - the original byte at each `NPos` position (only if any of them isn't `N`)
//! 8. `Tags` - per-record tags as SAM/BAM aux bytes (only if any record in the block has tags)
//! 9. `Mask` - Elias-Fano encoded positions where the sequence switches between upper and
//!    lowercase, starting uppercase (only if the block has any lowercase)
//!
//! Each record has the same number of segments (a read, its mate, index reads), set in the
//! file header ([`FileHeader::num_segments`](crate::cbq::FileHeader::num_segments)). The
//! per-sequence columns (`SeqLen`, `Seq`, `NPos`, `Headers`, `Quality`) hold every segment
//! of a record in order, so record `r`'s segment `i` is entry `r * num_segments + i`;
//! `Flags` and `Tags` have one entry per record. See the
//! [tag specification](https://github.com/noamteyssier/binseq/blob/main/docs/cbq-tags.md)
//! for the auxiliary field layout and the TagCols codec.
//!
//! Version 1 files (seven fixed zstd columns, no checksums) remain readable.

mod core;
mod read;
mod write;

pub use core::{
    AUTO_MIN_ZSTD_SAVING, Attribute, AttributeSet, BlockHeader, BlockRange, Codec, CodecPolicy,
    Column, ColumnarBlock, FileHeader, FileHeaderBuilder, Index, IndexFooter, IndexHeader,
    MAX_METADATA_LEN, Metadata, PhraseMethod, RefRecord, RefRecordIter,
};
#[cfg(fuzzing)]
#[doc(hidden)]
pub use core::{fuzz_name_tok_decode, fuzz_tag_cols_decode};
pub use read::{BlockRef, MmapReader, Reader};
pub use write::{ColumnarBlockWriter, DeferredTurn};

/// The magic number for CBQ files.
pub const FILE_MAGIC: &[u8; 7] = b"CBQFILE";

/// The magic number for CBQ blocks.
pub const BLOCK_MAGIC: &[u8; 3] = b"BLK";

/// The magic number for CBQ index files.
pub const INDEX_MAGIC: &[u8; 8] = b"CBQINDEX";

/// The current file version.
pub const FILE_VERSION: u8 = 2;

/// The current block version.
pub const BLOCK_VERSION: u8 = 2;

/// The default block size.
pub const DEFAULT_BLOCK_SIZE: u64 = 1024 * 1024;

/// The default limit readers place on a file's `block_size` (4 GiB), which bounds the
/// memory decoding a block may take. Raise it with
/// [`MmapReader::with_max_block_size`] or [`Reader::with_max_block_size`];
/// `u64::MAX` removes it for trusted input. Writers have no limit.
pub const DEFAULT_MAX_BLOCK_SIZE: u64 = 4 << 30;

/// The default compression level.
pub const DEFAULT_COMPRESSION_LEVEL: i32 = 0;
