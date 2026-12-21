# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

> **Upgrade readers first.** binseq 0.11 and earlier cannot open CBQ files written by 0.12 (they fail cleanly with `UnsupportedFileVersion`). 0.12 reads both v1 and v2 files but only writes v2; if a downstream tool still reads with 0.11, pin binseq 0.11 for the writer too.

### Fixed

- CBQ streaming readers apply changes to selective decoding and fallback qualities at the next block boundary. Changing settings between records no longer invalidates the current block.
- CBQ parallel range reads skip empty intersections, including the block starting at the exclusive end of a range.
- VBQ parallel reads use the reader's default quality score (`set_default_quality_score`) for records without qualities; they always used `?`.
- Truncated or corrupted VBQ files are read as errors (`ReadError::FileTruncation`) instead of panicking or aborting: files shorter than the header, a bad index, record lengths that run past their block, and a corrupt block size (no longer reserved up front when decompressing).

### Changed

- **Records are made of segments** (a read, its mate, an index read) instead of a fixed primary/extended pair. VBQ and BQ files are unchanged; CBQ files can hold any number of segments (see below).
  - `BinseqRecord` now requires `num_segments`, `seg_seq(i)`, `seg_qual(i)` and `seg_header(i)` (plus `index` and `flag`); `seg_len(i)`, `segment(i)`, `segments()` and `has_quality` are provided. Sequences are always ASCII. `bitsize`, `sbuf` and `xbuf` leave the trait (CBQ could not implement them): packed access remains as methods on `bq::RefRecord` and `vbq::RefRecord`. `bq::RefRecord` (from `bq::MmapReader::get` and `bq::StreamReader`) no longer implements `BinseqRecord`.
  - `SequencingRecord` holds segments instead of `s_`/`x_` fields: `SequencingRecord::new().segment(SequencingSegment::new(seq).qual(q).header(h)).flag(f)` (`opt_qual`/`opt_header` take an `Option`) stores up to `MAX_INLINE_SEGMENTS` (8) segments in the record, and `SequencingRecord::from_segments(&segments, flag)` borrows a slice of any length. `SequencingRecordBuilder` is removed.
  - Writers check a record completely before writing any of it. A record needs at least as many segments as the writer writes (extra segments are ignored, as before) and each needs a header and qualities if the writer stores them. Errors: the new `WriteError::SegmentCount` replaces `ConfigurationMismatch { attribute: "paired" }`, the `ConfigurationMismatch` attributes are now `"flag"`, `"header"` and `"qualities"`, and `WriteError::MissingSequence` is removed.
  - VBQ blocks are always decoded when read (`vbq::MmapReader::set_decode_block` and `BinseqReader::set_decode_block` are removed), so every VBQ record has its sequence.
- **CBQ format version 2** (`cbq::FILE_VERSION` and `cbq::BLOCK_VERSION` are now 2); version 1 files remain readable, new files are always version 2
  - the fixed seven-column block header is replaced by a column directory: each column records its `cbq::Attribute`, its `cbq::Codec`, stored and decoded sizes, and an xxh3-64 checksum of its stored bytes;
  - the codec is chosen per column per block, so new codecs can be added without another format change;
  - header lengths are part of the `Headers` column (no separate header-length column);
  - columns that zstd does not shrink are written uncompressed (`Codec::Stored`); under the default `CodecPolicy::Auto`, so are columns zstd shrinks by less than `cbq::AUTO_MIN_ZSTD_SAVING` (8%). In practice this is the packed sequence of short-read data whose bases barely compress: those files grow by up to ~4% and decode 10-22% faster.
- **`cbq::BlockHeader` is no longer `Pod`**
  - it is variable-length on disk: use `encoded_len()`, not `size_of::<BlockHeader>()`;
  - `from_bytes` accepts a slice that may extend past the header;
  - columns are inspected with `get(Attribute)` / `columns()` (new `cbq::Column`).
- **CBQ v2 files store a segment count** (1 to 255 segments per record, the same for every record): the first configuration byte of the file header holds it and the paired presence bit is no longer used. A v2 header with zero segments, nonzero reserved bytes or an unknown presence bit is rejected. `cbq::FileHeaderBuilder::segments(n)` and `BinseqWriterBuilder::segments(n)` set it; `paired(true)` is `segments(2)` (and `paired` is deprecated). BQ and VBQ store at most 2 (new `WriteError::UnsupportedSegments`). The header name tokenizer covers 1 or 2 segments; with more, header columns fall back to zstd. CBQ v2 files written by earlier 0.12 development builds are not readable.
- **`compression_level` is no longer stored in the CBQ file header**: in v2 files the segment count takes its first byte and the rest are reserved (must be zero). Each zstd column records its level in the column entry instead (`cbq::Column::codec_param()`, informational; decoding never reads it). The level is a writer setting (`ColumnarBlockWriter::set_compression_level`, `BinseqWriterBuilder::compression_level`); `cbq::FileHeaderBuilder::compression_level` is removed, and `cbq::FileHeader::compression_level` is replaced by `v1_compression_level()` for v1 files.
- The CBQ file header's reserved bytes now hold the writer string (see Added). The v2 index header carries an xxh3-64 checksum of the index.
- **CBQ readers cap a file's `block_size` at 4 GiB by default** (`cbq::DEFAULT_MAX_BLOCK_SIZE`): larger files fail with `CbqError::BlockSizeExceedsLimit`; raise it with `MmapReader::with_max_block_size` / `Reader::with_max_block_size` (`u64::MAX` = unlimited). The writer has no cap. Each CBQ record now counts 8 bytes of overhead against `block_size`, so blocks of very short records hold slightly fewer records.
- `cbq::Index::from_block_headers` takes the offset of the first block, and `cbq::Index::load` takes the file header instead of its version (blocks start after the metadata section).
- `ColumnarBlock::decompress_columns` and `ColumnarBlock::decompress_from_bytes` share one decoder; `read_from` now only reads the block's bytes.
- **MSRV is now Rust 1.98** (for `core::fmt::NumBuffer`). The `itoa` dependency is removed: record indices are formatted with `u64::format_into`/`usize::format_into`.
- CBQ records in files that store headers no longer format their record index on every record (it only stands in for missing headers): decode about 3% faster single-threaded.
- **`cbq::Reader` (streaming) API reworked**: `next_block()` returns a decoded `cbq::BlockRef` (`header()`, `num_records()`, `records()` with stream-global record indices), `next_record()` reads one record at a time, and the index is read and checked automatically at the end of the stream (`index()`). The `block` field and `read_block` / `read_index` are no longer public.
- **A CBQ stream that ends without its index is an error** (new `CbqError::Truncated`), including one cut at a block boundary, which previously read as a shorter complete file. `cbq::Reader::allow_truncated(true)` reads the complete blocks of such a stream instead.
- `cbq::ColumnarBlockWriter::flush` now also flushes the inner writer, and `finish` flushes it after writing the index.
- **`BinseqReader::num_records()` returns `Result<Option<usize>>`**: `None` for a stream, whose record count is unknown until it has been read.
- `cbq::MmapReader` parallel processing hands blocks out to threads one at a time instead of as fixed contiguous ranges, so slower threads (e.g. SMT siblings) no longer finish last (decode 4-8% faster at 4-16 threads).

### Added

- **CBQ keeps lowercase** (`cbq::Attribute::Mask`, id 8): soft-masked sequence (genomes, contigs) now reads back with its case. The column stores the positions where the sequence switches case as Elias-Fano, about 10 bits per switch (1.3–1.9% of the 2-bit sequence on soft-masked human, mouse, fly and Arabidopsis assemblies). It is written only in blocks with lowercase, so read files are unchanged. Readers without it, and v1 files, return uppercase as before. Decoding `Seq` pulls it in.
- **CBQ per-record tags** in the SAM/BAM aux encoding (`key[2] type value`, types `AcCsSiIfZHB`), so tags from a BAM or unaligned CRAM record are written as-is and read back byte for byte. Write them with `SequencingRecord::tags(bytes)` (build bytes with `TagBuf`, or pass a BAM record's aux bytes); read them with `BinseqRecord::tags()`, which returns `Tags` (`iter()`, `get(b"CB")`, `as_bytes()`; values are `TagValue`/`TagArray`). Tags are checked when pushed (`Error::MalformedTags`: truncated entries, bad keys or types, a key twice in a record) and when a block is decoded, so reading them never fails. BQ and VBQ store no tags: their writers reject a record with tags (`WriteError::ConfigurationMismatch { attribute: "tags" }`) and their records read none.
  - New attribute `cbq::Attribute::Tags` (id 7), written only in blocks where some record has tags; no file header change, and earlier 0.12 readers skip the column. `AttributeSet` decodes tags alone, e.g. to filter on a barcode without decoding sequence.
  - New codec `cbq::Codec::TagCols` (id 4, the `Auto` default for tags): tags split CRAM-style into one stream per key and type plus a per-record tag line, each stream coded with the smallest of zstd, byte planes or deltas (numbers), the phrase codec, or the name tokenizer (strings). On 10x, Kinnex single-cell and Revio HiFi BAM prefixes, tags take 27%, 33% and 9% less than zstd over the row-wise bytes. The first block that compresses a stream determines its codec candidates for later blocks, so tags cost about 1.5x zstd's encode time; `settle_codec_policies` also settles and freezes them for parallel writes.
  - `TagIter::as_bytes()` returns the aux bytes not yet read, so the bytes `next` consumes are one entry exactly as stored (integer width included).

- `Segment`, a view of one segment of a record (`seq`, `qual`, `header`, `len`, `index`), from `BinseqRecord::segment(i)` and `segments()`.
- `WriteError::TooManySegments`: a record built with `segment` holds at most 8 segments (use `from_segments` for more).
- `WriteError::QualityLength`: a segment's qualities must be as long as its sequence. Writers used not to check this.
- `num_segments()` on `cbq::FileHeader`, `cbq::MmapReader`, `BinseqReader` and `BinseqWriter`.
- **Metadata section in CBQ files**: key-value UTF-8 strings written once after the file header (`cbq::Metadata`, at most `cbq::MAX_METADATA_LEN` = 16 MiB, with an xxh3-64 checksum). Keys are unique and keep their order; the library gives no key a special meaning (segment names, sample, command line...). Header bytes 20..24 hold the section's length (`cbq::FileHeader::metadata_len()`, `data_start()`). Write it with `BinseqWriterBuilder::metadata(key, value)` or `ColumnarBlockWriter::with_metadata`; read it with `metadata()` on `cbq::MmapReader`, `cbq::Reader` and `BinseqReader` (`None` for BQ and VBQ, which cannot store it: asking them to is `WriteError::UnsupportedMetadata`). New `CbqError` variants: `MalformedMetadata`, `MetadataChecksumMismatch`, `InvalidMetadata`.
- **`FastxEncoderBuilder::inputs(paths)`** encodes one FASTX file per segment (for example R1, R2 and the index reads) through paraseq's multi-file reader; `input_paired(r1, r2)` is `inputs([r1, r2])`. One interleaved file with more than two segments per record is read with `input(path)` and `BinseqWriterBuilder::segments(n)`.
- **`FastxEncoderBuilder::input_groups(groups)`** encodes several groups of FASTX files into one output, one group after another (for example the R1/R2 pairs of several lanes); each group is what `inputs` takes. With `ordered(true)` records keep group order and the output stays byte-identical for any thread count. FASTA input now turns quality off instead of failing. New `WriteError` variants: `InputGroupSize` (groups hold different numbers of files) and `MixedFastxFormats` (FASTA mixed with FASTQ).
- New `FastxEncoderBuilder::batch_size(n)` sets the records per thread batch (lower it for few long records). It does not change the read-ahead that decides lengths and codecs. Without `ordered(true)`, `input_groups` runs the groups concurrently (paraseq splits the threads between them) instead of one after another: each file is parsed on one thread, so 16 gzipped R1/R2 pairs encode ~3.6x faster.
- **Phrase codec for CBQ quality scores** (`cbq::Codec::Phrase`, via the [`phrase-codec`](https://crates.io/crates/phrase-codec) crate, always compiled in). Valid for `Attribute::Quality` only (`Codec::is_valid_for`).
- **`cbq::CodecPolicy { Fixed(Codec), Phrase(PhraseMethod), Auto }`**: per-attribute writer setting via `ColumnarBlockWriter::set_codec_policy` or `BinseqWriterBuilder::codec_policy`; never stored on disk; `Phrase(PhraseMethod::Trie)` / `Phrase(PhraseMethod::Phrase)` force a phrase-codec method. The default is `Auto`: for qualities each writer trials zstd and phrase (phrase and trie methods) on its first block and keeps the smallest; other attributes use zstd. Files with binned qualities are smaller and encode and decode faster by default; files written by 0.12 need a 0.12 reader.
- **Name tokenizer for CBQ headers** (`cbq::Codec::NameTok`). Valid for `Attribute::Headers` only. Names are split into typed columns (constant, numeric, string, bit-packed `ACGT`/hex) coded separately; mates of a pair share one set of columns. Header lengths are implied by the tokens. Default for headers under `CodecPolicy::Auto` (falls back to zstd in blocks whose names do not tokenize; `Fixed(Codec::Zstd)` opts out, as header decode is 1.3-1.6x slower than zstd). Illumina-style headers shrink about 4x (whole files 3-30% smaller).
- `cbq::ColumnarBlockWriter::push_sample` / `settle_codec_policies` are public (no longer gated on `paraseq`): settle the codec policies once on a parallel writer before making per-thread writers from it, so every thread codes alike. Mixing a pending sample with real records is an error (new `WriteError::CodecSamplePending` / `CodecSampleAfterRecords`) instead of silently writing or dropping records.
- **Parallel decoding of CBQ streams**: `cbq::Reader<R: Read + Send>` implements `ParallelReader`, so `process_parallel` / `process_parallel_range` work on pipes and sockets. Threads take turns reading about 256 KiB of blocks from the stream and decode them in parallel (memory: about 256 KiB plus one block per thread); records before a range are read but not decoded. A stream from a file decodes as fast as `MmapReader` at 1-16 threads; a pipe from `cat` reaches about 4.5 GB/s.
- `cbq::Reader` buffers its input (1 MiB), so an unwrapped `File` or pipe reads as fast as one wrapped in a `BufReader`: 2x faster to read the stream (6 to 12 GB/s), and parallel decode at 16 threads goes from 3.1 to 4.1 GB/s on files with 128 KiB blocks. It may read past the end of the CBQ data.
- **`BinseqReader::from_reader`**: opens a stream (stdin, a pipe, a socket), detecting the format from its magic bytes, as the new `BinseqReader::CbqStream` variant. Only CBQ can be read from a stream; BQ and VBQ return the new `FormatError::StreamUnsupported`.
- `cbq::Reader::header()`, and `BinseqWriter::flush()` to make pushed records visible to a stream reader before `finish` (CBQ writes its current block early; no-op for VBQ).
- Corruption checks on decode: block header, per-column and index checksums; decoded sizes checked against the block (and the reader's `block_size` limit) before allocating; index offsets bounds-checked. New `CbqError` variants: `UnsupportedCodec`, `BlockHeaderChecksumMismatch`, `ColumnChecksumMismatch`, `ColumnLengthMismatch`, `BlockSizeExceedsLimit`, `MalformedBlock`, `MalformedFileHeader`, `MalformedIndex`, `IndexChecksumMismatch`, `InvalidWriterString`, `Truncated`.
- **Forward compatibility**: a CBQ reader skips block columns whose attribute it does not know (`cbq::BlockHeader::unknown_attributes()` lists them; the library never prints), so future attributes can be added without a format break. New attributes must be purely additive; anything else needs a new block version.
- **Writer provenance**: CBQ files record the library that wrote them (`binseq-0.12.0`): `cbq::FileHeader::writer()` and a lenient `writer_version()` parser (`None` for v1 files). Together with `unknown_attributes()`, tools can warn "written by a newer binseq; some data was skipped".
- **Selective column decoding**: `set_decode(cbq::AttributeSet)` on `cbq::MmapReader`, `cbq::Reader` and `ColumnarBlock` decodes only the requested attributes plus their dependencies (`SeqLen` always; `Seq` pulls in `NPos` and `NChar`). Columns that are not requested are not checksummed, decompressed or allocated, and their fields read as empty.
- **Non-`ACGT` bytes survive a CBQ round trip** (`cbq::Attribute::NChar`): a new column holds the original byte at each `NPos` position (IUPAC codes, `n`, `.`, `-`...), written only in blocks where one of them isn't `N`, so files with only `ACGTN` are unchanged. Readers without it (and v1 files) restore `N`s as before.
- **Reproducible parallel writes**: with `ordered(true)`, `encode_fastx` output is byte-identical for any thread count (the `Auto` codec choice is made once from the read-ahead batch rather than per thread).
- `cbq::Attribute::name()` / `cbq::Codec::name()` and `Display`, stable names for tools such as `bqtools info`.
- A cargo-fuzz crate (`fuzz/`, not published) with targets for block headers, block decode, the stream reader and the name tokenizer.
- `cbq::MmapReader::block_header(i)` parses one block header by index (`&self`, so threads can split a header scan across clones), `cbq::BlockRange::offset()`, and `cbq::MmapReader::advise_random()` (`MADV_RANDOM`: turns off readahead for header-only scans of cold files).

### Deprecated

- The primary/extended record methods `sseq`, `xseq`, `squal`, `xqual`, `sheader`, `xheader`, `slen`, `xlen`, `decode_s`, `decode_x`, `decode_s_alloc`, `decode_x_alloc` and `is_paired` on `BinseqRecord`: use the `seg_*` methods or `segment(i)`. The `x*` methods return empty values for single-segment records, as before.
- `BinseqWriterBuilder::paired(bool)`: use `segments(n)`.
- `is_paired()` on `cbq::FileHeader`, `cbq::MmapReader`, `BinseqReader` and `BinseqWriter`: use `num_segments()`. `is_paired()` is true for more than one segment.
- **Writing BQ**: `bq::Writer`, `bq::WriterBuilder` and `BinseqWriterBuilder::from_bq_header` are deprecated (as is `BinseqWriterBuilder::new(Format::Bq)` in the docs) and will be removed in a future release. BQ cannot store qualities, headers or `N` bases, so it is not lossless; write CBQ instead. Reading BQ files (`bq::MmapReader`, `bq::StreamReader`, `BinseqReader`) stays supported.
- **Writing VBQ**: `vbq::Writer`, `vbq::WriterBuilder` and `BinseqWriterBuilder::from_vbq_header` are deprecated (as is `BinseqWriterBuilder::new(Format::Vbq)` in the docs) and will be removed in a future release. Write CBQ instead; it supersedes VBQ in both size and speed. Reading VBQ files (`vbq::MmapReader`, `BinseqReader`) stays supported.

### Fixed

- `process_parallel` and `process_parallel_range(.., 0..0)` failed with `OutOfRange` on a file with no records (any format); an empty range is now valid.
- A BQ writer with flags wrote the flag of a record its policy then skipped (by default, any record with an `N`), shifting every later record in the file.
- A single-end VBQ writer given a paired record wrote the mate's length, qualities and header (but not its sequence), so the file could not be read back.
- CBQ readers accepted a file header with version 0, skipping the version 2 checks; it is now `UnsupportedFileVersion`. (Found by fuzzing: such a header could claim a metadata section of up to 4 GiB.)
- The CBQ stream reader added each block's claimed record count before checking it, so blocks claiming more than `u64::MAX` records in total overflowed (a panic in debug builds); it is now `MalformedBlock`.
- Ordered parallel ingest (CBQ and VBQ) wrote a thread's completed blocks ahead of the global writer's pending partial block, reordering records whenever a batch spanned blocks.
- Crafted or corrupt CBQ files could panic or allocate without bound: NPos positions are now parsed and validated by binseq instead of `sucds` deserialization (same on-disk layout), and loading the index of a truncated file returns an error instead of underflowing.
- A CBQ file with headers enabled in which every header in a block was empty could not be read back (panic).
- A CBQ block with an `NChar` column and any of flags, headers or qualities failed with `ColumnChecksumMismatch(NChar)` on read: the writer put `NChar` before those columns, but the directory (and so the reader) puts it last.

## [0.11.0] 

### Changed

- **`ParallelProcessor` no longer needs to be `'static`**
  - parallel readers run workers on `std::thread::scope`, so processors may borrow from the caller's scope (e.g. hold a `&AtomicUsize` instead of an `Arc<Mutex<_>>`);
  - `ParallelReader` method bounds are now `P: ParallelProcessor` (the redundant `Clone` is dropped, it was already a supertrait);
  - breaking for downstream implementors of `ParallelReader`: remove `+ 'static` from your method bounds.
- **Public enums are now `#[non_exhaustive]`**
  - `Error`, `HeaderError`, `ReadError`, `WriteError`, `IndexError`, `CbqError`, `FormatError`, `Policy`, `Format`, `BinseqReader`, and `BinseqWriter`;
  - future variants (new codecs, formats, error cases) can land in minor releases;
  - breaking for downstream exhaustive `match`es: add a `_ =>` arm.
- `BinseqReader::Cbq` and `BinseqWriter::Cbq` now hold a `Box` (`Box<cbq::MmapReader>`, `Box<cbq::ColumnarBlockWriter<W>>`), shrinking both enums to the size of their BQ/VBQ variants.
- **`Error::BitnucError` / `Error::BitnucEncodingError` merged into one boxed `Error::BitnucError(Box<dyn Error + Send + Sync>)`**
  - `bitnuc` upgrades are no longer breaking changes to `binseq::Error`;
  - `?` conversion from both `bitnuc` error types still works.
- **`cbq::FileHeaderBuilder` matches the BQ/VBQ builder style**
  - takes `self` by value and has `new()`;
  - `is_paired` / `with_flags` / `with_headers` / `with_qualities` / `with_block_size` / `with_compression_level` -> `paired` / `flags` / `headers` / `qualities` / `block_size` / `compression_level`;
  - `with_optional_block_size` / `with_optional_compression_level` removed.
- **Compression level is `i32` throughout** (`cbq::FileHeader::compression_level`, `cbq::DEFAULT_COMPRESSION_LEVEL`, and `cbq::FileHeaderBuilder::compression_level`)
  - the on-disk header is byte-identical: the `i32` sits in the low bytes of the former `u64` field.
- **`encode_fastx` no longer needs a `'static` output writer**
  - `BinseqWriterBuilder::encode_fastx<W: Write + Send + 'a>` returns `FastxEncoderBuilder<'a>`, so you can encode into e.g. a `&mut Vec<u8>` or a locked stdout handle;
  - breaking only where `FastxEncoderBuilder` is named in a struct field or type alias (add the lifetime).
- VBQ and CBQ parallel readers borrow the mmap and block ranges instead of cloning them per thread.

### Removed

- **`ParallelReader::validate_range`**: an internal helper, now a crate-private function. Implementors of `ParallelReader` that called it should inline their own bounds check.
- **`Policy::handle` and `RNG_SEED` from the public API**
  - writers apply the policy internally, and exposing `handle` put `rand::Rng` in binseq's public API;
  - `rand` upgrades are no longer breaking changes to binseq.

### Fixed

- `BinseqWriterBuilder::compression_level` with a negative (zstd fast mode) level was silently replaced by `0` for CBQ; it is now honored.
- CBQ readers now reject files and blocks written by a newer format version (`CbqError::UnsupportedFileVersion` / `UnsupportedBlockVersion`) instead of silently misparsing them.
- The BQ parallel reader panicked when a processor returned an error; it now returns the `Err` like the VBQ and CBQ readers.

## [0.10.0] - 2026-08-25

- Large cleanup of internal and public API.
- Runtime dependencies removed (`byteorder`, `num_cpus`, `auto_impl`, and `memchr`).
- Deprecated items removed from the public API.
- Documentation overhaul: docs now center on CBQ as the recommended variant (VBQ is documented as superseded), examples use CBQ throughout, and docstrings are heavily simplified across the crate.

### Removed

- **`bq::StreamWriter` / `bq::StreamWriterBuilder`**
  - pure delegating wrappers; compose `bq::WriterBuilder` with `std::io::BufWriter` instead (see the `network_streaming` example).
- **Deprecated `write_record` / `write_paired_record`** on the `bq` and `vbq` writers
  - use `push(SequencingRecord)`.
- **`bq::Encoder`** from the public API
  - `bq` and `vbq` now share one internal encoder;
  - sequence-length validation happens in `bq::Writer::push`.
- **`vbq::BlockIndex::from_vbq`**
  - indexes are embedded in VBQ files - removing this holdover from way back when;
  - use `MmapReader::load_index`.
- **Redundant header constructors**
  - `bq::FileHeader::{new, new_extended, set_bitsize}` and `vbq::FileHeader::{new, with_capacity, set_bitsize}`;
  - use the `FileHeaderBuilder`s.
- **Never-constructed error variants**
  - the five `WriteError` flag-mismatch variants and `CbqError::MissingSequenceOnSequencingRecord`;
  - `BuilderError` folds into `HeaderError::MissingSequenceLength` and `FastxEncodingError` into `WriteError`.
- **`&R` / `&mut R` impls of `BinseqRecord`**
  - the `auto_impl` dependency is dropped and nothing used the reference impls;
  - pass records by value (they are already references anyways).
- Dead accessors throughout (`RefRecord::{config, set_id}`, `cbq` writer `usage` / `bytes_written`, and similar zero-caller items), plus the redundant `streaming` and `write` examples.

### Changed

- `SequencingRecord` fields are now public and the getters are removed
- FASTX encoding now drains only _completed_ blocks per batch and does a final drain per thread
  - CBQ blocks stay full across batches for better compression and less time under the global writer lock.
- Dependencies: `byteorder` replaced with `std` little-endian conversions (byte-identical output), `num_cpus` replaced with `std::thread::available_parallelism`, `auto_impl` dropped, and `memchr` moved to dev-dependencies.
- The `paraseq` feature is no longer enabled by default, reducing compile times when FASTX encoding is not needed. Enable it with `features = ["paraseq"]` to use `encode_fastx` (which remains visible on docs.rs with a feature banner).
- `anyhow` is now actually an optional dependency (still enabled by default; opt out with `default-features = false`):
  - the CBQ Elias-Fano codec is handled directly without the auto-derive from thiserror
  - fixes the optional feature which actually never compiled when disabled.
- `paraseq` updated `0.5` -> `0.6` (breaking for users of the `paraseq` feature and `encode_fastx`).
- Dependencies updated: `bitnuc` `0.5.7`, `rand` `0.10`, `sucds` `0.9`, `zstd` `0.14`, and `thiserror` `2.0.21`.
- Internal simplification:
  - one shared `bq`/`vbq` encoder
  - `BatchRecord` wraps `RefRecord`
  - `cbq` `Span` replaced by `Range<usize>`
  - unreachable `pub` items demoted to `pub(crate)`.

### Fixed

- The `error` test module was missing `#[cfg(test)]`, so a test-only enum compiled into release builds.
- `cbq::Index::average_block_size` reports `0.0` instead of `NaN` for files with fewer than two blocks.
- `encode_fastx` with single non-paired input no longer records second read's length as `xlen`
  - made fixed-length BQ output look paired and fail on interleaved encoding.
  - The extended length now only probes when builder is configured paired.

## [0.9.6] - 2026-08-12

### Changed

- `cbq` uses the `bitnuc` implementation with `u8`-based encoding with better SIMD perf
  - Does **not** change on-disk representation - block reading/writing is still done with u64 byte-boundaries and the format is unchanged.
- `cbq` blocks now use `bitnuc::ambiguous_bases` to find noncanonical bases instead of just `N` and adds them to the `npos` index.
- dependency both on `bitnuc-0.4` and `bitnuc-0.5` to keep 4-bit support for `bq` and `vbq` which is unsupported in `bitnuc-0.5.x`.

## [0.9.5] - 2026-08-10

### Fixed

- Support empty CBQ files in the `cbq` reader which previously failed due to index alignment error

## [0.9.4] - 2026-07-15

### Fixed

- Bug in the `bq` stream reader that used an incorrect record id for small buffers.

### Added

- `BinseqReader::new` now determines a file's BINSEQ format (BQ, VBQ, or CBQ) by sniffing its
  magic bytes instead of relying on the file extension, so it works regardless of how the file
  is named.
- `Format::sniff` for identifying a BINSEQ format from a byte buffer, plus public `FILE_MAGIC`
  constants on `bq`, `vbq`, and `cbq`.

### Changed

- Added clippy checks and additional lint allowances to CI, plus general style fixes.
- Improved test coverage throughout the library.
- Renamed `ExtensionError` to `FormatError` (`UnrecognizedMagicBytes` variant) to reflect
  detection now being based on file content rather than the file extension.

## [0.9.3] - 2026-07-01

### Changed

- `Binseq` input is now accepted as a path rather than a pre-opened handle.

### Fixed

- Use `reserve` instead of `resize` to avoid unnecessary zeroing/copies (issue #94).
- Ensure `len_nef` is cleared correctly.

### Tests

- Added coverage for the sequential reader and N-containing sequences.

## [0.9.1] - 2026-06-25

### Added

- Support for writing only completed blocks, enabling on-thread compression and
  reducing lock contention for parallel writers.
- `on_thread_complete` callback support.
- `ingest_completed` is now passed through, with behavior changes scoped to `cbq`.

### Tests

- Added coverage for `cbq` ingestion.

## [0.9.0] - 2026-01-23

### Added

- Integrated `cbq` (compressed BINSEQ) into the core library as a first-class format.
- Builder-based construction of a file from an existing header.
- Auto-encode a FASTX file (or a pair of FASTX files) directly into a BINSEQ format via
  a builder method.
- A generic writer abstraction over BINSEQ files.
- Default quality score handling across all readers.
- Elias-Fano encoding for N-positions instead of raw `u64` indices, reducing index size.
- An iterator over block headers, and convenience accessors for index metadata.

### Changed

- **Breaking:** renamed `BINSEQ`/`VBINSEQ` naming throughout to `BQ`/`VBQ`
  (e.g. `BinseqHeader` → `bq::FileHeader`), and renamed several `vbq`/`bq`-specific
  headers and writer structs for clarity.
- Reworked the write API around a sequence record struct.
- Reworked the internal index to track record count and sequence count separately.
- Replaced `anyhow`-based errors throughout the crate with crate-native error types.
- Removed the external `vbq` index file in favor of writing the index into the file itself.

### Fixed

- Several small hotfixes to the write path.
- Incorrect binary file used in a test fixture.

## [0.8.1] - 2025-12-10

### Fixed

- Incorrect decoding of the extended buffer on batch decoding in `bq` when a full
  chunk of primary data was present (issue #75).

## [0.8.0] - 2025-12-10

### Added

- `sseq`/`xseq` functions on the record trait for use during batch decoding, implemented
  for both `bq` and `vbq`.
- Additional usage examples.

### Changed

- **Breaking:** improved `bq` decoding via batch decoding, keeping data in SIMD form longer.
- Improved header access logic for zero-copy reads.

### Fixed

- Correct index returned from decoding.
- Correct slicing when per-record flags are set in `bq`.

## [0.7.8] - 2025-12-09

### Changed

- `vbq` reader is now zero-copy or single-copy depending on compression status.
- Simplified the encoding API.
- Reusable decompression context for improved throughput.
- Updated all dependencies.

### Fixed

- Validate the size of bytes provided to the non-compressed reader.

## [0.7.7] - 2025-12-08

### Changed

- Split the sequencing context into multiple traits with distinct variants
  (renamed `FullCtx` to `Ctx`).
- Removed unsafe code from the context implementation in favor of a resize-copy pattern.

### Fixed

- Logical error in quality-score padding (`ensure_quality`).

### Docs

- Documented the different context variants.

## [0.7.6] - 2025-12-08

### Added

- A basic sequencing context struct, with mutable references to its internals.
- Ability to fill in missing quality scores when required.
- A generic error-conversion trait, made public.

## [0.7.5] - 2025-10-02

### Added

- BINSEQ v2 format.
- Optional headers in `vbq` files, with the index moved into the file itself
  (no more auxiliary index file).
- Support for 4-bit encodings, with a `bitsize` re-export so downstream users don't
  need to depend on `bitnuc` directly.
- Header builder pattern for constructing `bq` and `vbq` files.

### Changed

- Per-record flags are now optional across `bq`, `vbq`, and the record API.
- `vbq` index now uses `u64` for cumulative record counts.

## [0.6.5] - 2025-07-01

Baseline release for this changelog. Earlier history predates version tagging.

[Unreleased]: https://github.com/noamteyssier/binseq/compare/v0.9.3...HEAD
[0.9.3]: https://github.com/noamteyssier/binseq/compare/v0.9.1...v0.9.3
[0.9.1]: https://github.com/noamteyssier/binseq/compare/v0.9.0...v0.9.1
[0.9.0]: https://github.com/noamteyssier/binseq/compare/v0.8.1...v0.9.0
[0.8.1]: https://github.com/noamteyssier/binseq/compare/v0.8.0...v0.8.1
[0.8.0]: https://github.com/noamteyssier/binseq/compare/v0.7.8...v0.8.0
[0.7.8]: https://github.com/noamteyssier/binseq/compare/v0.7.7...v0.7.8
[0.7.7]: https://github.com/noamteyssier/binseq/compare/v0.7.6...v0.7.7
[0.7.6]: https://github.com/noamteyssier/binseq/compare/v0.7.5...v0.7.6
[0.7.5]: https://github.com/noamteyssier/binseq/compare/v0.6.5...v0.7.5
[0.6.5]: https://github.com/noamteyssier/binseq/releases/tag/v0.6.5
