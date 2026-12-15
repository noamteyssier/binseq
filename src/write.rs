//! Unified writer interface for BINSEQ formats
//!
//! [`BinseqWriter`] abstracts over the three format writers (CBQ, BQ, VBQ),
//! allowing format-agnostic writing of sequence data.
//!
//! # Example
//!
//! ```rust
//! use binseq::{write::{BinseqWriter, BinseqWriterBuilder, Format}, SequencingRecord, SequencingSegment};
//! use std::io::Cursor;
//!
//! // Create a CBQ writer with quality scores and headers
//! let mut writer = BinseqWriterBuilder::new(Format::Cbq)
//!     .segments(1)
//!     .quality(true)
//!     .headers(true)
//!     .build(Cursor::new(Vec::new()))
//!     .unwrap();
//!
//! // Write a record
//! let record = SequencingRecord::new()
//!     .segment(SequencingSegment::new(b"ACGTACGT").qual(b"IIIIIIII").header(b"seq1"));
//! writer.push(record).unwrap();
//! writer.finish().unwrap();
//! ```
//!
//! # Parallel Writing
//!
//! For parallel writing, use `headless(true)` for thread-local writers
//! and `ingest()` to merge them into a global writer:
//!
//! ```rust,no_run
//! use binseq::{write::{BinseqWriter, BinseqWriterBuilder, Format}, SequencingRecord, SequencingSegment};
//! use std::fs::File;
//!
//! // Global writer (writes header)
//! let mut global = BinseqWriterBuilder::new(Format::Cbq)
//!     .segments(1)
//!     .build(File::create("output.cbq").unwrap())
//!     .unwrap();
//!
//! // Thread-local writer (headless, Vec<u8> buffer)
//! let mut local = global.new_headless_buffer().unwrap();
//!
//! // Write to local buffer
//! let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGT"));
//! local.push(record).unwrap();
//!
//! // Merge into global writer
//! global.ingest(&mut local).unwrap();
//! global.finish().unwrap();
//! ```

#![allow(deprecated)] // implements / dispatches the deprecated BQ and VBQ writers

use std::{io::Write, str::FromStr};

use crate::{BitSize, Policy, Result, SequencingRecord, bq, cbq, error::WriteError, vbq};

/// Output format for BINSEQ files
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum Format {
    /// BQ format - fixed length records, no quality scores
    Bq,
    /// VBQ format - variable length records, optional quality scores
    Vbq,
    /// CBQ format - columnar variable length records, optional quality scores
    #[default]
    Cbq,
}
impl FromStr for Format {
    type Err = String;
    fn from_str(s: &str) -> std::result::Result<Self, Self::Err> {
        match s {
            "bq" | "BQ" | "b" => Ok(Self::Bq),
            "vbq" | "VBQ" | "v" => Ok(Self::Vbq),
            "cbq" | "CBQ" | "c" => Ok(Self::Cbq),
            _ => Err(format!("Unknown format: {s}")),
        }
    }
}

impl Format {
    /// Returns the file extension for this format (including the dot)
    #[must_use]
    pub fn extension(&self) -> &'static str {
        match self {
            Self::Bq => ".bq",
            Self::Vbq => ".vbq",
            Self::Cbq => ".cbq",
        }
    }

    /// Determines the BINSEQ format by inspecting the magic bytes at the start of a buffer.
    ///
    /// This identifies the format from file content rather than a file extension, so it
    /// works regardless of how the file is named. Returns `None` if `bytes` is too short
    /// or does not start with a recognized magic sequence.
    #[must_use]
    pub fn sniff(bytes: &[u8]) -> Option<Self> {
        if bytes.starts_with(cbq::FILE_MAGIC) {
            Some(Self::Cbq)
        } else if bytes.starts_with(&bq::FILE_MAGIC) {
            Some(Self::Bq)
        } else if bytes.starts_with(&vbq::FILE_MAGIC) {
            Some(Self::Vbq)
        } else {
            None
        }
    }
}

/// Builder for creating [`BinseqWriter`] instances
///
/// This builder provides a unified interface for configuring writers across all
/// BINSEQ formats. Settings that don't apply to a particular format are silently
/// ignored.
///
/// # Format-specific behavior
///
/// | Setting | BQ | VBQ | CBQ |
/// |---------|:--:|:---:|:---:|
/// | `segments(n)` / `paired(true)` | up to 2 | up to 2 | applied |
/// | `quality(true)` | ignored | applied | applied |
/// | `headers(true)` | ignored | applied | applied |
/// | `compression(true)` | ignored | applied | applied |
/// | `compression_level(n)` | ignored | ignored | applied |
/// | `block_size(n)` | ignored | applied | applied |
/// | `bitsize(b)` | applied | applied | ignored |
/// | `slen(n)` | **required** | ignored | ignored |
/// | `xlen(n)` | required if paired | ignored | ignored |
/// | `policy(p)` | applied | applied | ignored |
/// | `headless(true)` | applied | applied | applied |
/// | `metadata(k, v)` | error | error | applied |
///
/// Writing BQ ([`Format::Bq`]) and VBQ ([`Format::Vbq`]) is deprecated since 0.12.0; use [`Format::Cbq`].
#[derive(Debug, Clone)]
pub struct BinseqWriterBuilder {
    pub(crate) format: Format,
    pub(crate) segments: u8,
    quality: bool,
    headers: bool,
    flags: bool,
    compression: bool,
    compression_level: Option<i32>,
    block_size: Option<usize>,
    policy: Option<Policy>,
    headless: bool,
    bitsize: Option<BitSize>,
    pub(crate) slen: Option<u32>,
    pub(crate) xlen: Option<u32>,
    codec_policies: Vec<(cbq::Attribute, cbq::CodecPolicy)>,
    metadata: Vec<(String, String)>,
}

impl BinseqWriterBuilder {
    /// Create a new builder for the specified format
    #[must_use]
    pub fn new(format: Format) -> Self {
        Self {
            format,
            segments: 1,
            quality: false,
            headers: false,
            flags: false,
            compression: true,
            compression_level: None,
            block_size: None,
            policy: None,
            headless: false,
            bitsize: None,
            slen: None,
            xlen: None,
            codec_policies: Vec::new(),
            metadata: Vec::new(),
        }
    }

    /// Set how the codec of a CBQ attribute's column is chosen (CBQ only; ignored by
    /// other formats). See [`cbq::ColumnarBlockWriter::set_codec_policy`].
    #[must_use]
    pub fn codec_policy(mut self, attribute: cbq::Attribute, policy: cbq::CodecPolicy) -> Self {
        self.codec_policies.push((attribute, policy));
        self
    }

    /// Set the number of segments per record (default 1). BQ and VBQ support 1 or 2.
    #[must_use]
    pub fn segments(mut self, segments: u8) -> Self {
        self.segments = segments.max(1);
        self
    }

    /// Shorthand for `segments(2)` (paired-end) or `segments(1)`.
    #[deprecated(since = "0.12.0", note = "use `segments(2)` (or `segments(1)`)")]
    #[must_use]
    pub fn paired(self, paired: bool) -> Self {
        self.segments(1 + u8::from(paired))
    }

    /// True if configured for exactly two segments.
    pub(crate) fn is_paired(&self) -> bool {
        self.segments == 2
    }

    /// Add a metadata entry, written after the file header (CBQ only; see
    /// [`cbq::Metadata`]). An empty or repeated key fails at [`build`](Self::build).
    #[must_use]
    pub fn metadata(mut self, key: impl Into<String>, value: impl Into<String>) -> Self {
        self.metadata.push((key.into(), value.into()));
        self
    }

    /// BQ and VBQ store at most two segments, and no metadata.
    fn check_legacy(&self) -> Result<()> {
        if !self.metadata.is_empty() {
            return Err(WriteError::UnsupportedMetadata(self.format).into());
        }
        if self.segments > 2 {
            return Err(WriteError::UnsupportedSegments {
                format: self.format,
                segments: self.segments.into(),
            }
            .into());
        }
        Ok(())
    }

    /// Set whether to store quality scores (ignored for BQ)
    #[must_use]
    pub fn quality(mut self, quality: bool) -> Self {
        self.quality = quality;
        self
    }

    /// Set whether to store sequence headers (ignored for BQ)
    #[must_use]
    pub fn headers(mut self, headers: bool) -> Self {
        self.headers = headers;
        self
    }

    /// Set whether to store flags
    #[must_use]
    pub fn flags(mut self, flags: bool) -> Self {
        self.flags = flags;
        self
    }

    /// Set whether to compress data (ignored for BQ)
    #[must_use]
    pub fn compression(mut self, compression: bool) -> Self {
        self.compression = compression;
        self
    }

    /// Set the compression level (only applies to CBQ)
    #[must_use]
    pub fn compression_level(mut self, level: i32) -> Self {
        self.compression_level = Some(level);
        self
    }

    /// Set the block size in bytes (ignored for BQ)
    #[must_use]
    pub fn block_size(mut self, size: usize) -> Self {
        self.block_size = Some(size);
        self
    }

    /// Set the policy for handling invalid nucleotides (ignored for CBQ)
    #[must_use]
    pub fn policy(mut self, policy: Policy) -> Self {
        self.policy = Some(policy);
        self
    }

    /// Set whether to operate in headless mode (for parallel writing)
    #[must_use]
    pub fn headless(mut self, headless: bool) -> Self {
        self.headless = headless;
        self
    }

    /// Set the bit size for nucleotide encoding (ignored for CBQ)
    #[must_use]
    pub fn bitsize(mut self, bitsize: BitSize) -> Self {
        self.bitsize = Some(bitsize);
        self
    }

    /// Set the primary sequence length (required for BQ, ignored for VBQ/CBQ)
    #[must_use]
    pub fn slen(mut self, len: u32) -> Self {
        self.slen = Some(len);
        self
    }

    /// Set the extended sequence length (required for paired BQ, ignored for VBQ/CBQ)
    #[must_use]
    pub fn xlen(mut self, len: u32) -> Self {
        self.xlen = Some(len);
        self
    }

    /// Sets the corresponding values for this builder given an existing BQ header
    #[must_use]
    #[deprecated(
        since = "0.12.0",
        note = "BQ is lossy (no qualities, headers or N); write CBQ instead. Reading BQ files stays supported."
    )]
    pub fn from_bq_header(header: bq::FileHeader) -> Self {
        Self {
            format: Format::Bq,
            slen: Some(header.slen),
            xlen: (header.xlen > 0).then_some(header.xlen),
            bitsize: Some(header.bits),
            segments: 1 + u8::from(header.is_paired()),
            flags: header.flags,
            ..Self::new(Format::Bq)
        }
    }

    /// Sets the corresponding values for this builder given an existing VBQ header
    #[must_use]
    #[deprecated(
        since = "0.12.0",
        note = "VBQ is superseded by CBQ; write CBQ instead. Reading VBQ files stays supported."
    )]
    pub fn from_vbq_header(header: vbq::FileHeader) -> Self {
        Self {
            format: Format::Vbq,
            flags: header.flags,
            quality: header.qual,
            segments: 1 + u8::from(header.paired),
            bitsize: Some(header.bits),
            headers: header.headers,
            compression: header.compressed,
            block_size: Some(header.block as usize),
            ..Self::new(Format::Vbq)
        }
    }

    /// Sets the corresponding values for this builder given an existing CBQ header
    #[must_use]
    pub fn from_cbq_header(header: cbq::FileHeader) -> Self {
        Self {
            format: Format::Cbq,
            flags: header.has_flags(),
            quality: header.has_qualities(),
            headers: header.has_headers(),
            // a file header's segment count is at most u8::MAX
            segments: u8::try_from(header.num_segments()).unwrap_or(u8::MAX),
            block_size: Some(header.block_size as usize),
            compression_level: header.v1_compression_level(),
            ..Self::new(Format::Cbq)
        }
    }

    /// Encode FASTX file(s) to BINSEQ format
    ///
    /// Returns a [`FastxEncoderBuilder`](crate::utils::FastxEncoderBuilder) for configuring
    /// the input source and threading before running the (parallel) encoding.
    /// Requires the `paraseq` feature.
    ///
    /// # Example
    ///
    /// ```rust,no_run
    /// use binseq::write::{BinseqWriterBuilder, Format};
    /// use std::fs::File;
    ///
    /// // Encode from stdin to CBQ
    /// let writer = BinseqWriterBuilder::new(Format::Cbq)
    ///     .quality(true)
    ///     .headers(true)
    ///     .encode_fastx(File::create("output.cbq")?)
    ///     .input_stdin()
    ///     .threads(8)
    ///     .run()?;
    ///
    /// // Encode paired-end reads
    /// let writer = BinseqWriterBuilder::new(Format::Cbq)
    ///     .quality(true)
    ///     .encode_fastx(File::create("output.cbq")?)
    ///     .input_paired("R1.fastq", "R2.fastq")
    ///     .run()?;
    /// # Ok::<(), binseq::Error>(())
    /// ```
    #[cfg(feature = "paraseq")]
    #[must_use]
    pub fn encode_fastx<'a, W: Write + Send + 'a>(
        self,
        output: W,
    ) -> crate::utils::FastxEncoderBuilder<'a> {
        crate::utils::FastxEncoderBuilder::new(self, Box::new(output))
    }

    /// Build the writer
    ///
    /// Errors for BQ if `slen` (or `xlen` when paired) is not set.
    pub fn build<W: Write>(self, writer: W) -> Result<BinseqWriter<W>> {
        match self.format {
            Format::Bq => self.build_bq(writer),
            Format::Vbq => self.build_vbq(writer),
            Format::Cbq => self.build_cbq(writer),
        }
    }

    fn build_bq<W: Write>(self, writer: W) -> Result<BinseqWriter<W>> {
        self.check_legacy()?;
        let slen = self.slen.ok_or(WriteError::MissingSequenceLength {
            exp_primary: true,
            exp_extended: self.is_paired(),
            obs_primary: self.slen.is_some(),
            obs_extended: self.xlen.is_some(),
        })?;
        let xlen = if self.is_paired() || self.xlen.is_some_and(|x| x > 0) {
            self.xlen.ok_or(WriteError::MissingSequenceLength {
                exp_primary: true,
                exp_extended: true,
                obs_primary: self.slen.is_some(),
                obs_extended: self.xlen.is_some(),
            })?
        } else {
            0
        };

        let mut header_builder = bq::FileHeaderBuilder::new().slen(slen).xlen(xlen);

        if let Some(bitsize) = self.bitsize {
            header_builder = header_builder.bitsize(bitsize);
        }

        header_builder = header_builder.flags(self.flags);

        let header = header_builder.build()?;

        let inner = bq::WriterBuilder::default()
            .header(header)
            .policy(self.policy.unwrap_or_default())
            .headless(self.headless)
            .build(writer)?;

        Ok(BinseqWriter::Bq(inner))
    }

    fn build_vbq<W: Write>(self, writer: W) -> Result<BinseqWriter<W>> {
        self.check_legacy()?;
        let mut header_builder = vbq::FileHeaderBuilder::new()
            .paired(self.is_paired())
            .qual(self.quality)
            .headers(self.headers)
            .flags(self.flags)
            .compressed(self.compression);

        if let Some(block_size) = self.block_size {
            header_builder = header_builder.block(block_size as u64);
        }

        if let Some(bitsize) = self.bitsize {
            header_builder = header_builder.bitsize(bitsize);
        }

        let header = header_builder.build();

        let inner = vbq::WriterBuilder::default()
            .header(header)
            .policy(self.policy.unwrap_or_default())
            .headless(self.headless)
            .build(writer)?;

        Ok(BinseqWriter::Vbq(inner))
    }

    fn build_cbq<W: Write>(self, writer: W) -> Result<BinseqWriter<W>> {
        let mut header_builder = cbq::FileHeaderBuilder::new()
            .segments(self.segments)
            .qualities(self.quality)
            .headers(self.headers)
            .flags(self.flags);
        if let Some(size) = self.block_size {
            header_builder = header_builder.block_size(size);
        }
        let header = header_builder.build();

        let mut inner = if self.headless {
            cbq::ColumnarBlockWriter::new_headless(writer, header)?
        } else {
            let mut metadata = cbq::Metadata::new();
            for (key, value) in self.metadata {
                metadata.insert(key, value)?;
            }
            cbq::ColumnarBlockWriter::with_metadata(writer, header, &metadata)?
        };
        if let Some(level) = self.compression_level {
            inner.set_compression_level(level)?;
        }
        for (attribute, policy) in self.codec_policies {
            inner.set_codec_policy(attribute, policy)?;
        }

        Ok(BinseqWriter::Cbq(Box::new(inner)))
    }
}

/// Unified writer for BINSEQ formats
///
/// Wraps the three format-specific writers behind one interface.
#[non_exhaustive]
pub enum BinseqWriter<W: Write> {
    /// BQ format writer
    Bq(bq::Writer<W>),
    /// VBQ format writer
    Vbq(vbq::Writer<W>),
    /// CBQ format writer
    Cbq(Box<cbq::ColumnarBlockWriter<W>>),
}

impl<W: Write> BinseqWriter<W> {
    /// Push a record to the writer
    ///
    /// Returns `Ok(false)` if the record was skipped due to invalid nucleotides
    /// (per the configured [`Policy`]). CBQ stores `N`s natively and always
    /// returns `Ok(true)`.
    pub fn push(&mut self, record: SequencingRecord) -> Result<bool> {
        match self {
            Self::Bq(w) => w.push(record),
            Self::Vbq(w) => w.push(record),
            Self::Cbq(w) => w.push(record),
        }
    }

    /// Make the records pushed so far visible to a reader of the stream
    ///
    /// For CBQ this writes the current block early (costing some compression ratio)
    /// and flushes the inner writer; for BQ it flushes the inner writer. A no-op for
    /// VBQ, whose blocks are padded to a fixed size.
    pub fn flush(&mut self) -> Result<()> {
        match self {
            Self::Bq(w) => w.flush(),
            Self::Vbq(_) => Ok(()),
            Self::Cbq(w) => w.flush(),
        }
    }

    /// Finish writing and flush any remaining data
    ///
    /// For CBQ and VBQ this writes the embedded index; for BQ it is equivalent to `flush()`.
    pub fn finish(&mut self) -> Result<()> {
        match self {
            Self::Bq(w) => w.flush(),
            Self::Vbq(w) => w.finish(),
            Self::Cbq(w) => w.finish(),
        }
    }

    /// Returns the format of this writer
    #[must_use]
    pub fn format(&self) -> Format {
        match self {
            Self::Bq(_) => Format::Bq,
            Self::Vbq(_) => Format::Vbq,
            Self::Cbq(_) => Format::Cbq,
        }
    }

    /// Returns the number of segments this writer writes per record
    #[must_use]
    pub fn num_segments(&self) -> usize {
        match self {
            Self::Bq(w) => 1 + usize::from(w.is_paired()),
            Self::Vbq(w) => 1 + usize::from(w.is_paired()),
            Self::Cbq(w) => w.header().num_segments(),
        }
    }

    /// Returns true if records have more than one segment.
    #[deprecated(since = "0.12.0", note = "use `num_segments()`")]
    #[must_use]
    pub fn is_paired(&self) -> bool {
        self.num_segments() > 1
    }

    /// Returns whether this writer stores quality scores
    ///
    /// Always returns `false` for BQ format.
    #[must_use]
    pub fn has_quality(&self) -> bool {
        match self {
            Self::Bq(_) => false,
            Self::Vbq(w) => w.has_quality(),
            Self::Cbq(w) => w.header().has_qualities(),
        }
    }

    /// Returns whether this writer stores sequence headers
    ///
    /// Always returns `false` for BQ format.
    #[must_use]
    pub fn has_headers(&self) -> bool {
        match self {
            Self::Bq(_) => false,
            Self::Vbq(w) => w.has_headers(),
            Self::Cbq(w) => w.header().has_headers(),
        }
    }
}

impl<W: Write + Clone> Clone for BinseqWriter<W> {
    fn clone(&self) -> Self {
        match self {
            Self::Bq(w) => Self::Bq(w.clone()),
            Self::Vbq(w) => Self::Vbq(w.clone()),
            Self::Cbq(w) => Self::Cbq(w.clone()),
        }
    }
}

impl<W: Write> BinseqWriter<W> {
    /// Ingest records from a headless `Vec<u8>` writer into this writer
    ///
    /// Used in parallel writing to merge thread-local buffers into a global writer.
    /// Errors if the writers have incompatible formats or headers.
    pub fn ingest(&mut self, other: &mut BinseqWriter<Vec<u8>>) -> Result<()> {
        match (self, other) {
            (Self::Bq(dst), BinseqWriter::Bq(src)) => dst.ingest(src),
            (Self::Vbq(dst), BinseqWriter::Vbq(src)) => dst.ingest(src),
            (Self::Cbq(dst), BinseqWriter::Cbq(src)) => dst.ingest(src),
            _ => Err(WriteError::FormatMismatch.into()),
        }
    }

    /// Ingest only *completed* blocks from a headless `Vec<u8>` writer
    ///
    /// Like [`ingest`](Self::ingest), but for CBQ it drains only already-compressed
    /// blocks, leaving the in-progress block accumulating on the worker thread.
    /// Identical to `ingest` for the other formats.
    pub fn ingest_completed(&mut self, other: &mut BinseqWriter<Vec<u8>>) -> Result<()> {
        match (self, other) {
            (Self::Cbq(dst), BinseqWriter::Cbq(src)) => dst.ingest_completed(src),
            (dst, src) => dst.ingest(src),
        }
    }
}

impl<W: Write> BinseqWriter<W> {
    /// Create a headless writer with the same configuration, buffering to `Vec<u8>`
    ///
    /// Used for per-thread writers that are merged into a global writer via `ingest()`.
    pub fn new_headless_buffer(&self) -> Result<BinseqWriter<Vec<u8>>> {
        match self {
            Self::Bq(w) => {
                let inner = bq::WriterBuilder::default()
                    .header(w.header())
                    .policy(w.policy())
                    .headless(true)
                    .build(Vec::new())?;
                Ok(BinseqWriter::Bq(inner))
            }
            Self::Vbq(w) => {
                let inner = vbq::WriterBuilder::default()
                    .header(w.header())
                    .policy(w.policy())
                    .headless(true)
                    .build(Vec::new())?;
                Ok(BinseqWriter::Vbq(inner))
            }
            Self::Cbq(w) => Ok(BinseqWriter::Cbq(Box::new(w.new_headless_buffer()?))),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{SequencingRecord, SequencingSegment};
    use std::io::Cursor;

    #[test]
    fn test_format_extension() {
        assert_eq!(Format::Bq.extension(), ".bq");
        assert_eq!(Format::Vbq.extension(), ".vbq");
        assert_eq!(Format::Cbq.extension(), ".cbq");
    }

    #[test]
    fn test_format_sniff() {
        assert_eq!(Format::sniff(&bq::FILE_MAGIC), Some(Format::Bq));
        assert_eq!(Format::sniff(&vbq::FILE_MAGIC), Some(Format::Vbq));
        assert_eq!(Format::sniff(cbq::FILE_MAGIC), Some(Format::Cbq));

        // Trailing bytes after the magic sequence are ignored.
        let mut cbq_like = cbq::FILE_MAGIC.to_vec();
        cbq_like.extend_from_slice(b"trailing data");
        assert_eq!(Format::sniff(&cbq_like), Some(Format::Cbq));

        assert_eq!(Format::sniff(b"not a binseq file"), None);
        assert_eq!(Format::sniff(&[]), None);
        assert_eq!(Format::sniff(b"BS"), None);
    }

    #[test]
    fn test_build_bq_writer() -> Result<()> {
        let writer = BinseqWriterBuilder::new(Format::Bq)
            .slen(100)
            .segments(1)
            .build(Cursor::new(Vec::new()))?;

        assert_eq!(writer.format(), Format::Bq);
        assert!(!writer.is_paired());
        assert!(!writer.has_quality());
        assert!(!writer.has_headers());
        Ok(())
    }

    #[test]
    fn test_build_bq_writer_paired() -> Result<()> {
        let writer = BinseqWriterBuilder::new(Format::Bq)
            .slen(100)
            .xlen(150)
            .segments(2)
            .build(Cursor::new(Vec::new()))?;

        assert_eq!(writer.format(), Format::Bq);
        assert!(writer.is_paired());
        Ok(())
    }

    #[test]
    fn test_build_bq_missing_slen() {
        let result = BinseqWriterBuilder::new(Format::Bq)
            .segments(1)
            .build(Cursor::new(Vec::new()));

        assert!(result.is_err());
    }

    #[test]
    fn test_build_bq_paired_missing_xlen() {
        let result = BinseqWriterBuilder::new(Format::Bq)
            .slen(100)
            .segments(2)
            .build(Cursor::new(Vec::new()));

        assert!(result.is_err());
    }

    #[test]
    fn test_build_vbq_writer() -> Result<()> {
        let writer = BinseqWriterBuilder::new(Format::Vbq)
            .segments(2)
            .quality(true)
            .headers(true)
            .build(Cursor::new(Vec::new()))?;

        assert_eq!(writer.format(), Format::Vbq);
        assert!(writer.is_paired());
        assert!(writer.has_quality());
        assert!(writer.has_headers());
        Ok(())
    }

    #[test]
    fn test_build_cbq_writer() -> Result<()> {
        let writer = BinseqWriterBuilder::new(Format::Cbq)
            .segments(1)
            .quality(true)
            .headers(true)
            .compression_level(3)
            .build(Cursor::new(Vec::new()))?;

        assert_eq!(writer.format(), Format::Cbq);
        assert!(!writer.is_paired());
        assert!(writer.has_quality());
        assert!(writer.has_headers());
        Ok(())
    }

    #[test]
    fn test_build_cbq_writer_negative_compression_level() -> Result<()> {
        let writer = BinseqWriterBuilder::new(Format::Cbq)
            .compression_level(-3)
            .build(Cursor::new(Vec::new()))?;
        let BinseqWriter::Cbq(writer) = writer else {
            unreachable!()
        };
        assert_eq!(writer.compression_level(), -3);
        Ok(())
    }

    #[test]
    fn test_push_and_finish_vbq() -> Result<()> {
        let mut writer = BinseqWriterBuilder::new(Format::Vbq)
            .segments(1)
            .quality(false)
            .headers(false)
            .build(Cursor::new(Vec::new()))?;

        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGT"));

        let written = writer.push(record)?;
        assert!(written);

        writer.finish()?;
        Ok(())
    }

    /// A settled CBQ writer's per-thread writers code every block alike, so an ordered
    /// parallel write gives the same bytes whatever the thread count, even for tags whose
    /// best coding varies between blocks and a tag first seen after the sample.
    #[test]
    fn test_settled_tags_are_thread_count_independent() -> Result<()> {
        let tags = |i: usize| {
            let mut b = crate::TagBuf::new();
            let s = if i < 1500 {
                format!("m84014_240128/{}/ccs", 1000 + i * 3) // tokenizes
            } else {
                format!("{:x}", (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15)) // noise
            };
            b.push_str(b"im", s.as_bytes())
                .push_int(b"zm", i64::try_from(i * 7 % 1000).unwrap());
            // first seen after the sample, its best coding changes halfway
            if i > 800 {
                let x = if i < 1700 { i % 9 } else { i * 7919 % 100_003 };
                b.push_int(b"XN", i64::try_from(x).unwrap());
            }
            b
        };
        let write = |threads: usize| -> Result<Vec<u8>> {
            let mut out = Vec::new();
            let mut global = BinseqWriterBuilder::new(Format::Cbq)
                .segments(1)
                .quality(false)
                .headers(false)
                .block_size(4096)
                .build(&mut out)?;
            let BinseqWriter::Cbq(w) = &mut global else {
                unreachable!()
            };
            for i in 0..100 {
                let t = tags(i);
                w.push_sample(
                    SequencingRecord::new()
                        .segment(SequencingSegment::new(b"ACGT"))
                        .tags(t.as_bytes()),
                )?;
            }
            w.settle_codec_policies()?;
            let mut workers: Vec<_> = (0..threads)
                .map(|_| global.new_headless_buffer())
                .collect::<Result<_>>()?;
            // batches of 300 records (several blocks) go to the workers in turn and are
            // ingested in order
            for (batch, start) in (0..3000).step_by(300).enumerate() {
                let worker = &mut workers[batch % threads];
                for i in start..start + 300 {
                    let t = tags(i);
                    worker.push(
                        SequencingRecord::new()
                            .segment(SequencingSegment::new(b"ACGT"))
                            .tags(t.as_bytes()),
                    )?;
                }
                global.ingest(worker)?;
            }
            global.finish()?;
            drop(global);
            Ok(out)
        };
        let one = write(1)?;
        assert_eq!(write(2)?, one);
        assert_eq!(write(8)?, one);
        Ok(())
    }

    /// Only CBQ stores tags; BQ and VBQ reject a record with them.
    #[test]
    fn test_bq_vbq_reject_tags() -> Result<()> {
        for format in [Format::Bq, Format::Vbq] {
            let mut writer = BinseqWriterBuilder::new(format)
                .slen(4)
                .segments(1)
                .build(Cursor::new(Vec::new()))?;
            let seg = SequencingSegment::new(b"ACGT");
            assert!(
                writer
                    .push(SequencingRecord::new().segment(seg).tags(b"NMC\x01"))
                    .is_err()
            );
            assert!(writer.push(SequencingRecord::new().segment(seg))?);
        }
        Ok(())
    }

    #[test]
    fn test_push_and_finish_cbq() -> Result<()> {
        let mut writer = BinseqWriterBuilder::new(Format::Cbq)
            .segments(1)
            .quality(false)
            .headers(false)
            .build(Cursor::new(Vec::new()))?;

        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGT"));

        let written = writer.push(record)?;
        assert!(written);

        writer.finish()?;
        Ok(())
    }

    #[test]
    fn test_push_and_finish_bq() -> Result<()> {
        let mut writer = BinseqWriterBuilder::new(Format::Bq)
            .slen(12)
            .segments(1)
            .build(Cursor::new(Vec::new()))?;

        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGT"));

        let written = writer.push(record)?;
        assert!(written);

        writer.finish()?;
        Ok(())
    }

    #[test]
    fn test_new_headless_buffer_vbq() -> Result<()> {
        let global = BinseqWriterBuilder::new(Format::Vbq)
            .segments(2)
            .quality(true)
            .headers(true)
            .build(Cursor::new(Vec::new()))?;

        let local = global.new_headless_buffer()?;

        assert_eq!(local.format(), Format::Vbq);
        assert!(local.is_paired());
        assert!(local.has_quality());
        assert!(local.has_headers());
        Ok(())
    }

    #[test]
    fn test_new_headless_buffer_cbq() -> Result<()> {
        let zstd = cbq::CodecPolicy::Fixed(cbq::Codec::Zstd);
        let global = BinseqWriterBuilder::new(Format::Cbq)
            .segments(1)
            .quality(true)
            .codec_policy(cbq::Attribute::Quality, zstd)
            .compression_level(5)
            .build(Cursor::new(Vec::new()))?;

        let local = global.new_headless_buffer()?;

        assert_eq!(local.format(), Format::Cbq);
        assert!(!local.is_paired());
        assert!(local.has_quality());
        let BinseqWriter::Cbq(w) = local else {
            unreachable!()
        };
        assert_eq!(w.codec_policy(cbq::Attribute::Quality), zstd);
        assert_eq!(w.codec_policy(cbq::Attribute::Seq), cbq::CodecPolicy::Auto);
        assert_eq!(w.compression_level(), 5);
        Ok(())
    }

    #[test]
    fn test_new_headless_buffer_bq() -> Result<()> {
        let global = BinseqWriterBuilder::new(Format::Bq)
            .slen(100)
            .xlen(150)
            .segments(2)
            .build(Cursor::new(Vec::new()))?;

        let local = global.new_headless_buffer()?;

        assert_eq!(local.format(), Format::Bq);
        assert!(local.is_paired());
        Ok(())
    }

    #[test]
    fn test_ingest_vbq() -> Result<()> {
        let mut global = BinseqWriterBuilder::new(Format::Vbq)
            .segments(1)
            .quality(false)
            .headers(false)
            .build(Cursor::new(Vec::new()))?;

        let mut local = global.new_headless_buffer()?;

        // Write to local
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGT"));
        local.push(record)?;

        // Ingest into global
        global.ingest(&mut local)?;
        global.finish()?;

        Ok(())
    }

    #[test]
    fn test_ingest_cbq() -> Result<()> {
        let mut global = BinseqWriterBuilder::new(Format::Cbq)
            .segments(1)
            .quality(false)
            .headers(false)
            .build(Cursor::new(Vec::new()))?;

        let mut local = global.new_headless_buffer()?;

        // Write to local
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGT"));
        local.push(record)?;

        // Ingest into global
        global.ingest(&mut local)?;
        global.finish()?;

        Ok(())
    }

    #[test]
    fn test_ingest_bq() -> Result<()> {
        let mut global = BinseqWriterBuilder::new(Format::Bq)
            .slen(12)
            .segments(1)
            .build(Cursor::new(Vec::new()))?;

        let mut local = global.new_headless_buffer()?;

        // Write to local
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGT"));
        local.push(record)?;

        // Ingest into global
        global.ingest(&mut local)?;
        global.finish()?;

        Ok(())
    }

    #[test]
    fn test_ingest_format_mismatch() -> Result<()> {
        let mut global = BinseqWriterBuilder::new(Format::Vbq)
            .segments(1)
            .build(Cursor::new(Vec::new()))?;

        let mut local = BinseqWriterBuilder::new(Format::Cbq)
            .segments(1)
            .headless(true)
            .build(Vec::new())?;

        let result = global.ingest(&mut local);
        assert!(result.is_err());

        Ok(())
    }

    // ==================== Record Specification Tests ====================
    //
    // These tests verify that writers correctly handle records with different
    // levels of specification relative to the writer's configuration:
    // - Under-specified: record is missing data the writer needs (should error)
    // - Over-specified: record has extra data the writer ignores (should succeed)
    // - Correctly-specified: record matches writer config exactly (should succeed)

    /// Helper to create a minimal single-end record (sequence only)
    fn minimal_single_record() -> SequencingRecord<'static> {
        SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGTACGTACGTACGTACGTACGT"))
    }

    /// Helper to create a minimal paired record (sequences only)
    fn minimal_paired_record() -> SequencingRecord<'static> {
        SequencingRecord::new()
            .segment(SequencingSegment::new(b"ACGTACGTACGTACGTACGTACGTACGTACGT"))
            .segment(SequencingSegment::new(b"TGCATGCATGCATGCATGCATGCATGCATGCA"))
    }

    /// Helper to create a fully-specified single-end record
    fn full_single_record() -> SequencingRecord<'static> {
        SequencingRecord::new()
            .segment(
                SequencingSegment::new(b"ACGTACGTACGTACGTACGTACGTACGTACGT")
                    .qual(b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII")
                    .header(b"read1"),
            )
            .flag(42)
    }

    /// Helper to create a fully-specified paired record
    fn full_paired_record() -> SequencingRecord<'static> {
        SequencingRecord::new()
            .segment(
                SequencingSegment::new(b"ACGTACGTACGTACGTACGTACGTACGTACGT")
                    .qual(b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII")
                    .header(b"read1"),
            )
            .segment(
                SequencingSegment::new(b"TGCATGCATGCATGCATGCATGCATGCATGCA")
                    .qual(b"JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ")
                    .header(b"read2"),
            )
            .flag(42)
    }

    // ==================== Writer x Record Specification Matrix ====================

    type RecordFn = fn() -> SequencingRecord<'static>;

    #[test]
    fn test_record_specification_matrix() -> Result<()> {
        // (format, paired, quality, headers, flags, record, expect_ok)
        //
        // - Under-specified: record is missing data the writer needs -> error
        // - Over-specified: record has extra data the writer ignores -> success
        // - Correctly-specified: record matches writer config exactly -> success
        // BQ ignores quality/headers settings entirely.
        #[rustfmt::skip]
        let cases: &[(Format, bool, bool, bool, bool, RecordFn, bool)] = &[
            (Format::Vbq, false, false, false, false, minimal_single_record, true),
            (Format::Vbq, false, false, false, false, full_single_record,    true),
            (Format::Vbq, false, true,  true,  true,  minimal_single_record, false),
            (Format::Vbq, false, true,  true,  true,  full_single_record,    true),
            (Format::Vbq, true,  false, false, false, minimal_single_record, false),
            (Format::Vbq, false, false, false, false, minimal_paired_record, true),
            (Format::Vbq, true,  false, false, false, full_paired_record,    true),
            (Format::Vbq, true,  true,  true,  true,  full_paired_record,    true),
            (Format::Cbq, false, false, false, false, minimal_single_record, true),
            (Format::Cbq, false, false, false, false, full_single_record,    true),
            (Format::Cbq, false, true,  true,  true,  minimal_single_record, false),
            (Format::Cbq, false, true,  true,  true,  full_single_record,    true),
            (Format::Cbq, true,  false, false, false, minimal_single_record, false),
            (Format::Cbq, false, false, false, false, minimal_paired_record, true),
            (Format::Cbq, true,  false, false, false, full_paired_record,    true),
            (Format::Cbq, true,  true,  true,  true,  full_paired_record,    true),
            (Format::Bq,  false, false, false, false, minimal_single_record, true),
            (Format::Bq,  false, false, false, false, full_single_record,    true),
            (Format::Bq,  false, true,  false, false, minimal_single_record, true),
            (Format::Bq,  false, true,  false, false, full_single_record,    true),
            (Format::Bq,  true,  false, false, false, minimal_single_record, false),
            (Format::Bq,  false, false, false, false, minimal_paired_record, true),
            (Format::Bq,  true,  false, false, false, full_paired_record,    true),
            (Format::Bq,  true,  true,  false, true,  full_paired_record,    true),
        ];

        for &(format, paired, quality, headers, flags, record, expect_ok) in cases {
            let mut builder = BinseqWriterBuilder::new(format)
                .segments(1 + u8::from(paired))
                .quality(quality)
                .headers(headers)
                .flags(flags);
            // BQ is fixed-length: sequence lengths come from the header
            if matches!(format, Format::Bq) {
                builder = builder.slen(32);
                if paired {
                    builder = builder.xlen(32);
                }
            }
            let mut writer = builder.build(Cursor::new(Vec::new()))?;

            let case = format!(
                "{format:?} paired={paired} quality={quality} headers={headers} flags={flags}"
            );
            let result = writer.push(record());
            if expect_ok {
                assert!(result.unwrap_or_else(|e| panic!("{case}: {e}")), "{case}");
                writer.finish()?;
            } else {
                assert!(result.is_err(), "{case}: expected error");
            }
        }
        Ok(())
    }

    #[test]
    fn test_bq_ignores_quality_flag() -> Result<()> {
        // BQ format doesn't support quality scores; the setting is ignored
        let writer = BinseqWriterBuilder::new(Format::Bq)
            .slen(32)
            .quality(true)
            .build(Cursor::new(Vec::new()))?;
        assert!(!writer.has_quality());
        Ok(())
    }

    // ==================== Configured Size Calculation Tests ====================

    #[test]
    fn test_configured_size_cbq_single_minimal() {
        let record = minimal_single_record();
        // 32 nucleotides = 1 u64 word = 8 bytes
        let size = record.configured_size_cbq(1, false, false, false);
        assert_eq!(size, 8);
    }

    #[test]
    fn test_configured_size_cbq_single_with_flags() {
        let record = full_single_record();
        // 32 nucleotides = 8 bytes + 8 bytes flag
        let size = record.configured_size_cbq(1, true, false, false);
        assert_eq!(size, 16);
    }

    #[test]
    fn test_configured_size_cbq_single_with_all() {
        let record = full_single_record();
        // 32 nucleotides = 8 bytes
        // + 8 bytes flag
        // + 5 bytes header ("read1")
        // + 32 bytes quality
        let size = record.configured_size_cbq(1, true, true, true);
        assert_eq!(size, 8 + 8 + 5 + 32);
    }

    #[test]
    fn test_configured_size_cbq_paired_minimal() {
        let record = full_paired_record();
        // s_seq: 32 nucleotides = 8 bytes
        // x_seq: 32 nucleotides = 8 bytes
        let size = record.configured_size_cbq(2, false, false, false);
        assert_eq!(size, 16);
    }

    #[test]
    fn test_configured_size_cbq_paired_with_all() {
        let record = full_paired_record();
        // s_seq: 32 nucleotides = 8 bytes
        // x_seq: 32 nucleotides = 8 bytes
        // flag: 8 bytes
        // s_header: 5 bytes ("read1")
        // x_header: 5 bytes ("read2")
        // s_qual: 32 bytes
        // x_qual: 32 bytes
        let size = record.configured_size_cbq(2, true, true, true);
        assert_eq!(size, 8 + 8 + 8 + 5 + 5 + 32 + 32);
    }

    #[test]
    fn test_configured_size_cbq_paired_record_single_writer() {
        // A paired record being written to a single-end writer
        // should only count R1 data
        let record = full_paired_record();
        let size = record.configured_size_cbq(1, true, true, true);
        // Only s_seq (8) + flag (8) + s_header (5) + s_qual (32)
        assert_eq!(size, 8 + 8 + 5 + 32);
    }

    #[test]
    fn test_configured_size_vbq_single_minimal() {
        use bitnuc_deprec::BitSize;
        let record = minimal_single_record();
        // s_len (8) + x_len (8) + s_seq (32 nucs = 1 word = 8 bytes)
        let size = record.configured_size_vbq(false, false, false, false, BitSize::Two);
        assert_eq!(size, 16 + 8);
    }

    #[test]
    fn test_configured_size_vbq_single_with_flags() {
        use bitnuc_deprec::BitSize;
        let record = full_single_record();
        // s_len (8) + x_len (8) + flag (8) + s_seq (8)
        let size = record.configured_size_vbq(false, true, false, false, BitSize::Two);
        assert_eq!(size, 16 + 8 + 8);
    }

    #[test]
    fn test_configured_size_vbq_single_with_all() {
        use bitnuc_deprec::BitSize;
        let record = full_single_record();
        // s_len (8) + x_len (8) + flag (8) + s_seq (8) + s_qual (32) + s_header_len (8) + s_header (5)
        let size = record.configured_size_vbq(false, true, true, true, BitSize::Two);
        assert_eq!(size, 16 + 8 + 8 + 32 + 8 + 5);
    }

    #[test]
    fn test_configured_size_vbq_paired_minimal() {
        use bitnuc_deprec::BitSize;
        let record = full_paired_record();
        // s_len (8) + x_len (8) + s_seq (8) + x_seq (8)
        let size = record.configured_size_vbq(true, false, false, false, BitSize::Two);
        assert_eq!(size, 16 + 8 + 8);
    }

    #[test]
    fn test_configured_size_vbq_paired_with_all() {
        use bitnuc_deprec::BitSize;
        let record = full_paired_record();
        // s_len (8) + x_len (8) + flag (8) + s_seq (8) + x_seq (8)
        // + s_qual (32) + x_qual (32)
        // + s_header_len (8) + s_header (5) + x_header_len (8) + x_header (5)
        let size = record.configured_size_vbq(true, true, true, true, BitSize::Two);
        assert_eq!(size, 16 + 8 + 8 + 8 + 32 + 32 + 8 + 5 + 8 + 5);
    }

    #[test]
    fn test_configured_size_vbq_paired_record_single_writer() {
        use bitnuc_deprec::BitSize;
        // A paired record being written to a single-end writer
        // should only count R1 data
        let record = full_paired_record();
        let size = record.configured_size_vbq(false, true, true, true, BitSize::Two);
        // s_len (8) + x_len (8) + flag (8) + s_seq (8) + s_qual (32) + s_header_len (8) + s_header (5)
        assert_eq!(size, 16 + 8 + 8 + 32 + 8 + 5);
    }

    #[test]
    fn test_configured_size_vbq_four_bit_encoding() {
        use bitnuc_deprec::BitSize;
        let record = minimal_single_record();
        // With 4-bit encoding: 2 nucleotides per byte, 16 per word
        // 32 nucleotides = 2 words = 16 bytes
        // s_len (8) + x_len (8) + s_seq (16)
        let size = record.configured_size_vbq(false, false, false, false, BitSize::Four);
        assert_eq!(size, 16 + 16);
    }

    // ==================== Multiple Records Tests ====================

    #[test]
    fn test_vbq_multiple_records_mixed_specification() -> Result<()> {
        // Writer configured minimally, records over-specified
        let mut writer = BinseqWriterBuilder::new(Format::Vbq)
            .segments(1)
            .quality(false)
            .headers(false)
            .flags(false)
            .build(Cursor::new(Vec::new()))?;

        // Push minimal record
        assert!(writer.push(minimal_single_record())?);
        // Push full record (over-specified, should work)
        assert!(writer.push(full_single_record())?);
        // Push paired record (over-specified, R2 ignored)
        assert!(writer.push(full_paired_record())?);

        writer.finish()?;
        Ok(())
    }

    #[test]
    fn test_cbq_multiple_records_mixed_specification() -> Result<()> {
        // Writer configured minimally, records over-specified
        let mut writer = BinseqWriterBuilder::new(Format::Cbq)
            .segments(1)
            .quality(false)
            .headers(false)
            .flags(false)
            .build(Cursor::new(Vec::new()))?;

        // Push minimal record
        assert!(writer.push(minimal_single_record())?);
        // Push full record (over-specified, should work)
        assert!(writer.push(full_single_record())?);
        // Push paired record (over-specified, R2 ignored)
        assert!(writer.push(full_paired_record())?);

        writer.finish()?;
        Ok(())
    }

    #[test]
    fn test_bq_multiple_records_mixed_specification() -> Result<()> {
        // Writer configured minimally, records over-specified
        let mut writer = BinseqWriterBuilder::new(Format::Bq)
            .slen(32)
            .segments(1)
            .quality(false)
            .flags(false)
            .build(Cursor::new(Vec::new()))?;

        // Push minimal record
        assert!(writer.push(minimal_single_record())?);
        // Push full record (over-specified, should work)
        assert!(writer.push(full_single_record())?);
        // Push paired record (over-specified, R2 ignored)
        assert!(writer.push(full_paired_record())?);

        writer.finish()?;
        Ok(())
    }

    #[test]
    fn test_format_from_str() {
        for (names, format) in [
            (["bq", "BQ", "b"], Format::Bq),
            (["vbq", "VBQ", "v"], Format::Vbq),
            (["cbq", "CBQ", "c"], Format::Cbq),
        ] {
            for name in names {
                assert_eq!(name.parse::<Format>(), Ok(format));
            }
        }
        assert!("fastq".parse::<Format>().is_err());
    }

    /// Bytes of an empty file written by `builder`.
    fn empty_file(builder: BinseqWriterBuilder) -> Result<Vec<u8>> {
        let mut out = Vec::new();
        builder.build(&mut out)?.finish()?;
        Ok(out)
    }

    /// A builder made from a file's header writes the same header.
    #[test]
    #[allow(deprecated)]
    fn test_from_header_round_trips() -> Result<()> {
        let bq_file = empty_file(
            BinseqWriterBuilder::new(Format::Bq)
                .paired(true)
                .slen(31)
                .xlen(17)
                .bitsize(BitSize::Four)
                .flags(true)
                .policy(Policy::SetToA),
        )?;
        let bq = bq::FileHeader::from_buffer(&bq_file)?;
        let again = empty_file(BinseqWriterBuilder::from_bq_header(bq))?;
        assert_eq!(bq::FileHeader::from_buffer(&again)?, bq);
        assert_eq!((bq.slen, bq.xlen, bq.bits), (31, 17, BitSize::Four));

        let vbq_file = empty_file(
            BinseqWriterBuilder::new(Format::Vbq)
                .segments(2)
                .quality(false)
                .headers(true)
                .flags(true)
                .compression(false)
                .block_size(8192)
                .bitsize(BitSize::Four),
        )?;
        let read_vbq = |b: &[u8]| vbq::FileHeader::from_reader(&mut &b[..]);
        let vbq = read_vbq(&vbq_file)?;
        assert_eq!(
            read_vbq(&empty_file(BinseqWriterBuilder::from_vbq_header(vbq))?)?,
            vbq
        );
        assert!(!vbq.compressed && !vbq.qual && vbq.headers && vbq.paired);
        assert_eq!(vbq.block, 8192);

        let cbq_file = empty_file(
            BinseqWriterBuilder::new(Format::Cbq)
                .segments(3)
                .quality(false)
                .flags(true)
                .block_size(1 << 16),
        )?;
        let cbq = cbq::FileHeader::from_bytes(&cbq_file)?;
        let again = empty_file(BinseqWriterBuilder::from_cbq_header(cbq))?;
        assert_eq!(cbq::FileHeader::from_bytes(&again)?, cbq);
        assert_eq!(cbq.num_segments(), 3);
        Ok(())
    }

    /// Records survive `flush` and `ingest_completed` (an `ingest` outside CBQ).
    #[test]
    fn test_flush_and_ingest_completed_all_formats() -> Result<()> {
        let dir = tempfile::tempdir()?;
        for format in [Format::Bq, Format::Vbq, Format::Cbq] {
            let path = dir.path().join(format!("x{}", format.extension()));
            let mut global = BinseqWriterBuilder::new(format)
                .slen(12)
                .build(std::fs::File::create(&path)?)?;
            let rec = || SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGT"));
            global.push(rec())?;
            global.flush()?;
            let mut local = global.new_headless_buffer()?;
            local.push(rec())?;
            global.ingest_completed(&mut local)?;
            global.ingest(&mut local)?; // drains whatever ingest_completed left
            global.push(rec())?;
            global.finish()?;
            let reader = crate::BinseqReader::new(&path)?;
            assert_eq!(reader.num_records()?, Some(3), "{format:?}");
        }
        Ok(())
    }
}
