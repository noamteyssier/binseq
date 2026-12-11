//! BQ writer for encoding nucleotide sequences into fixed-length binary records.

#![allow(deprecated)] // implements the deprecated BQ writer

use std::io::Write;

use super::FileHeader;
use crate::{
    Policy, SequencingRecord,
    encoder::Encoder,
    error::{Result, WriteError},
};

/// Writes a buffer of u64 values to a writer in little-endian format
fn write_buffer<W: Write>(writer: &mut W, ebuf: &[u64]) -> Result<()> {
    ebuf.iter()
        .try_for_each(|&x| writer.write_all(&x.to_le_bytes()))?;
    Ok(())
}

/// Builder for configured [`Writer`] instances
///
/// # Examples
///
/// ```
/// # use binseq::{Policy, Result};
/// # use binseq::bq::{FileHeaderBuilder, WriterBuilder};
/// # fn main() -> Result<()> {
/// let header = FileHeaderBuilder::new().slen(100).build()?;
/// let writer = WriterBuilder::default()
///     .header(header)
///     .policy(Policy::SetToA)
///     .headless(false)
///     .build(Vec::new())?;
/// # Ok(())
/// # }
/// ```
#[deprecated(
    since = "0.12.0",
    note = "BQ is lossy (no qualities, headers or N); write CBQ instead. Reading BQ files stays supported."
)]
#[derive(Default)]
pub struct WriterBuilder {
    /// Required header defining sequence lengths and format
    header: Option<FileHeader>,
    /// Policy for handling invalid nucleotides
    policy: Option<Policy>,
    /// Headless mode (skip writing the header) for parallel writing
    headless: Option<bool>,
}
impl WriterBuilder {
    #[must_use]
    pub fn header(mut self, header: FileHeader) -> Self {
        self.header = Some(header);
        self
    }

    #[must_use]
    pub fn policy(mut self, policy: Policy) -> Self {
        self.policy = Some(policy);
        self
    }

    #[must_use]
    pub fn headless(mut self, headless: bool) -> Self {
        self.headless = Some(headless);
        self
    }

    pub fn build<W: Write>(self, inner: W) -> Result<Writer<W>> {
        let Some(header) = self.header else {
            return Err(WriteError::MissingHeader.into());
        };
        Writer::new(
            inner,
            header,
            self.policy.unwrap_or_default(),
            self.headless.unwrap_or(false),
        )
    }
}

/// Writer for BQ files
///
/// Headless mode skips writing the file header, for parallel writing where
/// only one writer should emit it.
#[derive(Clone)]
#[deprecated(
    since = "0.12.0",
    note = "BQ is lossy (no qualities, headers or N); write CBQ instead. Reading BQ files stays supported."
)]
pub struct Writer<W: Write> {
    /// The underlying writer for output
    inner: W,

    /// Header defining sequence lengths and format
    header: FileHeader,

    /// Encoder for converting sequences to binary format
    encoder: Encoder,

    /// Whether this writer is in headless mode (header not written)
    headless: bool,
}
impl<W: Write> Writer<W> {
    /// Creates a new `Writer`; prefer [`WriterBuilder`] for most uses.
    pub fn new(mut inner: W, header: FileHeader, policy: Policy, headless: bool) -> Result<Self> {
        if !headless {
            header.write_bytes(&mut inner)?;
        }
        Ok(Self {
            inner,
            header,
            encoder: Encoder::with_policy(header.bits, policy),
            headless,
        })
    }

    /// Returns whether the header is paired-end.
    pub fn is_paired(&self) -> bool {
        self.header.is_paired()
    }

    /// Returns the header of the writer
    pub fn header(&self) -> FileHeader {
        self.header
    }

    /// Returns the N-policy of the writer
    pub fn policy(&self) -> Policy {
        self.encoder.policy()
    }

    /// Writes a [`SequencingRecord`], returning `false` if it was skipped
    /// due to invalid nucleotides.
    ///
    /// BQ does not store quality scores or headers; those fields are ignored. A record
    /// with tags is an error (only CBQ stores them).
    pub fn push(&mut self, record: SequencingRecord) -> Result<bool> {
        // a single-end writer ignores any second segment
        record.validate(
            1 + usize::from(self.header.is_paired()),
            false,
            false,
            false,
        )?;

        if !record.tags.is_empty() {
            return Err(WriteError::ConfigurationMismatch {
                attribute: "tags",
                expected: false,
                actual: true,
            }
            .into());
        }

        // BQ records are fixed-length: validate against the header
        if record.s_seq().len() != self.header.slen as usize {
            return Err(WriteError::UnexpectedSequenceLength {
                expected: self.header.slen,
                got: record.s_seq().len(),
            }
            .into());
        }
        if self.header.is_paired() {
            let xlen = record.x_seq().unwrap_or_default().len();
            if xlen != self.header.xlen as usize {
                return Err(WriteError::UnexpectedSequenceLength {
                    expected: self.header.xlen,
                    got: xlen,
                }
                .into());
            }
        }

        // encode first: a record skipped by the policy must not leave its flag behind
        let encoded = if self.header.is_paired() {
            self.encoder
                .encode_paired(record.s_seq(), record.x_seq().unwrap_or_default())?
                .map(|(sbuffer, xbuffer)| (sbuffer, Some(xbuffer)))
        } else {
            self.encoder
                .encode_single(record.s_seq())?
                .map(|sbuffer| (sbuffer, None))
        };
        let Some((sbuffer, xbuffer)) = encoded else {
            return Ok(false);
        };
        if self.header.flags {
            self.inner
                .write_all(&record.flag.unwrap_or(0).to_le_bytes())?;
        }
        write_buffer(&mut self.inner, sbuffer)?;
        if let Some(xbuffer) = xbuffer {
            write_buffer(&mut self.inner, xbuffer)?;
        }
        Ok(true)
    }

    /// Consumes the writer and returns the underlying writer
    pub fn into_inner(self) -> W {
        self.inner
    }

    /// Gets a mutable reference to the underlying writer
    pub fn by_ref(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Flushes any buffered data to the underlying writer
    pub fn flush(&mut self) -> Result<()> {
        self.inner.flush()?;
        Ok(())
    }

    /// Checks if this writer is in headless mode (header not written)
    pub fn is_headless(&self) -> bool {
        self.headless
    }

    /// Drains another writer's buffer into this writer's output, for
    /// combining parallel writers.
    pub fn ingest(&mut self, other: &mut Writer<Vec<u8>>) -> Result<()> {
        let other_inner = other.by_ref();
        self.inner.write_all(other_inner)?;
        other_inner.clear();
        Ok(())
    }
}

#[cfg(test)]
mod testing {

    use std::{fs::File, io::BufWriter};

    use super::*;
    use crate::bq::{FileHeaderBuilder, SIZE_HEADER};
    use crate::{SequencingRecord, SequencingSegment};

    #[test]
    fn test_headless() -> Result<()> {
        let inner = Vec::new();
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(32).build()?)
            .headless(true)
            .build(inner)?;
        assert!(writer.is_headless());
        let inner = writer.by_ref();
        assert!(inner.is_empty());
        Ok(())
    }

    #[test]
    fn test_not_headless() -> Result<()> {
        let inner = Vec::new();
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(32).build()?)
            .build(inner)?;
        assert!(!writer.is_headless());
        let inner = writer.by_ref();
        assert_eq!(inner.len(), SIZE_HEADER);
        Ok(())
    }

    #[test]
    fn test_stdout() -> Result<()> {
        let writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(32).build()?)
            .build(std::io::stdout())?;
        assert!(!writer.is_headless());
        Ok(())
    }

    #[test]
    fn test_to_path() -> Result<()> {
        let path = "test_to_path.file";
        let inner = File::create(path).map(BufWriter::new)?;
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(32).build()?)
            .build(inner)?;
        assert!(!writer.is_headless());
        let inner = writer.by_ref();
        inner.flush()?;

        // delete file
        std::fs::remove_file(path)?;

        Ok(())
    }

    // ==================== Length Validation Tests ====================

    #[test]
    fn test_push_wrong_length() -> Result<()> {
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).build()?)
            .build(Vec::new())?;
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGT"));
        assert!(writer.push(record).is_err());
        Ok(())
    }

    #[test]
    fn test_push_wrong_extended_length() -> Result<()> {
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).xlen(8).build()?)
            .build(Vec::new())?;
        let record = SequencingRecord::new()
            .segment(SequencingSegment::new(b"ACGTACGT"))
            .segment(SequencingSegment::new(b"ACGT"));
        assert!(writer.push(record).is_err());
        Ok(())
    }

    // ==================== WriterBuilder Tests ====================

    #[test]
    fn test_writer_builder_missing_header() {
        let result = WriterBuilder::default().build(Vec::new());
        assert!(result.is_err());
    }

    // ==================== push() Tests ====================

    #[test]
    fn test_push_single() -> Result<()> {
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).build()?)
            .build(Vec::new())?;
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGT"));
        assert!(writer.push(record)?);
        Ok(())
    }

    #[test]
    fn test_push_single_invalid_skipped() -> Result<()> {
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).build()?)
            .build(Vec::new())?;
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"NNNNNNNN"));
        assert!(!writer.push(record)?);
        Ok(())
    }

    #[test]
    fn test_push_paired() -> Result<()> {
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).xlen(8).build()?)
            .build(Vec::new())?;
        let record = SequencingRecord::new()
            .segment(SequencingSegment::new(b"ACGTACGT"))
            .segment(SequencingSegment::new(b"TTGGCCAA"));
        assert!(writer.push(record)?);
        Ok(())
    }

    #[test]
    fn test_push_paired_invalid_skipped() -> Result<()> {
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).xlen(8).build()?)
            .build(Vec::new())?;
        let record = SequencingRecord::new()
            .segment(SequencingSegment::new(b"NNNNNNNN"))
            .segment(SequencingSegment::new(b"TTGGCCAA"));
        assert!(!writer.push(record)?);
        Ok(())
    }

    #[test]
    fn test_push_paired_mismatch() -> Result<()> {
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).xlen(8).build()?)
            .build(Vec::new())?;
        // Writer expects paired records but record has no x_seq
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGT"));
        let result = writer.push(record);
        assert!(result.is_err());
        Ok(())
    }

    #[test]
    fn test_push_with_flag() -> Result<()> {
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).flags(true).build()?)
            .build(Vec::new())?;
        let record = SequencingRecord::new()
            .segment(SequencingSegment::new(b"ACGTACGT"))
            .flag(99);
        assert!(writer.push(record)?);
        Ok(())
    }

    // ==================== Writer Misc Tests ====================

    #[test]
    fn test_writer_flush() -> Result<()> {
        let mut writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).build()?)
            .build(Vec::new())?;
        writer.flush()?;
        Ok(())
    }

    #[test]
    fn test_writer_ingest() -> Result<()> {
        let mut main_writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).build()?)
            .build(Vec::new())?;

        let header = main_writer.header();
        let mut other_writer = WriterBuilder::default()
            .header(header)
            .headless(true)
            .build(Vec::new())?;

        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGT"));
        other_writer.push(record)?;

        main_writer.ingest(&mut other_writer)?;
        assert!(other_writer.by_ref().is_empty());
        assert_eq!(main_writer.by_ref().len(), SIZE_HEADER + 8);
        Ok(())
    }

    #[test]
    fn test_writer_policy_accessor() -> Result<()> {
        let writer = WriterBuilder::default()
            .header(FileHeaderBuilder::new().slen(8).build()?)
            .policy(Policy::SetToA)
            .build(Vec::new())?;
        assert!(matches!(writer.policy(), Policy::SetToA));
        Ok(())
    }

    #[test]
    fn test_skipped_record_writes_no_flag() -> Result<()> {
        // the default policy skips sequences with `N`
        let header = FileHeaderBuilder::new().slen(4).flags(true).build()?;
        let mut writer = WriterBuilder::default().header(header).build(Vec::new())?;
        let skipped = [SequencingSegment::new(b"ACGN")];
        assert!(!writer.push(SequencingRecord::from_segments(&skipped, Some(1)))?);
        let kept = [SequencingSegment::new(b"ACGT")];
        assert!(writer.push(SequencingRecord::from_segments(&kept, Some(2)))?);
        let bytes = writer.into_inner();
        // header, then one record: flag + one word
        assert_eq!(bytes.len(), crate::bq::SIZE_HEADER + 16);
        assert_eq!(&bytes[crate::bq::SIZE_HEADER..][..8], &2u64.to_le_bytes());
        Ok(())
    }
}
