use std::error::Error as StdError;

/// Custom Result type for binseq operations, wrapping the custom [`Error`] type
pub type Result<T> = std::result::Result<T, Error>;

/// The main error type for the binseq library, encompassing all possible error cases
/// that can occur during binary sequence operations.
#[derive(thiserror::Error, Debug)]
#[non_exhaustive]
pub enum Error {
    /// Errors related to file and block headers
    #[error("Error processing header: {0}")]
    HeaderError(#[from] HeaderError),

    /// Errors related to the CBQ format
    #[error("Error processing CBQ: {0}")]
    CbqError(#[from] CbqError),

    /// Errors that occur during write operations
    #[error("Error writing file: {0}")]
    WriteError(#[from] WriteError),

    /// Errors that occur during read operations
    #[error("Error reading file: {0}")]
    ReadError(#[from] ReadError),

    /// Errors related to file indexing
    #[error("Error processing Index: {0}")]
    IndexError(#[from] IndexError),

    /// Standard I/O errors
    #[error("Error with IO: {0}")]
    IoError(#[from] std::io::Error),

    /// UTF-8 conversion errors
    #[error("Error with UTF8: {0}")]
    Utf8Error(#[from] std::str::Utf8Error),

    /// Errors related to determining the BINSEQ format of a file
    #[error("Error determining BINSEQ format: {0}")]
    FormatError(#[from] FormatError),

    /// Nucleotide encoding/decoding errors from `bitnuc`
    ///
    /// Boxed so that `bitnuc` upgrades are not breaking changes to this type.
    #[error("Bitnuc error: {0}")]
    BitnucError(Box<dyn StdError + Send + Sync>),

    /// Conversion errors from anyhow errors
    #[cfg(feature = "anyhow")]
    #[error("Generic error: {0}")]
    AnyhowError(#[from] anyhow::Error),

    /// Tag bytes that are not well-formed SAM/BAM aux fields
    #[error("Malformed tags: {0}")]
    MalformedTags(&'static str),

    /// Generic errors for other unexpected situations
    #[error("Generic error: {0}")]
    GenericError(#[from] Box<dyn StdError + Send + Sync>),
}

impl From<bitnuc_deprec::Error> for Error {
    fn from(err: bitnuc_deprec::Error) -> Self {
        Self::BitnucError(Box::new(err))
    }
}

impl From<bitnuc::BitnucError> for Error {
    fn from(err: bitnuc::BitnucError) -> Self {
        Self::BitnucError(Box::new(err))
    }
}

/// Errors specific to processing and validating binary sequence headers
#[derive(thiserror::Error, Debug)]
#[non_exhaustive]
pub enum HeaderError {
    /// The magic number in the header does not match the expected value
    #[error("Invalid magic number: {0}")]
    InvalidMagicNumber(u32),

    /// The format version in the header is not supported
    #[error("Invalid format version: {0}")]
    InvalidFormatVersion(u8),

    /// The reserved bytes in the header contain unexpected values
    #[error("Invalid reserved bytes")]
    InvalidReservedBytes,

    /// The bits in the header contain unexpected values
    #[error("Invalid bit size found in header: {0} - expecting [2,4]")]
    InvalidBitSize(u8),

    /// The size of the data does not match what was specified in the header
    #[error("Invalid number of bytes provided: {0}. Expected: {1}")]
    InvalidSize(usize, usize),

    /// A required sequence length was not provided when building the header
    #[error("Missing sequence length")]
    MissingSequenceLength,
}

/// Errors that can occur while reading binary sequence data
#[derive(thiserror::Error, Debug)]
#[non_exhaustive]
pub enum ReadError {
    /// The file being read is not a regular file (e.g., it might be a directory or special file)
    #[error("File is not regular")]
    IncompatibleFile,

    /// The file appears to be truncated or corrupted
    #[error(
        "Number of bytes in file does not match expectation - possibly truncated at byte pos {0}"
    )]
    FileTruncation(usize),

    /// Attempted to access a record index that is beyond the available range
    #[error("Requested record index ({requested_index}) is out of record range ({max_index})")]
    OutOfRange {
        requested_index: usize,
        max_index: usize,
    },

    #[error("Invalid range specified: start ({start}) is greater than end ({end})")]
    InvalidRange { start: usize, end: usize },

    /// End of stream was reached while reading
    #[error("End of stream reached")]
    EndOfStream,

    /// A partial record was encountered at the end of a stream
    #[error("Partial record at end of stream ({0} bytes)")]
    PartialRecord(usize),

    /// A block header contains an invalid magic number
    #[error("Unexpected Block Magic Number found: {0} at position {1}")]
    InvalidBlockMagicNumber(u64, usize),

    /// Reached the end of the file unexpectedly while reading a block
    #[error("Unable to find an expected full block at position {0}")]
    UnexpectedEndOfFile(usize),

    /// The file metadata doesn't match the expected VBQ format
    #[error("Unexpected file metadata")]
    InvalidFileType,

    /// Missing the index end magic number
    #[error("Missing index end magic number")]
    MissingIndexEndMagic,
}

/// Errors that can occur while writing binary sequence data
#[derive(thiserror::Error, Debug)]
#[non_exhaustive]
pub enum WriteError {
    /// Error between configuration of writer and incoming sequencing record
    #[error(
        "Cannot push record ({attribute}: {actual}) with writer configuration ({attribute}: {expected})"
    )]
    ConfigurationMismatch {
        attribute: &'static str,
        expected: bool,
        actual: bool,
    },

    #[error("Cannot ingest writer with incompatible formats")]
    FormatMismatch,

    #[error(
        "Missing required sequence length, expected (primary: {exp_primary}, extended: {exp_extended}), got (primary: {obs_primary}, extended: {obs_extended})"
    )]
    MissingSequenceLength {
        exp_primary: bool,
        exp_extended: bool,
        obs_primary: bool,
        obs_extended: bool,
    },

    /// The length of the sequence being written does not match the header
    #[error("Sequence length ({got}) does not match the header ({expected})")]
    UnexpectedSequenceLength { expected: u32, got: usize },

    /// The sequence contains invalid nucleotide characters
    #[error("Invalid nucleotides found in sequence: {0}")]
    InvalidNucleotideSequence(String),

    /// Attempted to write data without first setting up the header
    #[error("Missing header in writer builder")]
    MissingHeader,

    /// A record is too large to fit in a block of the configured size
    #[error(
        "Encountered a record with embedded size {0} but the maximum block size is {1}. Rerun with increased block size."
    )]
    RecordSizeExceedsMaximumBlockSize(usize, usize),

    /// A CBQ writer was used while it held a codec sample
    #[error("Cannot {0} a CBQ writer holding a codec sample; call settle_codec_policies first")]
    CodecSamplePending(&'static str),

    /// A CBQ writer was finished while blocks handed out by `ingest_deferred` were not yet submitted
    #[error("CBQ writer finished with {0} deferred blocks never submitted")]
    DeferredBlocksPending(usize),

    /// `ingest_deferred` / `submit` were called out of protocol (see `ColumnarBlockWriter::ingest_deferred`)
    #[error("CBQ deferred ingest misuse: {0}")]
    DeferredMisuse(&'static str),

    /// A CBQ writer was sampled for codecs after records were pushed to it
    #[error("Cannot sample codecs on a CBQ writer that already holds records")]
    CodecSampleAfterRecords,

    /// Attempted to ingest blocks with a different size than expected
    #[error(
        "Incompatible block sizes encountered in BlockWriter Ingest. Found ({1}) Expected ({0})"
    )]
    IncompatibleBlockSizes(usize, usize),

    /// Attempted to ingest data with an incompatible header
    #[error("Incompatible headers found in vbq::Writer::ingest. Found ({1:?}) Expected ({0:?})")]
    IncompatibleHeaders(crate::vbq::FileHeader, crate::vbq::FileHeader),

    /// A record has fewer segments than the writer writes
    #[error("Record has {found} segments, but the writer writes {expected}")]
    SegmentCount { expected: usize, found: usize },

    /// A record built with `SequencingRecord::segment` has more segments than it can hold
    #[error("Record has {found} segments; use SequencingRecord::from_segments for more than {max}")]
    TooManySegments { found: usize, max: usize },

    /// BQ and VBQ store at most two segments per record
    #[error("{format:?} stores at most 2 segments per record, not {segments}")]
    UnsupportedSegments {
        format: crate::write::Format,
        segments: usize,
    },

    /// Only CBQ stores metadata
    #[error("{0:?} cannot store metadata; write CBQ")]
    UnsupportedMetadata(crate::write::Format),

    /// A segment's quality scores are not as long as its sequence
    #[error("Segment {segment} has {qual} quality scores for {seq} bases")]
    QualityLength {
        segment: usize,
        seq: usize,
        qual: usize,
    },

    /// FASTX encoding was attempted on an empty input file
    #[cfg(feature = "paraseq")]
    #[error("Empty FASTX file")]
    EmptyFastxFile,

    /// FASTX encoding was attempted without any input
    #[cfg(feature = "paraseq")]
    #[error("Builder not provided with any input")]
    MissingInput,

    /// FASTX input groups hold different numbers of files (`group` is 0-based)
    #[cfg(feature = "paraseq")]
    #[error("FASTX input group {group} has {found} files, but the first has {expected}")]
    InputGroupSize {
        group: usize,
        expected: usize,
        found: usize,
    },

    /// FASTX inputs mix FASTA and FASTQ
    #[cfg(feature = "paraseq")]
    #[error("FASTX inputs mix FASTA and FASTQ")]
    MixedFastxFormats,
}

/// Errors related to VBQ file indexing
#[derive(thiserror::Error, Debug)]
#[non_exhaustive]
pub enum IndexError {
    /// The magic number in the index doesn't match the expected value
    #[error("Invalid magic number: {0}")]
    InvalidMagicNumber(u64),

    /// Invalid reserved bytes in the index header
    #[error("Invalid reserved bytes in index header")]
    InvalidReservedBytes,
}

#[derive(thiserror::Error, Debug)]
#[non_exhaustive]
pub enum CbqError {
    #[error(
        "Record size ({record_size}) exceeds maximum block size ({max_block_size}) - Try increasing block size."
    )]
    ExceedsMaximumBlockSize {
        max_block_size: usize,
        record_size: usize,
    },

    #[error("Cannot ingest block of size {other_block_size} into block of size {self_block_size}")]
    CannotIngestBlock {
        self_block_size: usize,
        other_block_size: usize,
    },

    /// Attempting to write a record into a full block
    #[error(
        "Block(size: {block_size}) will be exceeded by record size {record_size}. Current size: {current_size}"
    )]
    BlockFull {
        current_size: usize,
        record_size: usize,
        block_size: usize,
    },

    #[error("Invalid block header MAGIC found")]
    InvalidBlockHeaderMagic,

    #[error("Invalid file header MAGIC found")]
    InvalidFileHeaderMagic,

    /// The file was written by a newer CBQ format version than this library supports
    #[error("Unsupported CBQ file version {found} (this library supports up to {supported})")]
    UnsupportedFileVersion { found: u8, supported: u8 },

    /// A block was written by a newer CBQ format version than this library supports
    #[error("Unsupported CBQ block version {found} (this library supports up to {supported})")]
    UnsupportedBlockVersion { found: u8, supported: u8 },

    #[error("Invalid index header MAGIC found")]
    InvalidIndexHeaderMagic,

    #[error("Invalid index footer MAGIC found")]
    InvalidIndexFooterMagic,

    #[error("Unable to cast bytes to Index - likely an alignment error")]
    IndexCastingError,

    /// A column uses a codec this library does not support
    #[error("Unsupported codec id {codec} for CBQ column {attribute:?}")]
    UnsupportedCodec {
        attribute: crate::cbq::Attribute,
        codec: u8,
    },

    /// A block header's stored checksum does not match its contents
    #[error("CBQ block header checksum mismatch (corrupt file)")]
    BlockHeaderChecksumMismatch,

    /// A column's stored checksum does not match its bytes
    #[error("CBQ column {0:?} checksum mismatch (corrupt file)")]
    ColumnChecksumMismatch(crate::cbq::Attribute),

    /// A column decoded to a different size than the block requires
    #[error("CBQ column {attribute:?} has length {found}, expected {expected}")]
    ColumnLengthMismatch {
        attribute: crate::cbq::Attribute,
        expected: u64,
        found: u64,
    },

    /// The file's `block_size` exceeds the limit this reader allows
    #[error(
        "block_size {block_size} bytes exceeds this reader's limit of {limit} bytes; raise it with {setting}"
    )]
    BlockSizeExceedsLimit {
        block_size: u64,
        limit: u64,
        setting: &'static str,
    },

    /// A block is structurally invalid
    #[error("Malformed CBQ block: {0}")]
    MalformedBlock(&'static str),

    /// The file header is structurally invalid
    #[error("Malformed CBQ file header: {0}")]
    MalformedFileHeader(&'static str),

    /// The embedded index is structurally invalid
    #[error("Malformed CBQ index: {0}")]
    MalformedIndex(&'static str),

    /// The metadata section after the file header is malformed
    #[error("Malformed CBQ metadata: {0}")]
    MalformedMetadata(&'static str),

    /// The metadata section's stored checksum does not match its bytes
    #[error("CBQ metadata checksum mismatch")]
    MetadataChecksumMismatch,

    /// Metadata that cannot be written (empty or duplicate key, too large)
    #[error("Invalid CBQ metadata: {0}")]
    InvalidMetadata(String),

    /// The index's stored checksum does not match its compressed bytes
    #[error("CBQ index checksum mismatch (corrupt file)")]
    IndexChecksumMismatch,

    /// A writer string cannot be recorded in the file header
    #[error("Invalid CBQ writer string: {0}")]
    InvalidWriterString(&'static str),

    /// A stream ended before its index: the writer stopped early or the data was cut off
    #[error(
        "CBQ stream ended without its index after byte {offset} (truncated file?); use Reader::allow_truncated to read it anyway"
    )]
    Truncated { offset: u64 },
}

#[derive(thiserror::Error, Debug)]
#[non_exhaustive]
pub enum FormatError {
    /// The BINSEQ format could not be determined from a file's magic bytes
    #[error("Unable to determine BINSEQ format from magic bytes in file: {0}")]
    UnrecognizedMagicBytes(String),

    /// The format can only be read from a file, not from a stream
    #[error("{0:?} can't be read from a stream; only CBQ can (write the stream to a file first)")]
    StreamUnsupported(crate::write::Format),
}

/// Trait for converting arbitrary errors into `Error`
pub trait IntoBinseqError {
    fn into_binseq_error(self) -> Error;
}

// Implement conversion for Box<dyn Error>
impl<E> IntoBinseqError for E
where
    E: StdError + Send + Sync + 'static,
{
    fn into_binseq_error(self) -> Error {
        Error::GenericError(Box::new(self))
    }
}

#[cfg(test)]
mod testing {
    use super::*;
    use thiserror::Error;

    #[derive(Error, Debug)]
    pub enum MyError {
        #[error("Custom error: {0}")]
        CustomError(String),
    }

    #[test]
    fn test_into_binseq_error() {
        let my_error = MyError::CustomError(String::from("some error"));
        let binseq_error = my_error.into_binseq_error();
        assert!(matches!(binseq_error, Error::GenericError(_)));
    }

    #[test]
    fn test_error_from_sub_error() {
        let error: Error = HeaderError::InvalidMagicNumber(0x1234).into();
        assert!(matches!(error, Error::HeaderError(_)));
    }
}
