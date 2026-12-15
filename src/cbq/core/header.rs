use std::fmt::Display;

use bytemuck::{Pod, Zeroable};

use crate::{Result, error::CbqError};

use super::{DEFAULT_BLOCK_SIZE, FILE_MAGIC, FILE_VERSION, MAX_METADATA_LEN, MIN_METADATA_LEN};

/// Version 1: records are paired. Version 2 stores the segment count instead and requires
/// this bit to be clear.
pub const PRESENCE_PAIRED: u64 = 1 << 0;

/// Records have quality scores
pub const PRESENCE_QUALITIES: u64 = 1 << 1;

/// Records have headers
pub const PRESENCE_HEADERS: u64 = 1 << 2;

/// Records have flags
pub const PRESENCE_FLAGS: u64 = 1 << 3;

/// The presence bits a version 2 file may set; any other bit is rejected.
const PRESENCE_V2: u64 = PRESENCE_QUALITIES | PRESENCE_HEADERS | PRESENCE_FLAGS;

/// The file header for a CBQ file.
///
/// This is stored identically in memory and on disk.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Zeroable, Pod)]
#[repr(C)]
pub struct FileHeader {
    // File Type Metadata (8 bytes)
    /// File magic number
    magic: [u8; 7],
    /// File version number
    pub version: u8,

    // Data presence flags (8 bytes)
    /// A bitfield indicating which data fields are present in the file
    pub presence_flags: u64,

    // Configuration (16 bytes)
    /// Version 1: the zstd compression level as a little-endian `u64` (an `i32` in its low
    /// bytes). Version 2: `num_segments u8` (at least 1), 3 reserved zero bytes, then
    /// `metadata_len u32`: the size of the metadata section that follows this header.
    config: [u8; 8],
    /// block size in bytes
    pub block_size: u64,

    /// Name and version of the library that wrote the file, ASCII padded with NUL bytes,
    /// e.g. `binseq-0.12.0`. All NUL means unknown (every version 1 file).
    writer: [u8; 32],
}

/// The writer string binseq records in the files it writes.
pub(crate) const WRITER: &str = concat!("binseq-", env!("CARGO_PKG_VERSION"));
impl Default for FileHeader {
    fn default() -> Self {
        let mut header = Self {
            magic: *FILE_MAGIC,
            version: FILE_VERSION,
            presence_flags: 0,
            config: [1, 0, 0, 0, 0, 0, 0, 0],
            block_size: DEFAULT_BLOCK_SIZE,
            writer: [0; 32],
        };
        header
            .set_writer(WRITER)
            .expect("binseq's writer string fits");
        header.set_headers();
        header.set_qualities();
        header
    }
}

/// Flag getters and setters
impl FileHeader {
    pub fn set_qualities(&mut self) {
        self.presence_flags |= PRESENCE_QUALITIES;
    }
    pub fn set_headers(&mut self) {
        self.presence_flags |= PRESENCE_HEADERS;
    }
    pub fn set_flags(&mut self) {
        self.presence_flags |= PRESENCE_FLAGS;
    }

    /// Segments per record (at least 1). Version 1 files have 2 if paired, else 1.
    #[inline]
    #[must_use]
    pub fn num_segments(&self) -> usize {
        if self.version == 1 {
            1 + usize::from(self.presence_flags & PRESENCE_PAIRED != 0)
        } else {
            usize::from(self.config[0])
        }
    }

    /// Returns true if records have more than one segment.
    #[deprecated(since = "0.12.0", note = "use `num_segments()`")]
    #[must_use]
    pub fn is_paired(&self) -> bool {
        self.num_segments() > 1
    }
    #[inline]
    #[must_use]
    pub fn has_qualities(&self) -> bool {
        self.presence_flags & PRESENCE_QUALITIES != 0
    }
    #[inline]
    #[must_use]
    pub fn has_headers(&self) -> bool {
        self.presence_flags & PRESENCE_HEADERS != 0
    }
    #[inline]
    #[must_use]
    pub fn has_flags(&self) -> bool {
        self.presence_flags & PRESENCE_FLAGS != 0
    }
}

impl Display for FileHeader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "CBQ {{ version: {}, segments: {}, qualities: {}, headers: {}, flags: {}, block_size: {}, writer: {} }}",
            self.version,
            self.num_segments(),
            self.has_qualities(),
            self.has_headers(),
            self.has_flags(),
            self.block_size,
            self.writer().unwrap_or("unknown"),
        )
    }
}

impl FileHeader {
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        bytemuck::bytes_of(self)
    }

    /// Parses a header from the start of `bytes` (which may extend past it).
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let bytes = bytes
            .get(..size_of::<Self>())
            .ok_or(CbqError::MalformedFileHeader("truncated file header"))?;
        let header: Self = bytemuck::pod_read_unaligned(bytes);
        if header.magic != *FILE_MAGIC {
            return Err(CbqError::InvalidFileHeaderMagic.into());
        }
        // version 0 was never written; 1 and 2 are the only versions
        if header.version == 0 || header.version > FILE_VERSION {
            return Err(CbqError::UnsupportedFileVersion {
                found: header.version,
                supported: FILE_VERSION,
            }
            .into());
        }
        if header.version >= 2 {
            if header.config[0] == 0 {
                return Err(CbqError::MalformedFileHeader("zero segments").into());
            }
            if header.config[1..4] != [0; 3] {
                return Err(CbqError::MalformedFileHeader("nonzero reserved bytes").into());
            }
            let len = header.metadata_len();
            if len > MAX_METADATA_LEN || (len != 0 && len < MIN_METADATA_LEN) {
                return Err(CbqError::MalformedFileHeader("invalid metadata length").into());
            }
            if header.presence_flags & !PRESENCE_V2 != 0 {
                return Err(CbqError::MalformedFileHeader("unknown presence flags").into());
            }
        }
        Ok(header)
    }

    /// The size in bytes of the metadata section after this header (0: none).
    #[must_use]
    pub fn metadata_len(&self) -> u32 {
        let [.., a, b, c, d] = self.config;
        if self.version == 1 {
            0
        } else {
            u32::from_le_bytes([a, b, c, d])
        }
    }

    pub(crate) fn set_metadata_len(&mut self, len: u32) {
        self.config[4..].copy_from_slice(&len.to_le_bytes());
    }

    /// The file offset of the first block: after the header and its metadata.
    #[must_use]
    pub fn data_start(&self) -> u64 {
        (size_of::<Self>() as u64) + u64::from(self.metadata_len())
    }

    /// The zstd level recorded in a version 1 file header (`None` for version 2, which
    /// records levels per column; see [`Column::codec_param`](crate::cbq::Column::codec_param)).
    #[must_use]
    pub fn v1_compression_level(&self) -> Option<i32> {
        let [a, b, c, d, ..] = self.config;
        (self.version == 1).then_some(i32::from_le_bytes([a, b, c, d]))
    }

    /// The writer string (e.g. `binseq-0.12.0`), or `None` if unknown or not UTF-8.
    ///
    /// Informational only: it is never validated, so any value may appear.
    #[must_use]
    pub fn writer(&self) -> Option<&str> {
        let len = self.writer.iter().position(|&b| b == 0).unwrap_or(32);
        std::str::from_utf8(&self.writer[..len])
            .ok()
            .filter(|s| !s.is_empty())
    }

    /// Leniently parses the writer string as `library-major.minor.patch` (any suffix after
    /// the patch number, such as `-rc1`, is ignored). `None` if it does not match.
    #[must_use]
    pub fn writer_version(&self) -> Option<(&str, u16, u16, u16)> {
        let writer = self.writer()?;
        writer.match_indices('-').find_map(|(i, _)| {
            let mut parts = writer[i + 1..].splitn(3, '.');
            let major = parts.next()?.parse().ok()?;
            let minor = parts.next()?.parse().ok()?;
            let patch = parts.next()?;
            let end = patch
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(patch.len());
            Some((&writer[..i], major, minor, patch[..end].parse().ok()?))
        })
    }

    /// Sets the writer string. Fails if it is not printable ASCII or longer than 32 bytes.
    pub fn set_writer(&mut self, writer: &str) -> Result<()> {
        if writer.len() > self.writer.len() {
            return Err(CbqError::InvalidWriterString("longer than 32 bytes").into());
        }
        if !writer.bytes().all(|b| b.is_ascii_graphic() || b == b' ') {
            return Err(CbqError::InvalidWriterString("not printable ASCII").into());
        }
        self.writer = [0; 32];
        self.writer[..writer.len()].copy_from_slice(writer.as_bytes());
        Ok(())
    }
}

/// Builder for a [`FileHeader`](crate::cbq::FileHeader).
///
/// Defaults: one segment, headers and qualities on, flags off, and
/// [`DEFAULT_BLOCK_SIZE`](crate::cbq::DEFAULT_BLOCK_SIZE). The zstd level is a writer
/// setting ([`ColumnarBlockWriter::set_compression_level`](crate::cbq::ColumnarBlockWriter::set_compression_level)).
#[derive(Clone, Copy, Debug)]
pub struct FileHeaderBuilder {
    header: FileHeader,
}

impl Default for FileHeaderBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl FileHeaderBuilder {
    #[must_use]
    pub fn new() -> Self {
        Self {
            header: FileHeader::default(),
        }
    }

    /// Target uncompressed block size in bytes
    #[must_use]
    pub fn block_size(mut self, block_size: usize) -> Self {
        self.header.block_size = block_size as u64;
        self
    }

    /// Segments per record (at least 1; clamped up from 0).
    #[must_use]
    pub fn segments(mut self, num_segments: u8) -> Self {
        self.header.config[0] = num_segments.max(1);
        self
    }

    /// Shorthand for `segments(2)` (paired) or `segments(1)`.
    #[must_use]
    pub fn paired(self, paired: bool) -> Self {
        self.segments(1 + u8::from(paired))
    }

    #[must_use]
    pub fn flags(self, flags: bool) -> Self {
        self.presence(PRESENCE_FLAGS, flags)
    }

    #[must_use]
    pub fn headers(self, headers: bool) -> Self {
        self.presence(PRESENCE_HEADERS, headers)
    }

    #[must_use]
    pub fn qualities(self, qualities: bool) -> Self {
        self.presence(PRESENCE_QUALITIES, qualities)
    }

    fn presence(mut self, bit: u64, on: bool) -> Self {
        if on {
            self.header.presence_flags |= bit;
        } else {
            self.header.presence_flags &= !bit;
        }
        self
    }

    #[must_use]
    pub fn build(self) -> FileHeader {
        self.header
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Error;

    #[test]
    fn test_from_bytes_rejects_newer_version() {
        let mut header = FileHeader::default();
        assert!(FileHeader::from_bytes(header.as_bytes()).is_ok());

        header.version = FILE_VERSION + 1;
        assert!(matches!(
            FileHeader::from_bytes(header.as_bytes()),
            Err(Error::CbqError(CbqError::UnsupportedFileVersion { .. }))
        ));
    }

    /// Pins the version 2 layout: changing it breaks every written file.
    #[test]
    fn test_v2_golden_bytes() {
        let header = FileHeaderBuilder::new()
            .segments(4)
            .block_size(4096)
            .build();
        let mut expected = Vec::new();
        expected.extend_from_slice(b"CBQFILE\x02");
        expected.extend_from_slice(&6u64.to_le_bytes()); // qualities | headers
        expected.extend_from_slice(&[4, 0, 0, 0, 0, 0, 0, 0]); // num_segments | reserved
        expected.extend_from_slice(&4096u64.to_le_bytes());
        expected.extend_from_slice(WRITER.as_bytes());
        expected.resize(64, 0);
        assert_eq!(header.as_bytes(), expected);
        let parsed = FileHeader::from_bytes(&expected).unwrap();
        assert_eq!(parsed, header);
        assert_eq!(parsed.num_segments(), 4);
        assert!(FileHeader::from_bytes(&expected[..63]).is_err());

        let rejects = |at: usize, value: u8| {
            let mut bytes = expected.clone();
            bytes[at] = value;
            FileHeader::from_bytes(&bytes).is_err()
        };
        assert!(rejects(16, 0), "zero segments");
        assert!(rejects(17, 1) && rejects(19, 1), "reserved bytes");
        // metadata_len (bytes 20..24): 0, or at least a count and a checksum, at most 16 MiB
        assert!(rejects(20, 11) && rejects(23, 2), "metadata length");
        let mut with_metadata = expected.clone();
        with_metadata[20] = 12;
        let parsed = FileHeader::from_bytes(&with_metadata).unwrap();
        assert_eq!((parsed.metadata_len(), parsed.data_start()), (12, 76));
        assert!(rejects(8, 7), "the v1 paired bit");
        assert!(rejects(8, 6 | 16), "an unknown presence bit");
        assert!(
            rejects(7, 0) && rejects(7, 3),
            "versions other than 1 and 2"
        );

        // v1: the paired bit gives the segments and those bytes hold the zstd level
        let mut v1 = expected.clone();
        v1[7] = 1;
        v1[8] = 7; // paired | qualities | headers
        v1[16] = 3;
        let v1 = FileHeader::from_bytes(&v1).unwrap();
        assert_eq!(v1.num_segments(), 2);
        assert_eq!(v1.v1_compression_level(), Some(3));
        assert_eq!(header.v1_compression_level(), None);
    }

    #[test]
    fn test_writer_string() {
        let mut header = FileHeader::default();
        assert_eq!(header.writer(), Some(WRITER));
        let (lib, ..) = header.writer_version().unwrap();
        assert_eq!(lib, "binseq");

        header.set_writer("my-tool-1.20.3-rc1").unwrap();
        assert_eq!(header.writer_version(), Some(("my-tool", 1, 20, 3)));
        let max = "x".repeat(32);
        header.set_writer(&max).unwrap();
        assert_eq!(header.writer(), Some(max.as_str()));
        assert_eq!(header.writer_version(), None);
        assert!(header.set_writer(&"x".repeat(33)).is_err());
        assert!(header.set_writer("nul\0").is_err());
        header.set_writer("").unwrap();
        assert_eq!(header.writer(), None);
    }

    #[test]
    fn test_builder_defaults_and_toggles() {
        let header = FileHeaderBuilder::new().build();
        assert_eq!(header, FileHeader::default());
        assert!(header.has_headers() && header.has_qualities());
        assert!(header.num_segments() == 1 && !header.has_flags());

        let header = FileHeaderBuilder::new()
            .paired(true)
            .flags(true)
            .headers(false)
            .qualities(false)
            .build();
        assert!(header.num_segments() == 2 && header.has_flags());
        assert_eq!(
            FileHeaderBuilder::new().segments(0).build().num_segments(),
            1
        );
        assert!(!header.has_headers() && !header.has_qualities());
    }

    #[test]
    #[allow(deprecated)]
    fn test_flags_segments_and_display() {
        let mut header = FileHeaderBuilder::default()
            .segments(3)
            .qualities(false)
            .headers(false)
            .block_size(4096)
            .build();
        assert!(header.is_paired() && !header.has_flags());
        header.set_qualities();
        header.set_headers();
        header.set_flags();
        assert!(header.has_qualities() && header.has_headers() && header.has_flags());
        assert_eq!(
            header.to_string(),
            format!(
                "CBQ {{ version: {FILE_VERSION}, segments: 3, qualities: true, headers: true, \
                 flags: true, block_size: 4096, writer: {WRITER} }}"
            )
        );

        header.writer = [0; 32];
        header.version = 1; // segments come from the paired flag
        header.presence_flags &= !PRESENCE_PAIRED;
        assert_eq!(header.num_segments(), 1);
        assert!(header.to_string().ends_with("writer: unknown }"));
        header.presence_flags |= PRESENCE_PAIRED;
        assert_eq!(header.num_segments(), 2);
    }
}
