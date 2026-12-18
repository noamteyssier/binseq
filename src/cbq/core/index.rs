use std::io::Read;

use bytemuck::{Pod, Zeroable};
use xxhash_rust::xxh3::xxh3_64;
use zstd::stream::copy_encode;

use crate::{Result, error::CbqError};

use super::{BlockHeader, FileHeader, INDEX_MAGIC};

/// The header for a compressed index.
///
/// On disk (little-endian): `magic "CBQINDEX" | u_bytes u64 | z_bytes u64`, followed in
/// file version 2 by `checksum u64` (xxh3-64 of the compressed index bytes).
#[derive(Debug, Clone, Copy, Zeroable, Pod)]
#[repr(C)]
pub struct IndexHeader {
    /// Magic number identifying the index format
    magic: [u8; 8],

    /// Number of bytes in the uncompressed index
    pub(crate) u_bytes: u64,

    /// Number of bytes in the compressed index
    pub(crate) z_bytes: u64,

    /// xxh3-64 of the compressed index (file version 2 only; 0 in version 1)
    pub(crate) checksum: u64,
}
impl IndexHeader {
    /// Size of the version 1 header, enough to recognize the magic of either version.
    pub(crate) const V1_LEN: usize = 24;

    /// Creates a new index header for the compressed index `z_index`
    #[must_use]
    pub fn new(u_bytes: u64, z_index: &[u8]) -> Self {
        Self {
            magic: *INDEX_MAGIC,
            u_bytes,
            z_bytes: z_index.len() as u64,
            checksum: xxh3_64(z_index),
        }
    }

    /// Size of the serialized header in a file of the given version
    #[must_use]
    pub fn encoded_len(version: u8) -> usize {
        if version >= 2 {
            size_of::<Self>()
        } else {
            Self::V1_LEN
        }
    }

    /// The serialized header for a file of the given version
    #[must_use]
    pub fn to_bytes(&self, version: u8) -> &[u8] {
        &bytemuck::bytes_of(self)[..Self::encoded_len(version)]
    }

    /// Parses a header for a file of the given version from the start of `bytes`
    pub fn from_bytes(bytes: &[u8], version: u8) -> Result<Self> {
        let len = Self::encoded_len(version);
        let bytes = bytes
            .get(..len)
            .ok_or(CbqError::MalformedIndex("truncated index header"))?;
        let mut header = Self::zeroed();
        bytemuck::bytes_of_mut(&mut header)[..len].copy_from_slice(bytes);
        if header.magic != *INDEX_MAGIC {
            return Err(CbqError::InvalidIndexHeaderMagic.into());
        }
        Ok(header)
    }

    /// Verifies and decompresses the index stored in `z_index` of the file `file`,
    /// requiring every block offset to lie in `file.data_start()..data_end` (the start of
    /// the index header).
    pub(crate) fn decode(&self, z_index: &[u8], file: &FileHeader, data_end: u64) -> Result<Index> {
        let version = file.version;
        let malformed = |msg| CbqError::MalformedIndex(msg);
        if z_index.len() as u64 != self.z_bytes {
            return Err(malformed("compressed size mismatch").into());
        }
        if !cfg!(fuzzing) && version >= 2 && xxh3_64(z_index) != self.checksum {
            return Err(CbqError::IndexChecksumMismatch.into());
        }
        // each 16-byte range points at a distinct block, which is larger than 16 bytes
        if !self.u_bytes.is_multiple_of(16) || self.u_bytes > data_end {
            return Err(malformed("invalid uncompressed size").into());
        }
        let mut bytes = Vec::new();
        zstd::stream::read::Decoder::new(z_index)?
            .take(self.u_bytes + 1)
            .read_to_end(&mut bytes)?;
        if bytes.len() as u64 != self.u_bytes {
            return Err(malformed("uncompressed size mismatch").into());
        }
        let index = Index::from_bytes(&bytes)?;
        let mut min = file.data_start();
        for range in &index.ranges {
            if range.offset < min || range.offset >= data_end {
                return Err(malformed("block offset out of order or out of bounds").into());
            }
            min = range.offset + 1;
        }
        Ok(index)
    }
}

/// The footer for a compressed index.
///
/// This is stored identically in memory and on disk.
#[derive(Debug, Clone, Copy, Zeroable, Pod)]
#[repr(C)]
pub struct IndexFooter {
    /// Number of bytes in the compressed index
    pub(crate) bytes: u64,

    /// Magic number identifying the index format
    magic: [u8; 8],
}

impl IndexFooter {
    /// Creates a new index footer
    #[must_use]
    pub fn new(bytes: u64) -> Self {
        Self {
            bytes,
            magic: *INDEX_MAGIC,
        }
    }
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        bytemuck::bytes_of(self)
    }
    /// Parses a footer from the start of `bytes`
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let bytes = bytes
            .get(..size_of::<Self>())
            .ok_or(CbqError::MalformedIndex("truncated index footer"))?;
        let footer: Self = bytemuck::pod_read_unaligned(bytes);
        if footer.magic != *INDEX_MAGIC {
            return Err(CbqError::InvalidIndexFooterMagic.into());
        }
        Ok(footer)
    }
}

/// An index of block ranges for quick lookups
#[derive(Clone)]
pub struct Index {
    pub(crate) ranges: Vec<BlockRange>,
}
impl Index {
    /// Builds the index from a list of block headers, the first starting at `data_start`
    /// ([`FileHeader::data_start`]).
    #[must_use]
    pub fn from_block_headers(block_headers: &[BlockHeader], data_start: u64) -> Self {
        let mut offset = data_start;
        let mut cumulative_records = 0;
        let mut ranges = Vec::default();
        for block_header in block_headers {
            let range = BlockRange::new(offset, cumulative_records + block_header.num_records);
            offset += (block_header.encoded_len() + block_header.block_len()) as u64;
            cumulative_records += block_header.num_records;
            ranges.push(range);
        }
        Self { ranges }
    }

    /// Returns the byte representation of the index
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        bytemuck::cast_slice(&self.ranges)
    }

    /// Builds the index from a byte slice
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let (ranges, rest) = bytes.as_chunks::<16>();
        if !rest.is_empty() {
            return Err(CbqError::IndexCastingError.into());
        }
        let ranges: Vec<BlockRange> = ranges
            .iter()
            .map(|r| bytemuck::pod_read_unaligned(r))
            .collect();
        if !ranges.is_sorted_by_key(|r| r.cumulative_records) {
            return Err(CbqError::MalformedIndex("record counts out of order").into());
        }
        Ok(Self { ranges })
    }

    /// Loads the index of a whole CBQ file, whose header is `header`, from its tail.
    pub fn load(file: &[u8], header: &FileHeader) -> Result<Self> {
        let (version, file_header) = (header.version, header);
        let truncated = || CbqError::MalformedIndex("truncated file or index");
        let footer_start = file
            .len()
            .checked_sub(size_of::<IndexFooter>())
            .ok_or_else(truncated)?;
        let footer = IndexFooter::from_bytes(&file[footer_start..])?;
        let z_start = usize::try_from(footer.bytes)
            .ok()
            .and_then(|z| footer_start.checked_sub(z))
            .ok_or_else(truncated)?;
        let header_start = z_start
            .checked_sub(IndexHeader::encoded_len(version))
            .filter(|&start| start as u64 >= file_header.data_start())
            .ok_or_else(truncated)?;
        let header = IndexHeader::from_bytes(&file[header_start..], version)?;
        header.decode(
            &file[z_start..footer_start],
            file_header,
            header_start as u64,
        )
    }

    /// Returns the size of the index in bytes
    #[must_use]
    pub fn size(&self) -> u64 {
        self.as_bytes().len() as u64
    }

    /// Encodes the index into a ZSTD-compressed byte array
    pub fn encoded(&self) -> Result<Vec<u8>> {
        let mut encoded = Vec::default();
        copy_encode(self.as_bytes(), &mut encoded, 0)?;
        Ok(encoded)
    }

    /// Returns the number of records in the index
    #[must_use]
    pub fn num_records(&self) -> usize {
        self.ranges
            .last()
            .map_or(0, |range| range.cumulative_records as usize)
    }

    /// Returns the number of blocks in the index
    #[must_use]
    pub fn num_blocks(&self) -> usize {
        self.ranges.len()
    }

    /// The half-open range of absolute record IDs in a zero-based block.
    #[must_use]
    pub fn record_range(&self, block: usize) -> Option<std::ops::Range<u64>> {
        let end = self.ranges.get(block)?.cumulative_records;
        let start = block
            .checked_sub(1)
            .map_or(0, |i| self.ranges[i].cumulative_records);
        // defensive: `from_bytes` and `from_block_headers` already guarantee order
        (start <= end).then_some(start..end)
    }

    /// Locate an absolute record ID, skipping any empty blocks at the boundary.
    #[must_use]
    pub fn block_for_record(&self, id: u64) -> Option<usize> {
        let block = self
            .ranges
            .partition_point(|range| range.cumulative_records <= id);
        (block < self.ranges.len()).then_some(block)
    }

    pub fn iter_blocks(&self) -> impl Iterator<Item = BlockRange> + '_ {
        self.ranges.iter().copied()
    }

    /// Returns the average block size in bytes (0.0 for indexes with fewer than two blocks)
    #[must_use]
    pub fn average_block_size(&self) -> f64 {
        if self.ranges.len() < 2 {
            return 0.0;
        }
        let total: u64 = self
            .ranges
            .windows(2)
            .map(|pair| pair[1].offset - pair[0].offset)
            .sum();
        total as f64 / (self.ranges.len() - 1) as f64
    }

    /// Prints a debug summary of each block range to stdout
    pub fn pprint(&self) {
        for block in self.iter_blocks() {
            println!("{block:?}");
        }
    }
}

/// A block range stored in the [`Index`](crate::cbq::Index).
///
/// This is stored identically in memory and on disk.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Zeroable, Pod, Default)]
#[repr(C)]
pub struct BlockRange {
    /// Byte offset of this block
    pub(crate) offset: u64,

    /// Number of records up to and including this block
    pub(crate) cumulative_records: u64,
}
impl BlockRange {
    #[must_use]
    pub fn new(offset: u64, cumulative_records: u64) -> Self {
        Self {
            offset,
            cumulative_records,
        }
    }

    /// Byte offset of the block (its header) in the file
    #[must_use]
    pub fn offset(&self) -> u64 {
        self.offset
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indexed_boundaries() {
        let index = Index::from_bytes(&[]).unwrap();
        assert_eq!(index.record_range(0), None);
        assert_eq!(index.block_for_record(0), None);
        let index = Index {
            ranges: [0, 3, 3, 7, 9, 9]
                .into_iter()
                .enumerate()
                .map(|(i, n)| BlockRange::new(i as u64, n))
                .collect(),
        };
        for (block, expected) in [0..0, 0..3, 3..3, 3..7, 7..9, 9..9].into_iter().enumerate() {
            assert_eq!(index.record_range(block), Some(expected.clone()));
            for id in expected {
                assert_eq!(index.block_for_record(id), Some(block));
            }
        }
        assert_eq!(index.record_range(6), None);
        assert_eq!(index.record_range(usize::MAX), None);
        assert_eq!(index.block_for_record(9), None);
        assert_eq!(index.block_for_record(u64::MAX), None);
        let bad = [BlockRange::new(1, 3), BlockRange::new(2, 2)];
        assert!(Index::from_bytes(bytemuck::cast_slice(&bad)).is_err());
    }

    /// Pins the version 2 index header layout.
    #[test]
    fn test_v2_index_header_golden_bytes() {
        let header = IndexHeader::new(32, b"zz");
        let mut expected = b"CBQINDEX".to_vec();
        expected.extend_from_slice(&32u64.to_le_bytes());
        expected.extend_from_slice(&2u64.to_le_bytes());
        expected.extend_from_slice(&xxh3_64(b"zz").to_le_bytes());
        assert_eq!(header.to_bytes(2), expected);
        assert_eq!(header.to_bytes(1), &expected[..24]);
        assert_eq!(
            IndexHeader::from_bytes(&expected, 2).unwrap().checksum,
            xxh3_64(b"zz")
        );
        assert!(IndexHeader::from_bytes(&expected[..31], 2).is_err());
        assert_eq!(
            IndexHeader::from_bytes(&expected[..24], 1)
                .unwrap()
                .checksum,
            0
        );
    }

    /// `decode` accepts its own encoding and rejects each kind of inconsistency.
    #[test]
    fn test_index_decode_rejects_inconsistent_headers() {
        let file = FileHeader::default();
        let start = file.data_start();
        let index = Index {
            ranges: vec![
                BlockRange::new(start, 10),
                BlockRange::new(start + 200, 25),
                BlockRange::new(start + 500, 30),
            ],
        };
        let z = index.encoded().unwrap();
        let header = IndexHeader::new(index.size(), &z);
        let data_end = start + 1000;
        let decoded = header.decode(&z, &file, data_end).unwrap();
        assert_eq!(decoded.ranges, index.ranges);
        assert_eq!((decoded.num_records(), decoded.num_blocks()), (30, 3));
        assert!((decoded.average_block_size() - 250.0).abs() < 1e-9);

        let malformed = |r: Result<Index>, msg: &str| match r {
            Err(crate::Error::CbqError(CbqError::MalformedIndex(m))) => assert_eq!(m, msg),
            Err(e) => panic!("{msg}: got {e:?}"),
            Ok(_) => panic!("{msg}: decoded"),
        };
        malformed(
            header.decode(&z[..z.len() - 1], &file, data_end),
            "compressed size mismatch",
        );
        let mut longer = header;
        longer.u_bytes += 16;
        malformed(
            longer.decode(&z, &file, data_end),
            "uncompressed size mismatch",
        );
        malformed(
            header.decode(&z, &file, start + 400),
            "block offset out of order or out of bounds",
        );

        let mut bytes = header.to_bytes(2).to_vec();
        bytes[0] ^= 1;
        assert!(matches!(
            IndexHeader::from_bytes(&bytes, 2),
            Err(crate::Error::CbqError(CbqError::InvalidIndexHeaderMagic))
        ));
        assert!(matches!(
            Index::from_bytes(&[0; 15]),
            Err(crate::Error::CbqError(CbqError::IndexCastingError))
        ));
        let one = Index {
            ranges: vec![BlockRange::new(start, 1)],
        };
        assert!(one.average_block_size().abs() < f64::EPSILON);
    }
}
