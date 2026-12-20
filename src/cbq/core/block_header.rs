use std::io;

use bytemuck::{Pod, Zeroable};
use xxhash_rust::xxh3::xxh3_64;

use crate::{IntoBinseqError, Result, error::CbqError};

use super::codec::{Attribute, Codec};
use super::{BLOCK_MAGIC, BLOCK_VERSION};

/// On-disk prefix of a version 2 block header; followed by `n_cols` [`RawColumn`]s.
#[derive(Copy, Clone, Pod, Zeroable)]
#[repr(C)]
struct RawPrefix {
    magic: [u8; 3],
    version: u8,
    n_cols: u8,
    reserved: [u8; 3],
    num_records: u64,
    num_sequences: u64,
    nuclen: u64,
    /// xxh3-64 of this prefix (with this field zeroed) followed by the column entries
    header_checksum: u64,
}

/// On-disk column entry of a version 2 block header.
#[derive(Copy, Clone, Pod, Zeroable)]
#[repr(C)]
struct RawColumn {
    attribute: u8,
    codec: u8,
    /// Little-endian i32 (bytes keep the struct unpadded); see [`Column::codec_param`]
    codec_param: [u8; 4],
    reserved: [u8; 2],
    z_len: u64,
    raw_len: u64,
    /// xxh3-64 of the column's `z_len` stored bytes
    checksum: u64,
}

/// On-disk version 1 block header: seven zstd columns in fixed order.
#[derive(Copy, Clone, Pod, Zeroable)]
#[repr(C)]
struct RawHeaderV1 {
    magic: [u8; 3],
    version: u8,
    padding: [u8; 4],
    len_z_seq_len: u64,
    len_z_header_len: u64,
    len_z_npos: u64,
    len_z_seq: u64,
    len_z_flags: u64,
    len_z_headers: u64,
    len_z_qual: u64,
    nuclen: u64,
    len_nef: u64,
    num_records: u64,
    num_sequences: u64,
}

const PREFIX_LEN: usize = size_of::<RawPrefix>();
const COLUMN_LEN: usize = size_of::<RawColumn>();

/// One column of a block: an [`Attribute`] stored with a [`Codec`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Column {
    codec: u8,
    codec_param: i32,
    /// Offset of the column's stored bytes from the end of the block header
    pub(crate) offset: usize,
    /// Stored (compressed) size in bytes
    pub z_len: u64,
    /// Decoded size in bytes (0 for the headers column of version 1 blocks, which did not record it)
    pub raw_len: u64,
    /// xxh3-64 of the stored bytes (`None` in version 1 blocks)
    pub(crate) checksum: Option<u64>,
}

impl Column {
    /// The column's codec, or its raw id if this library does not know it.
    pub fn codec(&self) -> std::result::Result<Codec, u8> {
        Codec::from_u8(self.codec).ok_or(self.codec)
    }

    /// The codec parameter recorded by the writer: the level for [`Codec::Zstd`] columns,
    /// 0 for other codecs and for version 1 blocks. Informational; decoding never reads it.
    #[must_use]
    pub fn codec_param(&self) -> i32 {
        self.codec_param
    }
}

/// A block header for a [`ColumnarBlock`](crate::cbq::ColumnarBlock).
///
/// Version 2 layout (little-endian, 40-byte prefix then 32 bytes per column):
///
/// ```text
/// magic "BLK" | version u8 | n_cols u8 | reserved [3]
/// num_records u64 | num_sequences u64 | nuclen u64 | header_checksum u64
/// n_cols × { attribute u8 | codec u8 | codec_param i32 | reserved [2] | z_len u64 | raw_len u64 | checksum u64 }
/// ```
///
/// `codec_param` is the zstd level for zstd columns and must be 0 for other known codecs.
///
/// Columns appear in ascending attribute id, at most once each, and their stored bytes
/// follow the header in the same order. Absent columns are absent attributes.
///
/// Columns with attribute ids this library does not know are skipped: their bytes are
/// stepped over and their ids are reported by [`unknown_attributes`](Self::unknown_attributes).
/// New attributes are therefore additive only; anything else needs a new block version.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BlockHeader {
    version: u8,

    /// number of records in the block
    pub num_records: u64,

    /// Number of sequences in the block
    pub num_sequences: u64,

    /// full decoded length of the sequence block
    pub(crate) nuclen: u64,

    columns: [Option<Column>; Attribute::COUNT],

    /// Version 1 only: the separate zstd header-length column
    pub(crate) legacy_header_len: Option<Column>,

    /// Bitset of skipped unknown attribute ids
    unknown: [u64; 4],

    /// Total stored size of the skipped columns
    unknown_len: u64,

    /// Size of the serialized header in bytes
    encoded_len: usize,
}

impl BlockHeader {
    /// Bytes needed to learn the full header length with [`encoded_len_from`](Self::encoded_len_from).
    pub(crate) const PEEK_LEN: usize = PREFIX_LEN;

    /// Builds a version 2 header from columns given in ascending attribute order.
    pub(crate) fn new(
        num_records: u64,
        num_sequences: u64,
        nuclen: u64,
        columns: &[Option<Column>; Attribute::COUNT],
    ) -> Self {
        let n_cols = columns.iter().flatten().count();
        Self {
            version: BLOCK_VERSION,
            num_records,
            num_sequences,
            nuclen,
            columns: *columns,
            legacy_header_len: None,
            unknown: [0; 4],
            unknown_len: 0,
            encoded_len: PREFIX_LEN + n_cols * COLUMN_LEN,
        }
    }

    /// Builds a column entry for [`new`](Self::new); `level` is recorded for zstd columns.
    pub(crate) fn column(
        codec: Codec,
        level: i32,
        offset: usize,
        stored: &[u8],
        raw_len: usize,
    ) -> Column {
        Column {
            codec: codec as u8,
            codec_param: if codec == Codec::Zstd { level } else { 0 },
            offset,
            z_len: stored.len() as u64,
            raw_len: raw_len as u64,
            checksum: Some(xxh3_64(stored)),
        }
    }

    /// The block format version (1 or 2).
    #[must_use]
    pub fn version(&self) -> u8 {
        self.version
    }

    /// The column storing `attribute`, if present.
    #[must_use]
    pub fn get(&self, attribute: Attribute) -> Option<&Column> {
        self.columns[attribute as usize].as_ref()
    }

    /// All present columns in on-disk order.
    pub fn columns(&self) -> impl Iterator<Item = (Attribute, &Column)> {
        Attribute::ALL
            .iter()
            .zip(&self.columns)
            .filter_map(|(a, c)| c.as_ref().map(|c| (*a, c)))
    }

    /// Attribute ids present in the block but unknown to this library, in ascending order.
    /// Their columns were skipped, so a newer writer's data may be missing from the records.
    pub fn unknown_attributes(&self) -> impl Iterator<Item = u8> + '_ {
        (0..=u8::MAX).filter(|&id| self.unknown[id as usize / 64] >> (id % 64) & 1 == 1)
    }

    /// Size of the serialized block header in bytes.
    #[must_use]
    pub fn encoded_len(&self) -> usize {
        self.encoded_len
    }

    /// Length of the block's column data in bytes (excluding the header).
    #[must_use]
    pub fn block_len(&self) -> usize {
        // saturating: version 1 lengths are unchecked, and a corrupt one must fail the
        // bounds check on read rather than overflow
        self.columns
            .iter()
            .flatten()
            .chain(&self.legacy_header_len)
            .fold(self.unknown_len, |acc, c| acc.saturating_add(c.z_len)) as usize
    }

    /// Total header length given its first [`PEEK_LEN`](Self::PEEK_LEN) bytes.
    pub(crate) fn encoded_len_from(peek: &[u8]) -> Result<usize> {
        let peek = peek
            .get(..PREFIX_LEN)
            .ok_or(CbqError::MalformedBlock("truncated block header"))?;
        if peek[..3] != *BLOCK_MAGIC {
            return Err(CbqError::InvalidBlockHeaderMagic.into());
        }
        match peek[3] {
            1 => Ok(size_of::<RawHeaderV1>()),
            2 => Ok(PREFIX_LEN + peek[4] as usize * COLUMN_LEN),
            found => Err(CbqError::UnsupportedBlockVersion {
                found,
                supported: BLOCK_VERSION,
            }
            .into()),
        }
    }

    /// Parses a header from the start of `bytes` (which may extend past it).
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let len = Self::encoded_len_from(bytes)?;
        let bytes = bytes
            .get(..len)
            .ok_or(CbqError::MalformedBlock("truncated block header"))?;
        if bytes[3] == 1 {
            return Ok(Self::from_v1(bytemuck::pod_read_unaligned(bytes)));
        }

        let prefix: RawPrefix = bytemuck::pod_read_unaligned(&bytes[..PREFIX_LEN]);
        // fuzz builds skip checksums so mutated input reaches the decoders
        if !cfg!(fuzzing) && checksum_of(bytes) != prefix.header_checksum {
            return Err(CbqError::BlockHeaderChecksumMismatch.into());
        }
        if prefix.reserved != [0; 3] {
            return Err(CbqError::MalformedBlock("nonzero reserved bytes").into());
        }

        let mut columns = [None; Attribute::COUNT];
        let mut unknown = [0u64; 4];
        let mut unknown_len = 0u64;
        let mut offset = 0;
        let mut last: Option<u8> = None;
        for entry in bytes[PREFIX_LEN..].as_chunks::<COLUMN_LEN>().0 {
            let raw: RawColumn = bytemuck::pod_read_unaligned(entry);
            if last.is_some_and(|l| l >= raw.attribute) {
                return Err(CbqError::MalformedBlock("columns out of order").into());
            }
            if raw.reserved != [0; 2] {
                return Err(CbqError::MalformedBlock("nonzero reserved bytes").into());
            }
            last = Some(raw.attribute);
            // unknown attributes and codecs may use the parameter in ways we don't know
            let codec_param = i32::from_le_bytes(raw.codec_param);
            let known_codec = Attribute::from_u8(raw.attribute).and(Codec::from_u8(raw.codec));
            if known_codec.is_some_and(|c| c != Codec::Zstd) && codec_param != 0 {
                return Err(CbqError::MalformedBlock("nonzero codec parameter").into());
            }
            let column = Column {
                codec: raw.codec,
                codec_param,
                offset,
                z_len: raw.z_len,
                raw_len: raw.raw_len,
                checksum: Some(raw.checksum),
            };
            if let Some(attribute) = Attribute::from_u8(raw.attribute) {
                columns[attribute as usize] = Some(column);
            } else {
                unknown[raw.attribute as usize / 64] |= 1 << (raw.attribute % 64);
                unknown_len = unknown_len.saturating_add(raw.z_len);
            }
            offset = usize::try_from(raw.z_len)
                .ok()
                .and_then(|z| offset.checked_add(z))
                .ok_or(CbqError::MalformedBlock("column length overflow"))?;
        }

        Ok(Self {
            version: 2,
            num_records: prefix.num_records,
            num_sequences: prefix.num_sequences,
            nuclen: prefix.nuclen,
            columns,
            legacy_header_len: None,
            unknown,
            unknown_len,
            encoded_len: len,
        })
    }

    /// Maps a version 1 header onto the column model (all zstd, no checksums).
    fn from_v1(h: RawHeaderV1) -> Self {
        // v1 column order on disk
        let lens = [
            h.len_z_seq_len,
            h.len_z_header_len,
            h.len_z_npos,
            h.len_z_seq,
            h.len_z_flags,
            h.len_z_headers,
            h.len_z_qual,
        ];
        let raws = [
            h.num_sequences.saturating_mul(8),
            h.num_sequences.saturating_mul(8),
            h.len_nef,
            h.nuclen.div_ceil(32).saturating_mul(8),
            h.num_records.saturating_mul(8),
            0,
            h.nuclen,
        ];
        let mut cols = [None; 7];
        let mut offset = 0;
        for i in 0..7 {
            // seq_len and seq are always present; the rest are absent when empty
            if lens[i] > 0 || i == 0 || i == 3 {
                cols[i] = Some(Column {
                    codec: Codec::Zstd as u8,
                    codec_param: 0,
                    offset,
                    z_len: lens[i],
                    raw_len: raws[i],
                    checksum: None,
                });
            }
            offset = offset.saturating_add(lens[i] as usize);
        }
        let [seq_len, header_len, npos, seq, flags, headers, qual] = cols;
        Self {
            version: 1,
            num_records: h.num_records,
            num_sequences: h.num_sequences,
            nuclen: h.nuclen,
            columns: [seq_len, seq, npos, flags, headers, qual, None, None, None],
            legacy_header_len: header_len,
            unknown: [0; 4],
            unknown_len: 0,
            encoded_len: size_of::<RawHeaderV1>(),
        }
    }

    /// Serializes a version 2 header (without any skipped unknown columns).
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        debug_assert_eq!(self.version, 2, "only version 2 headers are written");
        let prefix = RawPrefix {
            magic: *BLOCK_MAGIC,
            version: BLOCK_VERSION,
            n_cols: self.columns().count() as u8,
            reserved: [0; 3],
            num_records: self.num_records,
            num_sequences: self.num_sequences,
            nuclen: self.nuclen,
            header_checksum: 0,
        };
        let mut bytes = Vec::with_capacity(self.encoded_len);
        bytes.extend_from_slice(bytemuck::bytes_of(&prefix));
        for (attribute, c) in self.columns() {
            let raw = RawColumn {
                attribute: attribute as u8,
                codec: c.codec,
                codec_param: c.codec_param.to_le_bytes(),
                reserved: [0; 2],
                z_len: c.z_len,
                raw_len: c.raw_len,
                checksum: c.checksum.unwrap_or(0),
            };
            bytes.extend_from_slice(bytemuck::bytes_of(&raw));
        }
        let checksum = checksum_of(&bytes);
        bytes[PREFIX_LEN - 8..PREFIX_LEN].copy_from_slice(&checksum.to_le_bytes());
        bytes
    }

    pub fn write<W: io::Write>(&self, writer: &mut W) -> Result<()> {
        writer
            .write_all(&self.to_bytes())
            .map_err(IntoBinseqError::into_binseq_error)
    }
}

/// Recompute the header checksum of serialized v2 header bytes (for tests that forge headers).
#[cfg(test)]
pub(crate) fn reseal(header: &mut [u8]) {
    let checksum = checksum_of(header);
    header[PREFIX_LEN - 8..PREFIX_LEN].copy_from_slice(&checksum.to_le_bytes());
}

/// xxh3-64 of a serialized v2 header with its checksum field taken as zero.
fn checksum_of(header: &[u8]) -> u64 {
    let mut hasher = xxhash_rust::xxh3::Xxh3::new();
    hasher.update(&header[..PREFIX_LEN - 8]);
    hasher.update(&[0; 8]);
    hasher.update(&header[PREFIX_LEN..]);
    hasher.digest()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Error;

    fn sample() -> BlockHeader {
        let mut columns = [None; Attribute::COUNT];
        columns[Attribute::SeqLen as usize] =
            Some(BlockHeader::column(Codec::Zstd, -7, 0, b"ab", 16));
        columns[Attribute::Quality as usize] =
            Some(BlockHeader::column(Codec::Stored, -7, 2, b"IIII", 4));
        BlockHeader::new(2, 2, 4, &columns)
    }

    #[test]
    fn test_attribute_ids_match_positions() {
        for (i, a) in Attribute::ALL.iter().enumerate() {
            assert_eq!(*a as usize, i);
            assert_eq!(Attribute::from_u8(i as u8), Some(*a));
        }
    }

    /// Pins the version 2 layout: changing it breaks every written file.
    #[test]
    fn test_v2_golden_bytes() {
        let bytes = sample().to_bytes();
        let ab = xxh3_64(b"ab").to_le_bytes();
        let iiii = xxh3_64(b"IIII").to_le_bytes();
        let mut expected = Vec::new();
        expected.extend_from_slice(b"BLK\x02\x02\0\0\0");
        expected.extend_from_slice(&2u64.to_le_bytes());
        expected.extend_from_slice(&2u64.to_le_bytes());
        expected.extend_from_slice(&4u64.to_le_bytes());
        expected.extend_from_slice(&bytes[32..40]); // header checksum, checked below
        expected.extend_from_slice(&[0, 1, 0xf9, 0xff, 0xff, 0xff, 0, 0]); // zstd level -7
        expected.extend_from_slice(&2u64.to_le_bytes());
        expected.extend_from_slice(&16u64.to_le_bytes());
        expected.extend_from_slice(&ab);
        expected.extend_from_slice(&[5, 0, 0, 0, 0, 0, 0, 0]);
        expected.extend_from_slice(&4u64.to_le_bytes());
        expected.extend_from_slice(&4u64.to_le_bytes());
        expected.extend_from_slice(&iiii);
        assert_eq!(bytes, expected);
        assert_eq!(&bytes[32..40], &checksum_of(&bytes).to_le_bytes());

        let parsed = BlockHeader::from_bytes(&bytes).unwrap();
        assert_eq!(parsed, sample());
        assert_eq!(parsed.encoded_len(), 40 + 2 * 32);
        assert_eq!(parsed.block_len(), 6);
        assert_eq!(parsed.get(Attribute::Quality).unwrap().offset, 2);
        assert_eq!(parsed.get(Attribute::SeqLen).unwrap().codec_param(), -7);
        assert_eq!(parsed.get(Attribute::Quality).unwrap().codec_param(), 0);
    }

    #[test]
    fn test_codec_param_only_on_zstd() {
        let entry = |i: usize| PREFIX_LEN + i * COLUMN_LEN;
        // a stored column with a nonzero parameter is rejected
        let mut bytes = sample().to_bytes();
        bytes[entry(1) + 2] = 1;
        reseal(&mut bytes);
        assert!(BlockHeader::from_bytes(&bytes).is_err());

        // an unknown codec or attribute may use it
        bytes[entry(1) + 1] = 200;
        reseal(&mut bytes);
        assert!(BlockHeader::from_bytes(&bytes).is_ok());
        let unknown = Attribute::COUNT as u8;
        bytes[entry(1)] = unknown;
        bytes[entry(1) + 1] = Codec::Stored as u8;
        reseal(&mut bytes);
        let parsed = BlockHeader::from_bytes(&bytes).unwrap();
        assert_eq!(parsed.unknown_attributes().collect::<Vec<_>>(), [unknown]);

        // the trailing reserved bytes stay reserved for every column
        bytes[entry(1) + 6] = 1;
        reseal(&mut bytes);
        assert!(BlockHeader::from_bytes(&bytes).is_err());
    }

    #[test]
    fn test_header_corruption_detected() {
        let good = sample().to_bytes();
        for i in 4..good.len() {
            let mut bad = good.clone();
            bad[i] ^= 0x10;
            assert!(BlockHeader::from_bytes(&bad).is_err(), "byte {i}");
        }
        assert!(BlockHeader::from_bytes(&good[..good.len() - 1]).is_err());
    }

    #[test]
    fn test_rejects_newer_version() {
        let mut bytes = sample().to_bytes();
        bytes[3] = BLOCK_VERSION + 1;
        assert!(matches!(
            BlockHeader::from_bytes(&bytes),
            Err(Error::CbqError(CbqError::UnsupportedBlockVersion { .. }))
        ));
    }
}
