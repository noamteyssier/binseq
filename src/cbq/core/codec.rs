//! Record attributes and the codecs that store them.
//!
//! Every column of a block is one [`Attribute`] stored with one [`Codec`]; the pair is
//! recorded per column in the [`BlockHeader`](crate::cbq::BlockHeader), so the codec can
//! differ from block to block.
//!
//! Both ids are written to disk: never renumber a variant. A codec id names one payload
//! layout forever, so a new layout is a new id, never a change to an existing one.

use std::io;

use zstd::zstd_safe;

use super::utils::resize_uninit;
use crate::Result;
use crate::error::CbqError;

/// A record attribute: what the bytes of a column mean.
///
/// The decoded ("raw") layout of each attribute, which every codec reproduces exactly:
///
/// | attribute | raw layout |
/// |---|---|
/// | `SeqLen` | `num_sequences` little-endian `u64` sequence lengths |
/// | `Seq` | 2-bit packed nucleotides, zero-padded to whole 8-byte words |
/// | `NPos` | serialized Elias-Fano set of `N` positions (column only present if there are any) |
/// | `Flags` | `num_records` little-endian `u64` flags |
/// | `Headers` | `num_sequences` little-endian `u64` header lengths, then the concatenated headers |
/// | `Quality` | concatenated quality scores (`nuclen` bytes) |
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
#[non_exhaustive]
pub enum Attribute {
    SeqLen = 0,
    Seq = 1,
    NPos = 2,
    Flags = 3,
    Headers = 4,
    Quality = 5,
}

impl Attribute {
    /// Number of attributes; also the bound on columns per block.
    pub(crate) const COUNT: usize = 6;

    /// All attributes in on-disk (ascending id) order.
    pub const ALL: [Self; Self::COUNT] = [
        Self::SeqLen,
        Self::Seq,
        Self::NPos,
        Self::Flags,
        Self::Headers,
        Self::Quality,
    ];

    pub(crate) fn from_u8(id: u8) -> Option<Self> {
        Self::ALL.get(id as usize).copied()
    }
}

/// A column codec: how the bytes of a column are read.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
#[non_exhaustive]
pub enum Codec {
    /// The raw bytes, uncompressed. Used when compression would not shrink a column.
    Stored = 0,
    /// One or more concatenated zstd frames.
    Zstd = 1,
}

impl Codec {
    pub(crate) fn from_u8(id: u8) -> Option<Self> {
        match id {
            0 => Some(Self::Stored),
            1 => Some(Self::Zstd),
            _ => None,
        }
    }
}

/// Appends the raw column (the concatenation of `parts`) to `dst` with zstd, one frame
/// per part, or stored if zstd does not shrink it.
///
/// Separate frames keep differently-shaped data (e.g. header lengths and header bytes)
/// from sharing one zstd context; decoding the concatenated frames needs no extra framing.
pub(crate) fn encode_into(
    dst: &mut Vec<u8>,
    parts: &[&[u8]],
    cctx: &mut zstd_safe::CCtx,
) -> Result<Codec> {
    let start = dst.len();
    let raw_len: usize = parts.iter().map(|p| p.len()).sum();
    for part in parts {
        let end = dst.len();
        // Safety (see `resize_uninit`): `compress2` writes the bytes we keep; the rest is truncated.
        resize_uninit(dst, end + zstd_safe::compress_bound(part.len()));
        let z_len = cctx
            .compress2(&mut dst[end..], part)
            .map_err(|e| io::Error::other(zstd_safe::get_error_name(e)))?;
        dst.truncate(end + z_len);
    }
    if dst.len() - start < raw_len {
        Ok(Codec::Zstd)
    } else {
        dst.truncate(start);
        for part in parts {
            dst.extend_from_slice(part);
        }
        Ok(Codec::Stored)
    }
}

/// Decodes `src` into exactly `dst.len()` bytes.
pub(crate) fn decode_into(
    attribute: Attribute,
    codec: Codec,
    src: &[u8],
    dst: &mut [u8],
    dctx: &mut zstd_safe::DCtx,
) -> Result<()> {
    let written = match codec {
        Codec::Stored => {
            if src.len() == dst.len() {
                dst.copy_from_slice(src);
            }
            src.len()
        }
        Codec::Zstd => dctx
            .decompress(dst, src)
            .map_err(|e| io::Error::other(zstd_safe::get_error_name(e)))?,
    };
    if written != dst.len() {
        return Err(CbqError::ColumnLengthMismatch {
            attribute,
            expected: dst.len() as u64,
            found: written as u64,
        }
        .into());
    }
    Ok(())
}
