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
/// | `NPos` | serialized Elias-Fano set of non-`ACGT` positions (column only present if there are any) |
/// | `Flags` | `num_records` little-endian `u64` flags |
/// | `Headers` | `num_sequences` little-endian `u64` header lengths, then the concatenated headers |
/// | `Quality` | concatenated quality scores (`nuclen` bytes) |
/// | `NChar` | the original byte at each `NPos` position (column only present if any isn't `N`) |
/// | `Tags` | `num_records` little-endian `u64` tag lengths, then the concatenated SAM/BAM aux bytes of each record (column only present if any record has tags) |
/// | `Mask` | serialized Elias-Fano set of the positions where the sequence switches between upper and lowercase, starting uppercase (column only present if any byte is lowercase) |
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
    NChar = 6,
    Tags = 7,
    Mask = 8,
}

impl Attribute {
    /// Number of attributes; also the bound on columns per block.
    pub(crate) const COUNT: usize = 9;

    /// All attributes in on-disk (ascending id) order.
    pub const ALL: [Self; Self::COUNT] = [
        Self::SeqLen,
        Self::Seq,
        Self::NPos,
        Self::Flags,
        Self::Headers,
        Self::Quality,
        Self::NChar,
        Self::Tags,
        Self::Mask,
    ];

    pub(crate) fn from_u8(id: u8) -> Option<Self> {
        Self::ALL.get(id as usize).copied()
    }

    /// Stable lowercase name, also used by [`Display`](std::fmt::Display).
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::SeqLen => "seq_len",
            Self::Seq => "seq",
            Self::NPos => "npos",
            Self::Flags => "flags",
            Self::Headers => "headers",
            Self::Quality => "quality",
            Self::NChar => "nchar",
            Self::Tags => "tags",
            Self::Mask => "mask",
        }
    }
}

impl std::fmt::Display for Attribute {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

/// The attributes a reader decodes (by default all of them).
///
/// Columns outside the set are neither checksummed, decompressed nor allocated, so an
/// unknown codec or corrupt bytes in one is not an error. Requesting an attribute also
/// decodes what it depends on:
///
/// - `SeqLen` is always decoded: every record's spans (and [`slen`](crate::BinseqRecord::slen))
///   come from it, and it validates the block's `nuclen`.
/// - `Seq` pulls in `NPos`, `NChar` and `Mask`, so non-`ACGT` bytes and lowercase are restored.
/// - `Headers` (any codec, including [`Codec::NameTok`]) and `Quality` need only the record
///   counts and `nuclen` of the block header and the paired flag of the file header, which are
///   always read.
///
/// For columns present in the file but skipped during decode, `seg_seq`, `seg_qual`
/// and `seg_header` return empty slices, `flag` returns `None` and `tags` is empty.
/// If the file lacks qualities or headers, records supply the default quality
/// score or the record index, respectively.
/// [`has_quality`](crate::BinseqRecord::has_quality) still reports the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AttributeSet(u16);

impl AttributeSet {
    /// Every attribute.
    pub const ALL: Self = Self((1 << Attribute::COUNT) - 1);

    /// The set of `attributes` (their dependencies are added when decoding).
    #[must_use]
    pub const fn new(attributes: &[Attribute]) -> Self {
        let mut bits = 0;
        let mut i = 0;
        while i < attributes.len() {
            bits |= 1 << attributes[i] as u8;
            i += 1;
        }
        Self(bits)
    }

    /// Whether `attribute` is in the set.
    #[must_use]
    pub const fn contains(self, attribute: Attribute) -> bool {
        self.0 & (1 << attribute as u8) != 0
    }

    /// This set plus the attributes its members depend on.
    pub(crate) fn with_dependencies(self) -> Self {
        let mut bits = self.0 | 1 << Attribute::SeqLen as u8;
        if self.contains(Attribute::Seq) {
            bits |= 1 << Attribute::NPos as u8
                | 1 << Attribute::NChar as u8
                | 1 << Attribute::Mask as u8;
        }
        Self(bits)
    }
}

impl Default for AttributeSet {
    fn default() -> Self {
        Self::ALL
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
    /// One self-describing [`phrase_codec`] buffer (phrase or trie method). `Quality` only
    /// as a column; also a stream codec inside [`TagCols`](Self::TagCols).
    Phrase = 2,
    /// Names split into typed columns, each coded on its own (see `header_codec`).
    /// Stands in for the whole `Headers` raw layout: the lengths are implied by the
    /// tokens. `Headers` only as a column; also a stream codec for string tags inside
    /// [`TagCols`](Self::TagCols).
    NameTok = 3,
    /// Tags split CRAM-style into one stream per tag key and type, plus each record's
    /// list of tags (see `tag_codec` and `docs/cbq-tags.md`). Each stream is coded with
    /// `Stored`, `Zstd`, `Phrase` or `NameTok`. Stands in for the whole `Tags` raw layout.
    /// `Tags` only.
    TagCols = 4,
}

impl Codec {
    pub(crate) fn from_u8(id: u8) -> Option<Self> {
        match id {
            0 => Some(Self::Stored),
            1 => Some(Self::Zstd),
            2 => Some(Self::Phrase),
            3 => Some(Self::NameTok),
            4 => Some(Self::TagCols),
            _ => None,
        }
    }

    /// Whether this codec may store `attribute` (checked by writers and readers alike).
    #[must_use]
    pub fn is_valid_for(self, attribute: Attribute) -> bool {
        match self {
            Self::Stored | Self::Zstd => true,
            Self::Phrase => attribute == Attribute::Quality,
            Self::NameTok => attribute == Attribute::Headers,
            Self::TagCols => attribute == Attribute::Tags,
        }
    }

    /// Stable lowercase name, also used by [`Display`](std::fmt::Display).
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Stored => "stored",
            Self::Zstd => "zstd",
            Self::Phrase => "phrase",
            Self::NameTok => "name_tok",
            Self::TagCols => "tag_cols",
        }
    }
}

impl std::fmt::Display for Codec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

/// How a writer chooses the codec of an attribute's column. Writer-only: never stored on
/// disk, since every column records the codec it was written with.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum CodecPolicy {
    /// Always this codec (still [`Codec::Stored`] in a block it would not shrink).
    /// `Fixed(Codec::Phrase)` lets the phrase codec pick its method on the first block.
    /// `Fixed(Codec::NameTok)` falls back to zstd in a block whose names do not tokenize.
    Fixed(Codec),
    /// [`Codec::Phrase`] with a fixed method, e.g. [`PhraseMethod::Trie`] for its faster
    /// decode where it is slightly larger. `Quality` only.
    Phrase(PhraseMethod),
    /// The smallest of the codecs valid for the attribute, trialled on the writer's first
    /// block and kept for its later blocks. Only `Quality` has more than one candidate
    /// (zstd and phrase); `Headers` uses [`Codec::NameTok`] where names tokenize; `Tags`
    /// uses [`Codec::TagCols`] where it is smaller than zstd; every
    /// other attribute uses zstd, stored instead in a block that zstd shrinks by less than
    /// [`AUTO_MIN_ZSTD_SAVING`] percent.
    #[default]
    Auto,
}

/// Under [`CodecPolicy::Auto`], the least saving (in percent of the raw column) for which
/// a zstd-coded column is kept as zstd rather than stored. Stored columns decode as a copy,
/// and a column zstd barely shrinks (packed sequence on most short-read data) costs as
/// much to decode as one it shrinks well: at 8%, such files grow by at most ~4% and
/// decode 10-22% faster.
pub const AUTO_MIN_ZSTD_SAVING: usize = 8;

impl CodecPolicy {
    /// The least zstd saving, in percent, for which this policy keeps a column as zstd.
    pub(crate) fn min_zstd_saving(self) -> usize {
        if self == Self::Auto {
            AUTO_MIN_ZSTD_SAVING
        } else {
            0
        }
    }

    /// The codec this policy always writes, if it fixes one.
    pub(crate) fn fixed_codec(self) -> Option<Codec> {
        match self {
            Self::Fixed(codec) => Some(codec),
            Self::Phrase(_) => Some(Codec::Phrase),
            Self::Auto => None,
        }
    }
}

/// A method of the phrase codec ([`Codec::Phrase`]). The method is recorded in the
/// column's own bytes, so it is a writer choice only and readers decode either.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum PhraseMethod {
    /// The phrase method: fastest encoder, smallest output on binned qualities.
    Phrase,
    /// The trie method: fastest decoder; often smaller on full-resolution and long reads.
    Trie,
}

impl From<PhraseMethod> for phrase_codec::Mode {
    fn from(method: PhraseMethod) -> Self {
        match method {
            PhraseMethod::Phrase => Self::Phrase,
            PhraseMethod::Trie => Self::Trie,
        }
    }
}

/// Appends the raw column (the concatenation of `parts`) to `dst` with zstd, one frame
/// per part, or stored unless zstd shrinks it by more than `min_saving` percent (0: at all).
///
/// Separate frames keep differently-shaped data (e.g. header lengths and header bytes)
/// from sharing one zstd context; decoding the concatenated frames needs no extra framing.
pub(crate) fn encode_into(
    dst: &mut Vec<u8>,
    parts: &[&[u8]],
    cctx: &mut zstd_safe::CCtx,
    min_saving: usize,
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
    if (dst.len() - start) * 100 < raw_len * (100 - min_saving) {
        Ok(Codec::Zstd)
    } else {
        dst.truncate(start);
        for part in parts {
            dst.extend_from_slice(part);
        }
        Ok(Codec::Stored)
    }
}

/// Appends `data` to `dst` as one phrase-codec buffer coded with `mode`, or stored if it
/// does not shrink or is over the codec's 4 GiB limit. Returns the codec and the method used ([`Mode::Phrase`] or
/// [`Mode::Trie`]; `None` when stored).
///
/// [`Mode::Phrase`]: phrase_codec::Mode::Phrase
/// [`Mode::Trie`]: phrase_codec::Mode::Trie
pub(crate) fn phrase_encode_into(
    dst: &mut Vec<u8>,
    data: &[u8],
    mode: phrase_codec::Mode,
) -> (Codec, Option<phrase_codec::Mode>) {
    if u32::try_from(data.len()).is_err() {
        dst.extend_from_slice(data); // `encode_with` would panic
        return (Codec::Stored, None);
    }
    let start = dst.len();
    let opts = phrase_codec::Options {
        mode,
        ..Default::default()
    };
    phrase_codec::encode_with(data, &opts, dst);
    // the buffer's first byte names its method (0 stored, 1 phrase, 2 trie)
    let method = match dst[start] {
        1 => phrase_codec::Mode::Phrase,
        2 => phrase_codec::Mode::Trie,
        _ => {
            dst.truncate(start);
            dst.extend_from_slice(data);
            return (Codec::Stored, None);
        }
    };
    if dst.len() - start < data.len() {
        (Codec::Phrase, Some(method))
    } else {
        dst.truncate(start);
        dst.extend_from_slice(data);
        (Codec::Stored, None)
    }
}

/// Decodes the phrase-codec buffer `src` into `dst`, replacing its contents with exactly
/// `expected` bytes. The declared length is checked before anything is allocated.
pub(crate) fn phrase_decode_into(
    attribute: Attribute,
    src: &[u8],
    dst: &mut Vec<u8>,
    expected: usize,
    decoder: &mut phrase_codec::Decoder,
) -> Result<()> {
    let mismatch = |found: usize| CbqError::ColumnLengthMismatch {
        attribute,
        expected: expected as u64,
        found: found as u64,
    };
    let declared = phrase_codec::decoded_len(src).map_err(io::Error::other)?;
    if declared != expected {
        return Err(mismatch(declared).into());
    }
    dst.clear();
    decoder.decode(src, dst).map_err(io::Error::other)?;
    if dst.len() != expected {
        return Err(mismatch(dst.len()).into());
    }
    Ok(())
}

/// Decodes `src` into exactly `dst.len()` bytes. [`Codec::Phrase`] and
/// [`Codec::NameTok`] decode straight into a `Vec` through their own paths.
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
        Codec::Phrase | Codec::NameTok | Codec::TagCols => {
            return Err(CbqError::UnsupportedCodec {
                attribute,
                codec: codec as u8,
            }
            .into());
        }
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

#[cfg(test)]
mod tests {
    use super::*;

    /// Names are a display contract for tools like `bqtools info`: don't change them.
    #[test]
    fn display_names() {
        let attrs: Vec<String> = Attribute::ALL.iter().map(ToString::to_string).collect();
        assert_eq!(
            attrs,
            [
                "seq_len", "seq", "npos", "flags", "headers", "quality", "nchar", "tags", "mask"
            ]
        );
        let codecs: Vec<String> = (0..=4)
            .map(|id| Codec::from_u8(id).unwrap().to_string())
            .collect();
        assert_eq!(codecs, ["stored", "zstd", "phrase", "name_tok", "tag_cols"]);
    }

    /// zstd is kept only when it saves more than `min_saving` percent; else the column
    /// is stored verbatim.
    #[test]
    fn test_zstd_min_saving() {
        // pseudo-random bytes zstd barely shrinks, then a run it does
        let mut x = 1u64;
        let mut data: Vec<u8> = (0..20_000)
            .map(|_| {
                x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                (x >> 56) as u8
            })
            .collect();
        data.resize(21_000, 0);
        let mut cctx = zstd_safe::CCtx::create();
        let mut z = Vec::new();
        assert_eq!(
            encode_into(&mut z, &[&data], &mut cctx, 0).unwrap(),
            Codec::Zstd
        );
        let saving = 100 - z.len() * 100 / data.len();
        assert!(
            (1..AUTO_MIN_ZSTD_SAVING).contains(&saving),
            "saving {saving}"
        );

        let mut dst = Vec::new();
        let codec = encode_into(&mut dst, &[&data], &mut cctx, saving + 1).unwrap();
        assert_eq!((codec, dst.as_slice()), (Codec::Stored, data.as_slice()));
        let codec = encode_into(&mut dst, &[&data], &mut cctx, saving - 1).unwrap();
        assert_eq!(codec, Codec::Zstd);

        assert_eq!(CodecPolicy::Auto.min_zstd_saving(), AUTO_MIN_ZSTD_SAVING);
        assert_eq!(CodecPolicy::Fixed(Codec::Zstd).min_zstd_saving(), 0);
    }

    /// A tiny binned quality string: long runs so both methods shrink it.
    const INPUT: &[u8] = b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";

    /// Encodes `INPUT` with `method`, asserts the exact bytes, and decodes the hard-coded
    /// bytes back through binseq. Fails if phrase-codec changes codec ID 2's layout.
    fn golden(method: PhraseMethod, expected: &[u8]) {
        let mut enc = Vec::new();
        let (codec, used) = phrase_encode_into(&mut enc, INPUT, method.into());
        assert_eq!(codec, Codec::Phrase);
        assert_eq!(used, Some(method.into()));
        assert_eq!(enc, expected);

        let mut dec = Vec::new();
        let mut decoder = phrase_codec::Decoder::default();
        phrase_decode_into(
            Attribute::Quality,
            expected,
            &mut dec,
            INPUT.len(),
            &mut decoder,
        )
        .unwrap();
        assert_eq!(dec, INPUT);
    }

    #[test]
    fn test_phrase_golden_bytes() {
        golden(
            PhraseMethod::Phrase,
            &[
                0x01, 0x61, 0x01, 0x2c, 0x3a, 0x46, 0x00, 0x0f, 0x00, 0x00, 0x00, 0x03, 0x23, 0x00,
                0x00, 0x01, 0x49, 0x92, 0x04, 0x10, 0x0c, 0x0e, 0x00, 0x00, 0x00, 0x10, 0x00,
            ],
        );
    }

    #[test]
    fn test_trie_golden_bytes() {
        golden(
            PhraseMethod::Trie,
            &[
                0x02, 0x61, 0x02, 0x2c, 0x3a, 0x46, 0x00, 0x04, 0x30, 0x01, 0x32, 0xff, 0xff, 0xff,
                0xff, 0xfd, 0xff, 0xff, 0xff, 0xf2, 0xff, 0xff, 0xff, 0x0f,
            ],
        );
    }
}
