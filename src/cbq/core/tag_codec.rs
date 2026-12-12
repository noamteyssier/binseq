//! [`Codec::TagCols`]: a block's tags split into streams, as CRAM stores aux fields.
//!
//! Each distinct (key, type, array subtype) is a *series* holding the values of that tag
//! across the block, and each record keeps only the id of its *tag line*, the ordered
//! list of series it has. A tag's values then compress next to each other, and each
//! series is coded on its own with whichever codec makes it smallest: a barcode column,
//! a UMI column, a counter, a name-like string, each with its own codec.
//!
//! Layout (`varint`: unsigned LEB128, shortest form; specified in `docs/cbq-tags.md`):
//!
//! ```text
//! n_series varint | n_series × { key [2] | type u8 | subtype u8 (0 unless B) }
//! n_lines  varint | n_lines  × { n varint | n × series id varint }
//! streams: the line id of each record (u32 each; absent when there is one line), then
//!          each series' values in order,
//!          each as { codec u8 | transform u8 | raw_len varint | z_len varint | z_len bytes }
//! ```
//!
//! A series stores each value as BAM does, minus the key and type: fixed-width values
//! as-is, strings with their NUL, arrays as `count u32` then the elements.
//!
//! A stream's codec is a [`Codec`] id: `Stored` or `Zstd` for any stream, `Phrase` for
//! strings, arrays and characters, `NameTok` for strings (given each NUL-free string as
//! a name). Fixed-width numeric streams may first be transformed (then coded with
//! `Stored` or `Zstd`): `1` splits the values into byte planes (all low bytes, then the
//! next...), `2` replaces integers by their wrapping difference from the previous value,
//! then splits planes. The line ids are a `u32` numeric stream.
//!
//! Which codec and transform a stream gets is decided once per writer, see [`Settled`].

use std::collections::HashMap;

use fearless_simd::{Level, dispatch, prelude::*, u8x64};
use zstd::zstd_safe;

use super::codec::{self, Attribute, Codec};
use super::header_codec::{self, put_varint};
use super::utils::resize_uninit;
use crate::error::CbqError;
use crate::record::{split_tag, tag_fixed_size};
use crate::{Error, Result};

fn malformed(msg: &'static str) -> Error {
    CbqError::MalformedBlock(msg).into()
}

/// What a stream holds, which decides its candidate codecs.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// Fixed-width little-endian integers of this width
    Int(usize),
    /// `f32`s
    Float,
    /// NUL-terminated strings
    Str,
    /// Characters or arrays
    Bytes,
}

impl Kind {
    fn of(ty: u8) -> Self {
        match ty {
            b'Z' | b'H' => Self::Str,
            b'A' | b'B' => Self::Bytes,
            b'f' => Self::Float,
            _ => Self::Int(tag_fixed_size(ty).unwrap_or(1)),
        }
    }

    /// Width of each value, for fixed-width kinds.
    fn width(self) -> Option<usize> {
        match self {
            Self::Int(w) => Some(w),
            Self::Float => Some(4),
            Self::Str | Self::Bytes => None,
        }
    }
}

const PLAIN: u8 = 0;
const PLANES: u8 = 1;
const DELTA_PLANES: u8 = 2;

/// Splits values of width `w` into byte planes.
fn to_planes(src: &[u8], w: usize, dst: &mut Vec<u8>) {
    dst.clear();
    for p in 0..w {
        dst.extend(src.iter().skip(p).step_by(w));
    }
}

/// Inverse of [`to_planes`]; `src.len()` is a multiple of `w`.
fn from_planes(src: &[u8], w: usize, dst: &mut [u8]) {
    let n = src.len() / w;
    for (p, plane) in src.chunks_exact(n.max(1)).enumerate().take(w) {
        for (i, &b) in plane.iter().enumerate() {
            dst[i * w + p] = b;
        }
    }
}

/// Replaces each integer of width `w` by its wrapping difference from the previous one
/// (`undo`: the inverse).
fn delta(buf: &mut [u8], w: usize, undo: bool) {
    macro_rules! run {
        ($t:ty) => {{
            let mut prev: $t = 0;
            for c in buf.chunks_exact_mut(w) {
                let x = <$t>::from_le_bytes(c.try_into().unwrap());
                let y = if undo {
                    x.wrapping_add(prev)
                } else {
                    x.wrapping_sub(prev)
                };
                prev = if undo { y } else { x };
                c.copy_from_slice(&y.to_le_bytes());
            }
        }};
    }
    match w {
        1 => run!(u8),
        2 => run!(u16),
        _ => run!(u32),
    }
}

/// How a stream is coded, settled once per series (see [`Settled`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Choice {
    /// zstd (stored where zstd does not shrink it) after this transform
    Zstd(u8),
    /// the phrase codec with this method
    Phrase(phrase_codec::Mode),
    NameTok,
}

impl Choice {
    /// Every choice valid for `kind`, zstd first (the fallback).
    fn all(kind: Kind) -> &'static [Self] {
        use phrase_codec::Mode::Auto;
        match kind {
            Kind::Int(1) => &[Self::Zstd(PLAIN), Self::Zstd(DELTA_PLANES)],
            Kind::Int(_) => &[
                Self::Zstd(PLAIN),
                Self::Zstd(PLANES),
                Self::Zstd(DELTA_PLANES),
            ],
            Kind::Float => &[Self::Zstd(PLAIN), Self::Zstd(PLANES)],
            Kind::Str => &[Self::Zstd(PLAIN), Self::Phrase(Auto), Self::NameTok],
            Kind::Bytes => &[Self::Zstd(PLAIN), Self::Phrase(Auto)],
        }
    }

    /// Codes `data` into `dst` (cleared first), returning the stream's codec and transform
    /// and the choice resolved (the phrase method picked), or `None` if it does not apply.
    fn code(
        self,
        data: &[u8],
        kind: Kind,
        cctx: &mut zstd_safe::CCtx,
        min_saving: usize,
        dst: &mut Vec<u8>,
    ) -> Result<Option<(Codec, u8, Self)>> {
        dst.clear();
        Ok(match self {
            Self::Zstd(t) => {
                let c = match kind.width() {
                    Some(w) if t != PLAIN => {
                        let mut values = data.to_vec();
                        if t == DELTA_PLANES {
                            delta(&mut values, w, false);
                        }
                        let mut planes = Vec::new();
                        to_planes(&values, w, &mut planes);
                        codec::encode_into(dst, &[&planes], cctx, min_saving)?
                    }
                    _ => codec::encode_into(dst, &[data], cctx, min_saving)?,
                };
                Some((c, t, self))
            }
            Self::Phrase(mode) => match codec::phrase_encode_into(dst, data, mode) {
                (Codec::Phrase, Some(m)) => Some((Codec::Phrase, PLAIN, Self::Phrase(m))),
                _ => None,
            },
            Self::NameTok => {
                let (names, lens) = split_strings(data);
                let ok = !names.is_empty() && header_codec::encode(&names, &lens, 1, cctx, dst)?;
                ok.then_some((Codec::NameTok, PLAIN, self))
            }
        })
    }
}

/// A stream's runner-up choice is kept with the winner if it was at most this many
/// percent larger, as the two may trade places from block to block.
const RUNNER_UP_PCT: usize = 30;

/// Appends `data` as one stream coded with the smallest of `choices` that applies (zstd
/// if none does). Returns the winner, then the runner-up if within [`RUNNER_UP_PCT`], or
/// nothing if no choice shrank `data`: they all tie there, which says nothing about them.
fn put_stream(
    dst: &mut Vec<u8>,
    data: &[u8],
    kind: Kind,
    choices: &[Choice],
    cctx: &mut zstd_safe::CCtx,
    min_saving: usize,
) -> Result<Vec<Choice>> {
    let (mut best, mut trial) = (Vec::new(), Vec::new());
    let mut best_tag = None;
    let mut sizes = Vec::with_capacity(choices.len());
    for &choice in choices {
        if let Some(tag) = choice.code(data, kind, cctx, min_saving, &mut trial)? {
            sizes.push((trial.len(), tag.2));
            if best_tag.is_none() || trial.len() < best.len() {
                std::mem::swap(&mut best, &mut trial);
                best_tag = Some(tag);
            }
        }
    }
    let (codec, transform, _) = if let Some(tag) = best_tag {
        tag
    } else {
        let tag = Choice::Zstd(PLAIN)
            .code(data, kind, cctx, min_saving, &mut best)?
            .expect("zstd always applies");
        sizes.push((best.len(), tag.2));
        tag
    };
    dst.extend_from_slice(&[codec as u8, transform]);
    put_varint(dst, data.len() as u64);
    put_varint(dst, best.len() as u64);
    dst.extend_from_slice(&best);
    if codec == Codec::Stored {
        return Ok(Vec::new());
    }

    sizes.sort_by_key(|&(len, _)| len); // stable: the earlier choice wins a tie
    let limit = sizes[0].0 * (100 + RUNNER_UP_PCT);
    Ok(sizes
        .iter()
        .take(2)
        .filter(|&&(len, _)| len * 100 <= limit)
        .map(|&(_, c)| c)
        .collect())
}

/// Each stream's candidate codings: every choice its kind allows until a block where one
/// shrinks the stream, then that block's winner (and close runner-up) for every later
/// block of the writer. Frozen by `settle_codec_policies`: a stream first seen after that
/// is trialled in every block, so a block's bytes depend only on its records and the
/// settled choices (the same in every per-thread writer).
// ponytail: the candidates are never revisited, so a series whose values change character
// after its first block keeps that block's; re-trial every N blocks if that bites.
#[derive(Clone, Debug, Default)]
pub(crate) struct Settled {
    /// keyed by series (key, type, subtype); the line-id stream under [`LINE_IDS`]
    choices: HashMap<[u8; 4], Vec<Choice>>,
    pub(crate) frozen: bool,
}

/// [`Settled`] key of the line-id stream (no series has a NUL key).
const LINE_IDS: [u8; 4] = [0; 4];

impl Settled {
    fn put(
        &mut self,
        key: [u8; 4],
        dst: &mut Vec<u8>,
        data: &[u8],
        kind: Kind,
        cctx: &mut zstd_safe::CCtx,
        min_saving: usize,
    ) -> Result<()> {
        let choices = match self.choices.get(&key) {
            Some(c) => c.as_slice(),
            None => Choice::all(kind),
        };
        let kept = put_stream(dst, data, kind, choices, cctx, min_saving)?;
        if !self.frozen && !kept.is_empty() {
            self.choices.entry(key).or_insert(kept);
        }
        Ok(())
    }
}

/// NUL-terminated strings as names (without the NULs) and their lengths.
fn split_strings(data: &[u8]) -> (Vec<u8>, Vec<u64>) {
    let mut names = Vec::with_capacity(data.len());
    let mut lens = Vec::new();
    let Some(data) = data.strip_suffix(&[0]) else {
        return (names, lens);
    };
    for s in data.split(|&b| b == 0) {
        names.extend_from_slice(s);
        lens.push(s.len() as u64);
    }
    (names, lens)
}

/// Appends the encoding of `tags` (the concatenated aux bytes of records with lengths
/// `lens`, already validated) to `dst`, coding each stream as `settled` says.
pub(crate) fn encode(
    tags: &[u8],
    lens: &[u64],
    settled: &mut Settled,
    cctx: &mut zstd_safe::CCtx,
    min_saving: usize,
    dst: &mut Vec<u8>,
) -> Result<()> {
    let mut series_ids: HashMap<[u8; 4], usize> = HashMap::new();
    let mut series: Vec<([u8; 4], Vec<u8>)> = Vec::new();
    let mut line_ids: HashMap<Vec<usize>, u32> = HashMap::new();
    let mut lines: Vec<Vec<usize>> = Vec::new();
    let mut per_record: Vec<u8> = Vec::with_capacity(lens.len() * 4);
    let mut line = Vec::new();

    let mut rest = tags;
    for &len in lens {
        let (mut rec, tail) = rest.split_at(len as usize);
        rest = tail;
        line.clear();
        while !rec.is_empty() {
            let (key, ty, value, more) = split_tag(rec).map_err(Error::MalformedTags)?;
            rec = more;
            // an array's subtype is part of its series, so the series holds count + elements
            let (sub, value) = if ty == b'B' {
                (value[0], &value[1..])
            } else {
                (0, value)
            };
            let id4 = [key[0], key[1], ty, sub];
            let id = *series_ids.entry(id4).or_insert_with(|| {
                series.push((id4, Vec::new()));
                series.len() - 1
            });
            series[id].1.extend_from_slice(value);
            line.push(id);
        }
        // at most one line per record, and a block's record count is a u32
        let id = if let Some(&id) = line_ids.get(&line) {
            id
        } else {
            let id = lines.len() as u32;
            line_ids.insert(line.clone(), id);
            lines.push(line.clone());
            id
        };
        per_record.extend_from_slice(&id.to_le_bytes());
    }

    put_varint(dst, series.len() as u64);
    for (id4, _) in &series {
        dst.extend_from_slice(id4);
    }
    put_varint(dst, lines.len() as u64);
    for line in &lines {
        put_varint(dst, line.len() as u64);
        for &id in line {
            put_varint(dst, id as u64);
        }
    }
    if lines.len() > 1 {
        settled.put(LINE_IDS, dst, &per_record, Kind::Int(4), cctx, min_saving)?;
    }
    for (id4, values) in &series {
        settled.put(*id4, dst, values, Kind::of(id4[2]), cctx, min_saving)?;
    }
    Ok(())
}

/// Reads little-endian fields off the front of a slice.
struct Cursor<'a>(&'a [u8]);

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if n > self.0.len() {
            return Err(malformed("truncated tag column"));
        }
        let (head, tail) = self.0.split_at(n);
        self.0 = tail;
        Ok(head)
    }
    fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    /// An unsigned LEB128 varint in its shortest form, as a `usize`.
    fn varint(&mut self) -> Result<usize> {
        let bad = || malformed("bad varint in tag column");
        let mut v = 0u64;
        for i in 0..10 {
            let b = self.u8()?;
            // the tenth byte holds bit 63 only; a zero last byte (after the first) is overlong
            if (i == 9 && b > 1) || (i > 0 && b == 0) {
                return Err(bad());
            }
            v |= u64::from(b & 0x7f) << (7 * i);
            if b < 0x80 {
                return usize::try_from(v).map_err(|_| bad());
            }
        }
        Err(bad())
    }
}

/// Bytes readable past the end of a decoded stream, and writable past the end of the
/// rebuilt tags, so short values are copied with one fixed-size move.
const PAD: usize = 32;

/// Decodes the next stream of `c`, holding `n` values of `kind` in at most `max_len` bytes.
/// Returns its bytes followed by [`PAD`] zeros.
fn read_stream(
    c: &mut Cursor,
    kind: Kind,
    n: usize,
    max_len: usize,
    dctx: &mut zstd_safe::DCtx,
    phrase: &mut Option<Box<phrase_codec::Decoder>>,
) -> Result<Vec<u8>> {
    let bad_len = || malformed("bad tag stream length");
    let codec = Codec::from_u8(c.u8()?);
    let transform = c.u8()?;
    let raw_len = c.varint()?;
    let z_len = c.varint()?;
    let src = c.take(z_len)?;
    let len_ok = match kind.width() {
        Some(w) => n.checked_mul(w) == Some(raw_len),
        // every string has its NUL; `Values::split` checks the rest
        None => raw_len >= n || kind == Kind::Bytes,
    };
    if !len_ok || raw_len > max_len {
        return Err(bad_len());
    }
    let transform_ok = match transform {
        PLAIN => true,
        PLANES => kind.width().is_some(),
        DELTA_PLANES => matches!(kind, Kind::Int(_)),
        _ => false,
    };
    let mut out = Vec::with_capacity(raw_len + PAD);
    match codec {
        Some(codec @ (Codec::Stored | Codec::Zstd)) if transform_ok => {
            // Safety (see `resize_uninit`): `decode_into` writes all of it or fails
            resize_uninit(&mut out, raw_len);
            codec::decode_into(Attribute::Tags, codec, src, &mut out, dctx)?;
            if let (Some(w), true) = (kind.width(), transform != PLAIN) {
                let mut values = Vec::with_capacity(raw_len + PAD);
                values.resize(raw_len, 0);
                from_planes(&out, w, &mut values);
                if transform == DELTA_PLANES {
                    delta(&mut values, w, true);
                }
                out = values;
            }
        }
        Some(Codec::Phrase) if transform == PLAIN && kind.width().is_none() => {
            let decoder = phrase.get_or_insert_with(Box::default);
            codec::phrase_decode_into(Attribute::Tags, src, &mut out, raw_len, decoder)?;
        }
        Some(Codec::NameTok) if transform == PLAIN && kind == Kind::Str && n > 0 => {
            // a NUL inside a name makes one string too many, which `Values::split` rejects
            header_codec::decode_with(src, n, raw_len, true, dctx, &mut out, &mut Vec::new())?;
            if out.len() != raw_len {
                return Err(bad_len());
            }
        }
        _ => return Err(malformed("bad tag stream codec")),
    }
    out.resize(raw_len + PAD, 0);
    Ok(out)
}

/// The length of each NUL-terminated string (its NUL included) of `data`, which must hold
/// exactly `n`.
fn string_lens(data: &[u8], n: usize) -> Result<Vec<usize>> {
    let mut lens = Vec::with_capacity(n);
    let mut start = 0;
    dispatch!(Level::new(), simd => {
        for (i, chunk) in data.chunks(64).enumerate() {
            let mut buf = [1u8; 64]; // a short last chunk is padded with non-NULs
            let block = chunk.first_chunk::<64>().unwrap_or_else(|| {
                buf[..chunk.len()].copy_from_slice(chunk);
                &buf
            });
            let mut nuls = u8x64::from_slice(simd, block)
                .simd_eq(u8x64::splat(simd, 0))
                .to_bitmask();
            while nuls != 0 {
                let end = i * 64 + nuls.trailing_zeros() as usize + 1;
                lens.push(end - start);
                start = end;
                nuls &= nuls - 1;
            }
            // too many already: stop before a corrupt stream of NULs grows `lens` further
            if lens.len() > n {
                break;
            }
        }
    });
    if lens.len() != n || start != data.len() {
        return Err(malformed("tag strings do not match their count"));
    }
    Ok(lens)
}

/// The length of each array (its count included) of `data`, which must hold exactly `n`
/// arrays of elements of size `elem`.
fn array_lens(data: &[u8], n: usize, elem: usize) -> Result<Vec<usize>> {
    let bad = || malformed("bad tag array");
    let mut lens = Vec::with_capacity(n.min(data.len() / 4));
    let mut rest = data;
    for _ in 0..n {
        let count = u32::from_le_bytes(*rest.first_chunk().ok_or_else(bad)?) as usize;
        let len = count
            .checked_mul(elem)
            .and_then(|n| n.checked_add(4))
            .ok_or_else(bad)?;
        rest = rest.get(len..).ok_or_else(bad)?;
        lens.push(len);
    }
    if rest.is_empty() {
        Ok(lens)
    } else {
        Err(bad())
    }
}

/// A decoded series, split into values and read front to back.
struct Values {
    /// key, type and subtype, of which `head_len` bytes precede each value in a record
    head: [u8; 4],
    head_len: usize,
    /// the values, then [`PAD`] zeros
    data: Vec<u8>,
    pos: usize,
    /// the size of every value if the type fixes it, else of each value in `lens`
    width: usize,
    lens: std::vec::IntoIter<usize>,
}

impl Values {
    /// Checks that `data` (with its [`PAD`]) is exactly `n` values of the series `head`.
    fn split(head: [u8; 4], data: Vec<u8>, n: usize) -> Result<Self> {
        let [_, _, ty, sub] = head;
        let raw = &data[..data.len() - PAD];
        let (width, lens) = match ty {
            b'Z' | b'H' => (0, string_lens(raw, n)?),
            b'B' => (0, array_lens(raw, n, tag_fixed_size(sub).unwrap_or(1))?),
            _ => {
                let width = tag_fixed_size(ty).unwrap_or(1);
                if n.checked_mul(width) != Some(raw.len()) {
                    return Err(malformed("bad tag stream length"));
                }
                (width, Vec::new())
            }
        };
        Ok(Self {
            head,
            head_len: if ty == b'B' { 4 } else { 3 },
            data,
            pos: 0,
            width,
            lens: lens.into_iter(),
        })
    }

    /// Writes the next tag (head and value) at `out[p..]`, returning its end. May write up
    /// to [`PAD`] bytes past it.
    #[inline]
    fn put_next(&mut self, out: &mut [u8], p: usize) -> usize {
        let len = if self.width == 0 {
            self.lens.next().unwrap_or(0)
        } else {
            self.width
        };
        out[p..p + 4].copy_from_slice(&self.head);
        let p = p + self.head_len;
        let src = &self.data[self.pos..];
        if len <= PAD {
            out[p..p + PAD].copy_from_slice(&src[..PAD]);
        } else {
            out[p..p + len].copy_from_slice(&src[..len]);
        }
        self.pos += len;
        p + len
    }
}

/// A series id (key, type, subtype) per series, and the series ids of each tag line.
type Tables = (Vec<[u8; 4]>, Vec<Vec<usize>>);

/// The series table and the tag lines at the front of a payload of `src_len` bytes.
fn read_tables(c: &mut Cursor, src_len: usize) -> Result<Tables> {
    // series and lines: each entry takes at least its own bytes of `src`, which bounds
    // the allocations below
    let n_series = c.varint()?;
    let mut series = Vec::with_capacity(n_series.min(src_len / 4));
    let mut seen = std::collections::HashSet::with_capacity(series.capacity());
    for _ in 0..n_series {
        let id4: [u8; 4] = c.take(4)?.try_into().unwrap();
        let [k0, k1, ty, sub] = id4;
        let known = match ty {
            b'Z' | b'H' => sub == 0,
            b'B' => sub != b'A' && tag_fixed_size(sub).is_some(),
            _ => sub == 0 && tag_fixed_size(ty).is_some(),
        };
        if !known || !k0.is_ascii_alphabetic() || !k1.is_ascii_alphanumeric() || !seen.insert(id4) {
            return Err(malformed("bad tag series"));
        }
        series.push(id4);
    }
    let n_lines = c.varint()?;
    if n_lines == 0 {
        return Err(malformed("no tag lines"));
    }
    let mut lines: Vec<Vec<usize>> = Vec::with_capacity(n_lines.min(src_len));
    for _ in 0..n_lines {
        let n = c.varint()?;
        // each id takes at least a byte
        let line = (0..n.min(c.0.len()))
            .map(|_| c.varint())
            .collect::<Result<Vec<_>>>()?;
        if line.len() != n || line.iter().any(|&id| id >= n_series) {
            return Err(malformed("bad tag line"));
        }
        let mut keys: Vec<[u8; 2]> = line.iter().map(|&s| [series[s][0], series[s][1]]).collect();
        keys.sort_unstable();
        if keys.windows(2).any(|w| w[0] == w[1]) {
            return Err(malformed("tag line repeats a key"));
        }
        lines.push(line);
    }
    Ok((series, lines))
}

/// Decodes `src` into the aux bytes of `n_records` records (appended to `tags`, their
/// lengths to `lens`), which must total exactly `tags_len` bytes.
pub(crate) fn decode(
    src: &[u8],
    n_records: usize,
    tags_len: usize,
    dctx: &mut zstd_safe::DCtx,
    phrase: &mut Option<Box<phrase_codec::Decoder>>,
    tags: &mut Vec<u8>,
    lens: &mut Vec<u64>,
) -> Result<()> {
    let mut c = Cursor(src);

    let (series, lines) = read_tables(&mut c, src.len())?;
    let n_series = series.len();

    // line ids (all line 0 when there is one line), then the number of values each
    // series holds
    let line_ids: Vec<u32> = if lines.len() == 1 {
        vec![0; n_records]
    } else {
        let raw = read_stream(&mut c, Kind::Int(4), n_records, n_records * 4, dctx, phrase)?;
        raw[..n_records * 4]
            .as_chunks::<4>()
            .0
            .iter()
            .map(|id| u32::from_le_bytes(*id))
            .collect()
    };
    // (counted per line first, so the work is bounded by the payload and the record count,
    // not their product)
    let mut uses = vec![0usize; lines.len()];
    for &id in &line_ids {
        *uses
            .get_mut(id as usize)
            .ok_or_else(|| malformed("bad tag line id"))? += 1;
    }
    let mut counts = vec![0usize; n_series];
    for (line, n) in lines.iter().zip(uses) {
        for &s in line {
            counts[s] += n;
        }
    }
    // each series holds a subset of the output bytes, and all of them exactly fill it
    let mut budget = tags_len;
    let mut values = Vec::with_capacity(n_series);
    for (id4, &n) in series.iter().zip(&counts) {
        let data = read_stream(&mut c, Kind::of(id4[2]), n, budget, dctx, phrase)?;
        let v = Values::split(*id4, data, n)?;
        budget = n
            .checked_mul(v.head_len)
            .and_then(|heads| budget.checked_sub(heads + v.data.len() - PAD))
            .ok_or_else(|| malformed("tags exceed their column"))?;
        values.push(v);
    }
    if budget != 0 {
        return Err(malformed("tag streams do not match their column"));
    }
    if !c.0.is_empty() {
        return Err(malformed("trailing bytes in tag column"));
    }

    // Rebuild each record from its line. The checks so far make every record well formed
    // (`read_tables`: keys, types, no key twice in a line; `Values::split`: the values) and
    // the total `tags_len`, so nothing is checked again here or by the caller.
    let mut p = tags.len();
    let end = p + tags_len;
    // Safety (see `resize_uninit`): the loop writes up to `end`; the rest is truncated
    resize_uninit(tags, end + PAD);
    lens.reserve(n_records);
    for &id in &line_ids {
        let start = p;
        for &s in &lines[id as usize] {
            p = values[s].put_next(tags, p);
        }
        lens.push((p - start) as u64);
    }
    debug_assert_eq!(p, end);
    tags.truncate(end);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::TagBuf;

    fn block(n: usize) -> (Vec<u8>, Vec<u64>) {
        let (mut tags, mut lens) = (Vec::new(), Vec::new());
        let mut b = TagBuf::new();
        for i in 0..i64::try_from(n).unwrap() {
            b.clear();
            b.push_str(b"CB", format!("ACGT{}-1", i % 7).as_bytes())
                .push_str(
                    b"im",
                    format!("m84014_240128_083549_s3/{}/ccs", 1000 + i * 3).as_bytes(),
                )
                .push_int(b"NM", i % 300) // type varies: C or S
                .push_int(b"zm", 70_000 + i);
            if i % 3 == 0 {
                b.push_array(b"ML", &[i.to_le_bytes()[0], 2, 3])
                    .push_float(b"rq", 0.5);
            }
            if i % 5 == 0 {
                b.push_char(b"RE", b'E').push_str(b"XE", b"");
            }
            tags.extend_from_slice(b.as_bytes());
            lens.push(b.as_bytes().len() as u64);
        }
        lens.push(0); // a record without tags
        (tags, lens)
    }

    fn decode_all(enc: &[u8], tags_len: usize, n: usize) -> Result<(Vec<u8>, Vec<u64>)> {
        let (mut out, mut lens) = (Vec::new(), Vec::new());
        let mut dctx = zstd_safe::DCtx::create();
        decode(enc, n, tags_len, &mut dctx, &mut None, &mut out, &mut lens)?;
        Ok((out, lens))
    }

    /// Codec and transform of each stream, in order.
    fn stream_codecs(enc: &[u8]) -> Vec<(u8, u8)> {
        let mut c = Cursor(enc);
        let n_series = c.varint().unwrap();
        c.take(n_series * 4).unwrap();
        let n_lines = c.varint().unwrap();
        for _ in 0..n_lines {
            for _ in 0..c.varint().unwrap() {
                c.varint().unwrap();
            }
        }
        let mut out = Vec::new();
        while !c.0.is_empty() {
            out.push((c.u8().unwrap(), c.u8().unwrap()));
            c.varint().unwrap();
            let z = c.varint().unwrap();
            c.take(z).unwrap();
        }
        assert_eq!(out.len(), n_series + usize::from(n_lines > 1));
        out
    }

    #[test]
    fn roundtrip() {
        let (tags, lens) = block(1000);
        let mut cctx = zstd_safe::CCtx::create();
        let mut enc = vec![0xAA]; // appends
        encode(
            &tags,
            &lens,
            &mut Settled::default(),
            &mut cctx,
            0,
            &mut enc,
        )
        .unwrap();
        assert!(
            enc.len() < tags.len() / 10,
            "{} vs {}",
            enc.len(),
            tags.len()
        );
        let codecs = stream_codecs(&enc[1..]);
        // the incrementing `zm` is coded as deltas; the name-like `im` tokenized
        assert!(
            codecs.contains(&(Codec::Zstd as u8, DELTA_PLANES)),
            "{codecs:?}"
        );
        assert!(
            codecs.contains(&(Codec::NameTok as u8, PLAIN)),
            "{codecs:?}"
        );
        assert_eq!(
            decode_all(&enc[1..], tags.len(), lens.len()).unwrap(),
            (tags, lens)
        );
    }

    #[test]
    fn transforms_invert() {
        let data: Vec<u8> = (0..240u32).map(|i| (i * 37 % 251) as u8).collect();
        for w in [1, 2, 4] {
            let mut d = data.clone();
            delta(&mut d, w, false);
            let mut planes = Vec::new();
            to_planes(&d, w, &mut planes);
            let mut back = vec![0; d.len()];
            from_planes(&planes, w, &mut back);
            delta(&mut back, w, true);
            assert_eq!(back, data, "width {w}");
        }
    }

    /// Every truncation and every single-byte change either fails or decodes to the
    /// declared length; none panics.
    #[test]
    fn corrupt_input_never_panics() {
        let (tags, lens) = block(40);
        let mut cctx = zstd_safe::CCtx::create();
        let mut enc = Vec::new();
        encode(
            &tags,
            &lens,
            &mut Settled::default(),
            &mut cctx,
            100,
            &mut enc,
        )
        .unwrap(); // zstd never kept
        for n in 0..enc.len() {
            let _ = decode_all(&enc[..n], tags.len(), lens.len());
        }
        for i in 0..enc.len() {
            for x in [1u8, 0x80, 0xff] {
                let mut bad = enc.clone();
                bad[i] ^= x;
                if let Ok((out, out_lens)) = decode_all(&bad, tags.len(), lens.len()) {
                    assert_eq!(out.len(), tags.len());
                    let mut rest = out.as_slice();
                    for len in out_lens {
                        let (rec, tail) = rest.split_at(len as usize);
                        crate::Tags::parse(rec).unwrap();
                        rest = tail;
                    }
                }
            }
        }
    }

    /// The exact bytes of a small payload, so the layout cannot drift unnoticed.
    #[test]
    fn golden_bytes() {
        let mut b = TagBuf::new();
        let (mut tags, mut lens) = (Vec::new(), Vec::new());
        for i in 0..3u8 {
            b.clear();
            b.push_int(b"NM", i64::from(i));
            if i == 1 {
                b.push_str(b"CB", b"AC");
            }
            tags.extend_from_slice(b.as_bytes());
            lens.push(b.as_bytes().len() as u64);
        }
        let mut cctx = zstd_safe::CCtx::create();
        let mut enc = Vec::new();
        encode(
            &tags,
            &lens,
            &mut Settled::default(),
            &mut cctx,
            100,
            &mut enc,
        )
        .unwrap();
        #[rustfmt::skip]
        let want: &[u8] = &[
            2, b'N', b'M', b'C', 0, b'C', b'B', b'Z', 0,  // series
            2, 1, 0, 2, 0, 1,                             // lines [NM], [NM CB]
            0, 0, 12, 12, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, // line ids, stored
            0, 0, 3, 3, 0, 1, 2,                          // NM, stored
            0, 0, 3, 3, b'A', b'C', 0,                    // CB, stored
        ];
        assert_eq!(enc, want);
        assert_eq!(decode_all(&enc, tags.len(), 3).unwrap(), (tags, lens));
    }

    /// Every type, and a record without tags (the empty line).
    #[test]
    fn golden_bytes_every_type() {
        let mut b = TagBuf::new();
        b.push_char(b"XA", b'q')
            .push_int(b"c0", -1)
            .push_int(b"C0", 200)
            .push_int(b"s0", -300)
            .push_int(b"S0", 60_000)
            .push_int(b"i0", -70_000)
            .push_int(b"I0", 4_000_000_000)
            .push_float(b"rq", 1.0)
            .push_str(b"CB", b"A")
            .push_array(b"fi", &[7u8]);
        let mut tags = b.as_bytes().to_vec();
        tags.extend_from_slice(b"hxH0F\0"); // H, not built by TagBuf
        let lens = [tags.len() as u64, 0];
        let mut cctx = zstd_safe::CCtx::create();
        let mut enc = Vec::new();
        encode(
            &tags,
            &lens,
            &mut Settled::default(),
            &mut cctx,
            100,
            &mut enc,
        )
        .unwrap();
        #[rustfmt::skip]
        let want: &[u8] = &[
            11, // series: every type, 'fi' with array subtype C
            b'X', b'A', b'A', 0, b'c', b'0', b'c', 0, b'C', b'0', b'C', 0, b's', b'0', b's', 0,
            b'S', b'0', b'S', 0, b'i', b'0', b'i', 0, b'I', b'0', b'I', 0, b'r', b'q', b'f', 0,
            b'C', b'B', b'Z', 0, b'f', b'i', b'B', b'C', b'h', b'x', b'H', 0,
            2, 11, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 0, // lines: all eleven, then empty
            0, 0, 8, 8, 0, 0, 0, 0, 1, 0, 0, 0,         // line ids
            0, 0, 1, 1, b'q',                           // A
            0, 0, 1, 1, 255,                            // c -1
            0, 0, 1, 1, 200,                            // C
            0, 0, 2, 2, 212, 254,                       // s -300
            0, 0, 2, 2, 96, 234,                        // S 60000
            0, 0, 4, 4, 144, 238, 254, 255,             // i -70000
            0, 0, 4, 4, 0, 40, 107, 238,                // I 4e9
            0, 0, 4, 4, 0, 0, 128, 63,                  // f 1.0
            0, 0, 2, 2, b'A', 0,                        // Z
            0, 0, 5, 5, 1, 0, 0, 0, 7,                  // B: count, element
            0, 0, 3, 3, b'0', b'F', 0,                  // H
        ];
        assert_eq!(enc, want);
        assert_eq!(
            decode_all(&enc, tags.len(), 2).unwrap(),
            (tags, lens.to_vec())
        );
    }

    /// One line: no line-id stream; values only.
    #[test]
    fn single_line_has_no_line_ids() {
        let mut b = TagBuf::new();
        b.push_int(b"NM", 7);
        let tags = [b.as_bytes(), b.as_bytes()].concat();
        let lens = [4, 4];
        let mut cctx = zstd_safe::CCtx::create();
        let mut enc = Vec::new();
        encode(
            &tags,
            &lens,
            &mut Settled::default(),
            &mut cctx,
            100,
            &mut enc,
        )
        .unwrap();
        assert_eq!(enc, [1, b'N', b'M', b'C', 0, 1, 1, 0, 0, 0, 2, 2, 7, 7]);
        assert_eq!(decode_all(&enc, 8, 2).unwrap(), (tags, lens.to_vec()));
    }

    /// The first block settles each stream; a frozen `Settled` learns no new streams.
    #[test]
    fn settled_choices_are_reused() {
        let (tags, lens) = block(1000);
        let mut cctx = zstd_safe::CCtx::create();
        let mut settled = Settled::default();
        let mut first = Vec::new();
        encode(&tags, &lens, &mut settled, &mut cctx, 0, &mut first).unwrap();
        let n = settled.choices.len();
        assert!(n > 5 && settled.choices.values().all(|c| (1..=2).contains(&c.len())));
        // the same block again codes the same: every stream's winner was kept first
        let mut again = Vec::new();
        encode(&tags, &lens, &mut settled, &mut cctx, 0, &mut again).unwrap();
        assert_eq!(again, first);

        settled.frozen = true;
        let mut b = TagBuf::new();
        b.push_int(b"QQ", 1);
        encode(
            b.as_bytes(),
            &[4],
            &mut settled,
            &mut cctx,
            0,
            &mut Vec::new(),
        )
        .unwrap();
        assert_eq!(settled.choices.len(), n);
    }

    /// A first block too small for any codec to shrink a stream does not settle it.
    #[test]
    fn small_first_block_does_not_settle() {
        let records = |r: std::ops::Range<i64>| {
            let (mut tags, mut lens) = (Vec::new(), Vec::new());
            for i in r {
                let mut b = TagBuf::new();
                b.push_str(
                    b"im",
                    format!("m84014_240128/{}/ccs", 1000 + i * 3).as_bytes(),
                )
                .push_int(b"zm", 70_000 + i * 3);
                tags.extend_from_slice(b.as_bytes());
                lens.push(b.as_bytes().len() as u64);
            }
            (tags, lens)
        };
        let mut cctx = zstd_safe::CCtx::create();
        let (tags, lens) = records(50..5050);
        let mut fresh = Vec::new();
        encode(
            &tags,
            &lens,
            &mut Settled::default(),
            &mut cctx,
            8,
            &mut fresh,
        )
        .unwrap();
        for first in 1..50 {
            let mut settled = Settled::default();
            let (t, l) = records(0..first);
            encode(&t, &l, &mut settled, &mut cctx, 8, &mut Vec::new()).unwrap();
            let mut later = Vec::new();
            encode(&tags, &lens, &mut settled, &mut cctx, 8, &mut later).unwrap();
            assert_eq!(later.len(), fresh.len(), "after a block of {first}");
        }
    }

    /// Corrupt payloads that claim a lot are rejected without doing a lot.
    #[test]
    fn oversized_claims_are_cheap() {
        // a stream of NULs where one string is due stops at the first chunk
        let t = std::time::Instant::now();
        assert!(string_lens(&vec![0; 64 << 20], 1).is_err());
        // one line of 3,224 series, used by 20 M records of no bytes
        let mut src = Vec::new();
        let n = 3224u64; // every key
        put_varint(&mut src, n);
        for k0 in (b'A'..=b'z').filter(u8::is_ascii_alphabetic) {
            for k1 in (b'0'..=b'z').filter(u8::is_ascii_alphanumeric) {
                src.extend_from_slice(&[k0, k1, b'C', 0]);
            }
        }
        put_varint(&mut src, 1);
        put_varint(&mut src, n);
        (0..n).for_each(|i| put_varint(&mut src, i));
        assert!(decode_all(&src, 0, 20_000_000).is_err());
        // 6.4e10 steps if each record walked its line
        assert!(t.elapsed().as_secs() < 5, "{:?}", t.elapsed());
    }

    /// Streams are split strictly: the count and the end must both match.
    #[test]
    fn values_split_is_exact() {
        let s = b"AC\0\0GT\0"; // three strings, one empty
        assert_eq!(string_lens(s, 3).unwrap(), [3, 1, 3]);
        assert!(string_lens(s, 2).is_err()); // a NUL too many
        assert!(string_lens(s, 4).is_err());
        assert!(string_lens(b"AC\0GT", 1).is_err()); // unterminated
        assert_eq!(string_lens(b"", 0).unwrap(), [0usize; 0]);
        // NULs at and around the 64-byte chunk edges
        for len in [1, 62, 63, 64, 65, 127, 128, 200] {
            let one = [vec![b'x'; len - 1], vec![0]].concat();
            let data = one.repeat(5);
            assert_eq!(string_lens(&data, 5).unwrap(), [len; 5]);
            assert!(string_lens(&data[..data.len() - 1], 5).is_err());
        }

        let a = [2, 0, 0, 0, 1, 1, 2, 2, 0, 0, 0, 0]; // two `S` arrays, one empty
        assert_eq!(array_lens(&a, 2, 2).unwrap(), [8, 4]);
        assert!(array_lens(&a, 1, 2).is_err());
        assert!(array_lens(&a, 3, 2).is_err());
        assert!(array_lens(&[0xff; 4], 1, 4).is_err());
    }

    #[test]
    fn varints_are_strict() {
        let read = |b: &[u8]| Cursor(b).varint().ok();
        assert_eq!(read(&[0]), Some(0));
        assert_eq!(read(&[0x80, 0x01]), Some(128));
        assert_eq!(read(&[0x80, 0x00]), None); // overlong
        assert_eq!(read(&[0xff, 0x80, 0x00]), None);
        assert_eq!(read(&[0x80]), None); // truncated
        let mut max = vec![0xff; 9];
        max.push(0x01);
        assert_eq!(read(&max), Some(usize::MAX)); // 64-bit target
        max[9] = 0x02; // bit 64
        assert_eq!(read(&max), None);
        // an overlong count anywhere in a payload is rejected
        assert!(decode_all(&[0x80, 0x00, 1, 0], 0, 1).is_err());
    }
}
