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

use std::collections::HashMap;

use zstd::zstd_safe;

use super::codec::{self, Attribute, Codec};
use super::header_codec::{self, put_varint};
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

/// Appends `data` as one stream, trialling the codecs and transforms its kind allows and
/// keeping the smallest.
fn put_stream(
    dst: &mut Vec<u8>,
    data: &[u8],
    kind: Kind,
    cctx: &mut zstd_safe::CCtx,
    min_saving: usize,
) -> Result<()> {
    let mut best = Vec::new();
    let mut best_tag = (
        codec::encode_into(&mut best, &[data], cctx, min_saving)?,
        PLAIN,
    );
    let mut trial = Vec::new();
    let mut keep = |trial: &mut Vec<u8>, tag: (Codec, u8)| {
        if trial.len() < best.len() {
            std::mem::swap(&mut best, trial);
            best_tag = tag;
        }
        trial.clear();
    };

    if let Some(w) = kind.width() {
        let mut planes = Vec::new();
        let transforms: &[u8] = match kind {
            Kind::Int(1) => &[DELTA_PLANES],
            Kind::Int(_) => &[PLANES, DELTA_PLANES],
            _ => &[PLANES],
        };
        for &t in transforms {
            let mut values = data.to_vec();
            if t == DELTA_PLANES {
                delta(&mut values, w, false);
            }
            to_planes(&values, w, &mut planes);
            let c = codec::encode_into(&mut trial, &[&planes], cctx, min_saving)?;
            keep(&mut trial, (c, t));
        }
    } else {
        if let (Codec::Phrase, _) =
            codec::phrase_encode_into(&mut trial, data, phrase_codec::Mode::Auto)
        {
            keep(&mut trial, (Codec::Phrase, PLAIN));
        }
        trial.clear();
        let (names, lens) = if kind == Kind::Str {
            split_strings(data)
        } else {
            Default::default()
        };
        if !names.is_empty() && header_codec::encode(&names, &lens, 1, cctx, &mut trial)? {
            keep(&mut trial, (Codec::NameTok, PLAIN));
        }
    }
    dst.extend_from_slice(&[best_tag.0 as u8, best_tag.1]);
    put_varint(dst, data.len() as u64);
    put_varint(dst, best.len() as u64);
    dst.extend_from_slice(&best);
    Ok(())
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
/// `lens`, already validated) to `dst`.
pub(crate) fn encode(
    tags: &[u8],
    lens: &[u64],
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
        put_stream(dst, &per_record, Kind::Int(4), cctx, min_saving)?;
    }
    for (id4, values) in &series {
        put_stream(dst, values, Kind::of(id4[2]), cctx, min_saving)?;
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
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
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

/// Decodes the next stream of `c`, holding `n` values of `kind`, into exactly `raw_len`
/// bytes (checked by the caller against what the block can hold).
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
        // every string has its NUL; every array its count
        None => raw_len >= n * if kind == Kind::Str { 1 } else { 4 } || kind == Kind::Bytes,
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
    let mut out = Vec::new();
    match codec {
        Some(codec @ (Codec::Stored | Codec::Zstd)) if transform_ok => {
            out.resize(raw_len, 0);
            codec::decode_into(Attribute::Tags, codec, src, &mut out, dctx)?;
            if let (Some(w), true) = (kind.width(), transform != PLAIN) {
                let planes = std::mem::replace(&mut out, vec![0; raw_len]);
                from_planes(&planes, w, &mut out);
                if transform == DELTA_PLANES {
                    delta(&mut out, w, true);
                }
            }
        }
        Some(Codec::Phrase) if transform == PLAIN && kind.width().is_none() => {
            let decoder = phrase.get_or_insert_with(Box::default);
            codec::phrase_decode_into(Attribute::Tags, src, &mut out, raw_len, decoder)?;
        }
        Some(Codec::NameTok) if transform == PLAIN && kind == Kind::Str && n > 0 => {
            let (mut names, mut lens) = (Vec::new(), Vec::new());
            let names_len = raw_len - n;
            header_codec::decode(src, n, names_len.max(n), dctx, &mut names, &mut lens)?;
            if names.len() != names_len {
                return Err(bad_len());
            }
            out.reserve(raw_len);
            let mut rest = names.as_slice();
            for len in lens {
                let (s, tail) = rest.split_at(len as usize);
                if s.contains(&0) {
                    return Err(malformed("NUL in tag string"));
                }
                out.extend_from_slice(s);
                out.push(0);
                rest = tail;
            }
        }
        _ => return Err(malformed("bad tag stream codec")),
    }
    Ok(out)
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
        raw.as_chunks::<4>()
            .0
            .iter()
            .map(|id| u32::from_le_bytes(*id))
            .collect()
    };
    let mut counts = vec![0usize; n_series];
    for &id in &line_ids {
        for &s in lines.get(id as usize).ok_or(malformed("bad tag line id"))? {
            counts[s] += 1;
        }
    }
    // a series holds a subset of the output bytes
    let mut budget = tags_len;
    let mut values = Vec::with_capacity(n_series);
    for (id4, &n) in series.iter().zip(&counts) {
        let v = read_stream(&mut c, Kind::of(id4[2]), n, budget, dctx, phrase)?;
        budget -= v.len();
        values.push(v);
    }
    if !c.0.is_empty() {
        return Err(malformed("trailing bytes in tag column"));
    }

    // rebuild each record from its line
    let mut cursors: Vec<Cursor> = values.iter().map(|v| Cursor(v)).collect();
    let start = tags.len();
    tags.reserve(tags_len);
    for &id in &line_ids {
        let line = &lines[id as usize];
        let rec_start = tags.len();
        for &s in line {
            let [k0, k1, ty, sub] = series[s];
            let cur = &mut cursors[s];
            let value = match ty {
                b'Z' | b'H' => {
                    let n = cur
                        .0
                        .iter()
                        .position(|&b| b == 0)
                        .ok_or(malformed("unterminated tag string"))?;
                    cur.take(n + 1)?
                }
                b'B' => {
                    let count = Cursor(cur.0).u32()? as usize;
                    let n = count
                        .checked_mul(tag_fixed_size(sub).unwrap_or(1))
                        .and_then(|n| n.checked_add(4))
                        .ok_or(malformed("bad tag array"))?;
                    cur.take(n)?
                }
                _ => cur.take(tag_fixed_size(ty).unwrap_or(0))?,
            };
            tags.extend_from_slice(&[k0, k1, ty]);
            if ty == b'B' {
                tags.push(sub);
            }
            tags.extend_from_slice(value);
            if tags.len() - start > tags_len {
                return Err(malformed("tags exceed their column"));
            }
        }
        lens.push((tags.len() - rec_start) as u64);
    }
    if tags.len() - start != tags_len || cursors.iter().any(|c| !c.0.is_empty()) {
        return Err(malformed("tag streams do not match their column"));
    }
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
        encode(&tags, &lens, &mut cctx, 0, &mut enc).unwrap();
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
        encode(&tags, &lens, &mut cctx, 100, &mut enc).unwrap(); // zstd never kept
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
        encode(&tags, &lens, &mut cctx, 100, &mut enc).unwrap();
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
        encode(&tags, &lens, &mut cctx, 100, &mut enc).unwrap();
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
        encode(&tags, &lens, &mut cctx, 100, &mut enc).unwrap();
        assert_eq!(enc, [1, b'N', b'M', b'C', 0, 1, 1, 0, 0, 0, 2, 2, 7, 7]);
        assert_eq!(decode_all(&enc, 8, 2).unwrap(), (tags, lens.to_vec()));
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
