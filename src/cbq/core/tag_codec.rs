//! [`Codec::TagCols`]: a block's tags split into streams, as CRAM stores aux fields.
//!
//! Each distinct (key, type, array subtype) is a *series* holding the values of that tag
//! across the block, and each record keeps only the id of its *tag line*, the ordered
//! list of series it has. A tag's values then compress next to each other, and each
//! series is coded on its own with whichever codec makes it smallest: a barcode column,
//! a UMI column, a counter, a name-like string, each with its own codec.
//!
//! Layout (little-endian):
//!
//! ```text
//! n_series u32 | n_series × { key [2] | type u8 | subtype u8 (0 unless B) }
//! n_lines  u32 | n_lines  × { n u8 | n × series id u16 }
//! streams: the line id of each record (u32 each), then each series' values in order,
//!          each as { codec u8 | transform u8 | raw_len u64 | z_len u64 | z_len bytes }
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
use super::header_codec;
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
    dst.extend_from_slice(&(data.len() as u64).to_le_bytes());
    dst.extend_from_slice(&(best.len() as u64).to_le_bytes());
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
/// `lens`, already validated) to `dst`. Returns `false`, leaving `dst` as it was, if the
/// block has more series or a record more tags than the layout holds.
pub(crate) fn encode(
    tags: &[u8],
    lens: &[u64],
    cctx: &mut zstd_safe::CCtx,
    min_saving: usize,
    dst: &mut Vec<u8>,
) -> Result<bool> {
    let mut series_ids: HashMap<[u8; 4], u16> = HashMap::new();
    let mut series: Vec<([u8; 4], Vec<u8>)> = Vec::new();
    let mut line_ids: HashMap<Vec<u16>, u32> = HashMap::new();
    let mut lines: Vec<Vec<u16>> = Vec::new();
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
            let id = if let Some(&id) = series_ids.get(&id4) {
                id
            } else {
                let Ok(id) = u16::try_from(series.len()) else {
                    return Ok(false);
                };
                series_ids.insert(id4, id);
                series.push((id4, Vec::new()));
                id
            };
            series[id as usize].1.extend_from_slice(value);
            line.push(id);
        }
        if line.len() > usize::from(u8::MAX) {
            return Ok(false);
        }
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

    dst.extend_from_slice(&(series.len() as u32).to_le_bytes());
    for (id4, _) in &series {
        dst.extend_from_slice(id4);
    }
    dst.extend_from_slice(&(lines.len() as u32).to_le_bytes());
    for line in &lines {
        dst.push(line.len() as u8);
        for id in line {
            dst.extend_from_slice(&id.to_le_bytes());
        }
    }
    put_stream(dst, &per_record, Kind::Int(4), cctx, min_saving)?;
    for (id4, values) in &series {
        put_stream(dst, values, Kind::of(id4[2]), cctx, min_saving)?;
    }
    Ok(true)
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
    fn u16(&mut self) -> Result<u16> {
        Ok(u16::from_le_bytes(self.take(2)?.try_into().unwrap()))
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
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
    let raw_len = usize::try_from(c.u64()?).map_err(|_| bad_len())?;
    let z_len = usize::try_from(c.u64()?).map_err(|_| bad_len())?;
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
            codec::phrase_decode_into(src, &mut out, raw_len, decoder)?;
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

    // series and lines: each entry takes at least its own bytes of `src`, which bounds
    // the allocations below
    let n_series = c.u32()? as usize;
    let mut series = Vec::with_capacity(n_series.min(src.len() / 4));
    for _ in 0..n_series {
        let id4: [u8; 4] = c.take(4)?.try_into().unwrap();
        let [k0, k1, ty, sub] = id4;
        let known = match ty {
            b'Z' | b'H' => sub == 0,
            b'B' => sub != b'A' && tag_fixed_size(sub).is_some(),
            _ => sub == 0 && tag_fixed_size(ty).is_some(),
        };
        if !known || !k0.is_ascii_alphabetic() || !k1.is_ascii_alphanumeric() {
            return Err(malformed("bad tag series"));
        }
        series.push(id4);
    }
    let n_lines = c.u32()? as usize;
    let mut lines: Vec<Vec<u16>> = Vec::with_capacity(n_lines.min(src.len()));
    for _ in 0..n_lines {
        let n = c.u8()?;
        let line = (0..n).map(|_| c.u16()).collect::<Result<Vec<_>>>()?;
        if line.iter().any(|&id| id as usize >= n_series) {
            return Err(malformed("bad tag line"));
        }
        lines.push(line);
    }

    // line ids, then the number of values each series holds
    let line_ids = read_stream(&mut c, Kind::Int(4), n_records, n_records * 4, dctx, phrase)?;
    let mut counts = vec![0usize; n_series];
    for id in line_ids.as_chunks::<4>().0 {
        let id = u32::from_le_bytes(*id) as usize;
        for &s in lines.get(id).ok_or(malformed("bad tag line id"))? {
            counts[s as usize] += 1;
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
    for id in line_ids.as_chunks::<4>().0 {
        let line = &lines[u32::from_le_bytes(*id) as usize];
        let rec_start = tags.len();
        for &s in line {
            let [k0, k1, ty, sub] = series[s as usize];
            let cur = &mut cursors[s as usize];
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
        let n_series = c.u32().unwrap() as usize;
        c.take(n_series * 4).unwrap();
        for _ in 0..c.u32().unwrap() {
            let n = c.u8().unwrap();
            c.take(n as usize * 2).unwrap();
        }
        (0..=n_series)
            .map(|_| {
                let t = (c.u8().unwrap(), c.u8().unwrap());
                c.u64().unwrap();
                let z = c.u64().unwrap();
                c.take(z as usize).unwrap();
                t
            })
            .collect()
    }

    #[test]
    fn roundtrip() {
        let (tags, lens) = block(1000);
        let mut cctx = zstd_safe::CCtx::create();
        let mut enc = vec![0xAA]; // appends
        assert!(encode(&tags, &lens, &mut cctx, 0, &mut enc).unwrap());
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
                if let Ok((out, _)) = decode_all(&bad, tags.len(), lens.len()) {
                    assert_eq!(out.len(), tags.len());
                    crate::Tags::parse(&out).unwrap();
                }
            }
        }
    }
}
