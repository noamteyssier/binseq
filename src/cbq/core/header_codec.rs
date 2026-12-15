//! Tokenized header codec.
//!
//! A block's names are split into typed columns (split on digit / alpha / punctuation
//! runs; no platform-specific parsing) and each column is coded on its own:
//!
//! * `const`: every name has the same token
//! * `dup`:   identical to an earlier column (e.g. the `SRR.N N/1` counter)
//! * `num`:   decimal integers (<= 19 digits, fixed width or no leading zeros), coded
//!   with whichever of bit-packing, zigzag-delta, Rice-coded delta or a
//!   per-block dictionary is smallest. Only delta and Rice rely on row order;
//!   bit-packing and the dictionary do not, so shuffled reads still compress.
//! * `str`:   anything else, NUL-joined and zstd-compressed
//! * `pack`:  fixed-width `str` columns over a small alphabet (`ACGT` via `bitnuc`, or
//!   lowercase hex as nibbles), bit-packed and optionally zstd-compressed; chosen
//!   only when smaller than the `str` coding (barcodes, UMIs, UUID groups)
//!
//! Speed notes: only the winning bit-level mode is written (bit-pack and Rice sizes are
//! closed forms), Rice keeps unary quotients and k-bit remainders in separate streams so
//! neither needs a serial bit cursor, and decode assembles names a column at a time.
//!
//! Name lengths are implied by the tokens, so the length column is dropped.
//! [`encode`] returns `false` when the block does not fit (names of different shapes,
//! NUL bytes, too many tokens); the caller then falls back to plain zstd.
//!
//! This is the payload of [`Codec::NameTok`](super::Codec::NameTok). Any change to the
//! layout needs a new codec id.
//!
//! Payload: `[ncols varint]` then per column `[kind u8][len varint][body]`. Varints are
//! unsigned LEB128 in their shortest form; longer ones are rejected.

// bit-level coding reads best with the short names of its formulas
#![allow(clippy::many_single_char_names)]
// fearless_simd: generic SIMD code only gets the dispatched level's target features when it
// is inlined into the `dispatch!` call
#![allow(clippy::inline_always)]

use std::io;

use fearless_simd::{Level, dispatch, prelude::*, u8x64};
use zstd::zstd_safe;

use super::utils::resize_uninit;
use crate::{Result, error::CbqError};

const MAX_COLS: usize = 256;
const MAX_DIGITS: usize = 19; // 10^19 - 1 < 2^64

const K_CONST: u8 = 0;
const K_DUP: u8 = 1;
const K_NUM: u8 = 2;
const K_STR: u8 = 3;
const K_PACK: u8 = 4;

const ALPHA_ACGT: u8 = 0;
const ALPHA_HEX: u8 = 1;

const M_BITPACK: u8 = 0;
const M_DELTA: u8 = 1;
const M_RICE: u8 = 2;
const M_DICT: u8 = 3;

fn bad() -> crate::Error {
    io::Error::other("corrupt tokenized header block").into()
}

// ---------- primitives ----------

/// Replaces `dst` with one zstd frame of `src`.
pub(crate) fn sized_compress(
    dst: &mut Vec<u8>,
    src: &[u8],
    cctx: &mut zstd_safe::CCtx,
) -> Result<()> {
    // Safety (see `resize_uninit`): `compress2` writes the bytes we keep; the rest is truncated.
    resize_uninit(dst, zstd_safe::compress_bound(src.len()));
    let n = cctx
        .compress2(dst, src)
        .map_err(|e| io::Error::other(zstd_safe::get_error_name(e)))?;
    dst.truncate(n);
    Ok(())
}

pub(super) fn put_varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

/// Bounds-checked cursor over a payload (shared with `tag_codec`).
pub(super) struct Cur<'a>(pub(super) &'a [u8]);
impl<'a> Cur<'a> {
    fn bad() -> crate::Error {
        CbqError::MalformedBlock("truncated payload or bad varint").into()
    }
    pub(super) fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if n > self.0.len() {
            return Err(Self::bad());
        }
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        Ok(a)
    }
    pub(super) fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    /// An unsigned LEB128 varint, which must be in its shortest form.
    fn varint(&mut self) -> Result<u64> {
        let (mut v, mut shift) = (0u64, 0u32);
        loop {
            let b = self.u8()?;
            // the tenth byte holds bit 63 only; a zero last byte (after the first) is overlong
            if (shift == 63 && b > 1) || (shift > 0 && b == 0) {
                return Err(Self::bad());
            }
            v |= u64::from(b & 0x7f) << shift;
            if b < 0x80 {
                return Ok(v);
            }
            shift += 7;
        }
    }
    /// A [`varint`](Self::varint) as a `usize`.
    pub(super) fn len(&mut self) -> Result<usize> {
        usize::try_from(self.varint()?).map_err(|_| Self::bad())
    }
}

/// LSB-first bit stream: bits gather in a 64-bit accumulator that is flushed a whole word
/// at a time (no read-modify-write of memory, so no store-forwarding stalls).
struct BitWriter {
    buf: Vec<u8>,
    acc: u64,
    fill: u32, // bits in `acc`, < 64
}
impl BitWriter {
    fn with_bits(bits: u128) -> Self {
        let bytes = usize::try_from(bits.div_ceil(8)).expect("bit stream fits in memory");
        Self {
            buf: Vec::with_capacity(bytes + 8),
            acc: 0,
            fill: 0,
        }
    }
    /// Append `v < 2^nb`, `nb <= 56`.
    #[inline]
    fn put(&mut self, v: u64, nb: u32) {
        debug_assert!(nb <= 56 && v >> nb == 0);
        self.acc |= v << self.fill;
        let total = self.fill + nb;
        if total >= 64 {
            self.buf.extend_from_slice(&self.acc.to_le_bytes());
            self.fill = total - 64;
            // the bits of `v` that did not fit (none when the word ended exactly)
            self.acc = if self.fill == 0 {
                0
            } else {
                v >> (nb - self.fill)
            };
        } else {
            self.fill = total;
        }
    }
    /// Append the low `nb <= 64` bits of `v`.
    #[inline]
    fn put_wide(&mut self, v: u64, nb: u32) {
        if nb <= 56 {
            self.put(v & mask(nb), nb);
        } else {
            self.put(v & 0xffff_ffff, 32);
            self.put((v >> 32) & mask(nb - 32), nb - 32);
        }
    }
    fn finish(mut self) -> Vec<u8> {
        let tail = self.fill.div_ceil(8) as usize;
        self.buf.extend_from_slice(&self.acc.to_le_bytes()[..tail]);
        self.buf
    }
}

#[inline]
fn mask(nb: u32) -> u64 {
    if nb >= 64 { u64::MAX } else { (1u64 << nb) - 1 }
}

/// LSB-first bit reader over a zero-padded copy of the stream. Reads past the end yield
/// zeros; callers check `pos <= end` (one value's overrun at most fits in the padding).
struct BitReader {
    buf: Vec<u8>,
    pos: usize, // bit position
    end: usize, // stream length in bits
}
impl BitReader {
    const PAD: usize = 24;
    fn new(src: &[u8]) -> Self {
        let mut buf = Vec::with_capacity(src.len() + Self::PAD);
        buf.extend_from_slice(src);
        buf.resize(src.len() + Self::PAD, 0);
        Self {
            buf,
            pos: 0,
            end: src.len() * 8,
        }
    }
    /// The next >= 57 bits, LSB first. Needs `pos <= end + 64`.
    #[inline]
    fn peek(&self) -> u64 {
        let i = self.pos / 8;
        u64::from_le_bytes(self.buf[i..i + 8].try_into().unwrap()) >> (self.pos % 8)
    }
    /// `nb <= 56` bits.
    #[inline]
    fn get(&mut self, nb: u32) -> u64 {
        let v = self.peek() & mask(nb);
        self.pos += nb as usize;
        v
    }
    /// `nb <= 64` bits.
    #[inline]
    fn get_wide(&mut self, nb: u32) -> u64 {
        if nb <= 56 {
            self.get(nb)
        } else {
            let lo = self.get(32);
            lo | (self.get(nb - 32) << 32)
        }
    }
    /// Errors unless the stream holds `bits` more bits.
    fn ensure(&self, bits: u128) -> Result<()> {
        if (self.pos as u128 + bits) > self.end as u128 {
            return Err(bad());
        }
        Ok(())
    }
}

fn bits_for(max: u64) -> u32 {
    64 - max.leading_zeros()
}

fn zigzag(d: i64) -> u64 {
    ((d << 1) ^ (d >> 63)).cast_unsigned()
}
fn unzigzag(z: u64) -> i64 {
    (z >> 1).cast_signed() ^ -(z & 1).cast_signed()
}

/// Byte-plane transpose of `vals` at `w` bytes per value.
fn planes(vals: &[u64], w: usize) -> Vec<u8> {
    let m = vals.len();
    let mut out = vec![0u8; m * w];
    for (i, v) in vals.iter().enumerate() {
        for p in 0..w {
            out[p * m + i] = (v >> (8 * p)) as u8;
        }
    }
    out
}

fn unplanes(buf: &[u8], m: usize, w: usize) -> Vec<u64> {
    let mut out = vec![0u64; m];
    for p in 0..w {
        for (i, o) in out.iter_mut().enumerate() {
            *o |= u64::from(buf[p * m + i]) << (8 * p);
        }
    }
    out
}

fn width_for(max: u64) -> usize {
    (bits_for(max) as usize).div_ceil(8).max(1)
}

/// zstd frame carrying `src`, whose decoded size the reader derives itself.
fn put_zstd(out: &mut Vec<u8>, src: &[u8], cctx: &mut zstd_safe::CCtx) -> Result<()> {
    let mut z = Vec::new();
    sized_compress(&mut z, src, cctx)?;
    put_varint(out, z.len() as u64);
    out.extend_from_slice(&z);
    Ok(())
}

fn unzstd(dctx: &mut zstd_safe::DCtx, z: &[u8], expect: usize) -> Result<Vec<u8>> {
    let mut raw = Vec::with_capacity(expect);
    dctx.decompress(&mut raw, z)
        .map_err(|e| io::Error::other(zstd_safe::get_error_name(e)))?;
    if raw.len() != expect {
        return Err(bad());
    }
    Ok(raw)
}

fn get_zstd(cur: &mut Cur, dctx: &mut zstd_safe::DCtx, expect: usize) -> Result<Vec<u8>> {
    let n = cur.len()?;
    unzstd(dctx, cur.take(n)?, expect)
}

// ---------- tokenizing ----------

/// Digit and ASCII-letter bitmasks of `h[p..p + len]` (`len <= 64`, bit i = byte p + i),
/// with `S`'s vectors when the 64 bytes at `p` are in the block. Bits past `len` are
/// garbage: callers mask them.
#[inline(always)]
fn class_bits<S: Simd>(simd: S, h: &[u8], p: usize, len: usize) -> (u64, u64) {
    let Some(w) = h.get(p..p + 64) else {
        return class_bits_scalar(&h[p..p + len]);
    };
    let x = u8x64::from_slice(simd, w);
    let splat = |b: u8| u8x64::splat(simd, b);
    // unsigned `b - lo < n` with a wrapping subtract; letters folded to lowercase
    let d = (x - splat(b'0')).simd_lt(splat(10));
    let a = ((x | splat(0x20)) - splat(b'a')).simd_lt(splat(26));
    (d.to_bitmask(), a.to_bitmask())
}

/// Bitmask of the bytes of `h[p..p + len]` (`len <= 64`) equal to `x`; bits past `len`
/// are garbage.
#[inline(always)]
fn eq_bits<S: Simd>(simd: S, h: &[u8], p: usize, len: usize, x: u8) -> u64 {
    match h.get(p..p + 64) {
        Some(w) => u8x64::from_slice(simd, w)
            .simd_eq(u8x64::splat(simd, x))
            .to_bitmask(),
        None => eq_bits_scalar(&h[p..p + len], x),
    }
}

/// Scalar [`class_bits`] of a whole chunk.
fn class_bits_scalar(chunk: &[u8]) -> (u64, u64) {
    let (mut d, mut a) = (0u64, 0u64);
    for (i, &b) in chunk.iter().enumerate() {
        d |= u64::from(b.is_ascii_digit()) << i;
        a |= u64::from(b.is_ascii_alphabetic()) << i;
    }
    (d, a)
}

/// Scalar [`eq_bits`] of a whole chunk.
fn eq_bits_scalar(chunk: &[u8], x: u8) -> u64 {
    let mut m = 0u64;
    for (i, &b) in chunk.iter().enumerate() {
        m |= u64::from(b == x) << i;
    }
    m
}

/// Token starts of a byte-class bitmask chunk: where the class differs from the byte
/// before (`carry` = that byte's class bits; the name start always opens a token).
/// Mode 0 splits digit / alpha / other runs, 1 digit / non-digit, 2 alnum / delimiter,
/// 3 on a single delimiter byte (`d` = delimiter mask): each delimiter and each field
/// between two delimiters is a token, whatever the field's contents.
#[inline]
fn starts_mask(mode: usize, d: u64, a: u64, carry: (u64, u64)) -> u64 {
    let edge = |m: u64, c: u64| m ^ ((m << 1) | c);
    match mode {
        0 => edge(d, carry.0) | edge(a, carry.1),
        1 => edge(d, carry.0),
        2 => edge(d | a, carry.0 | carry.1),
        _ => d | (d << 1) | carry.0,
    }
}

/// The most frequent punctuation byte of `name` (the delimiter for mode 3).
// ponytail: chosen from the first name only; a block whose names disagree just fails mode 3
fn delimiter(name: &[u8]) -> Option<u8> {
    let mut n = [0u32; 256];
    for &b in name.iter().filter(|b| b.is_ascii_punctuation()) {
        n[usize::from(b)] += 1;
    }
    (0..=255u8)
        .filter(|&b| n[usize::from(b)] > 0)
        .max_by_key(|&b| n[usize::from(b)])
}

/// One column of a block's tokens (ranges into the block's names).
enum TokCol {
    /// Every row repeats row 0's token `s..e`.
    Const(u32, u32),
    /// Each row's token.
    Data(Vec<(u32, u32)>),
}

/// A block's tokens, column by column.
struct Tokens<'a> {
    headers: &'a [u8],
    cols: Vec<TokCol>,
}

/// Maximal runs `[c0, c1)` of columns still equal to row 0.
fn same_runs(same: &[bool]) -> Vec<(usize, usize)> {
    let mut runs = Vec::new();
    let mut c = 0;
    while c < same.len() {
        if same[c] {
            let c0 = c;
            while c < same.len() && same[c] {
                c += 1;
            }
            runs.push((c0, c));
        } else {
            c += 1;
        }
    }
    runs
}

/// Appends the token starts of the name `h[s..e]` under `mode` (`delim` is the delimiter
/// byte of mode 3). An empty name has no tokens.
#[inline(always)]
fn push_starts<S: Simd>(
    simd: S,
    h: &[u8],
    s: usize,
    e: usize,
    mode: usize,
    delim: u8,
    starts: &mut Vec<u32>,
) {
    // class bitmasks per 64-byte chunk, walked with trailing_zeros
    let mut carry = (0u64, 0u64);
    for p in (s..e).step_by(64) {
        let len = (e - p).min(64);
        let (d, a) = if mode == 3 {
            (eq_bits(simd, h, p, len, delim), 0)
        } else {
            class_bits(simd, h, p, len)
        };
        let valid = mask(len as u32);
        let (d, a) = (d & valid, a & valid);
        let mut m = starts_mask(mode, d, a, carry) & valid;
        if p == s {
            m |= 1; // the name start opens the first token
        }
        carry = (d >> 63, a >> 63);
        while m != 0 {
            starts.push((p + m.trailing_zeros() as usize) as u32);
            m &= m - 1;
        }
    }
}

/// Splits each varying field of delimiter-mode tokens by the first class mode (0..3) that
/// gives every row the same token count, so a field like `130 2` still yields numeric
/// columns; a field whose shape varies (`0.93` vs `0`) stays one column.
#[inline(always)]
fn refine<S: Simd>(simd: S, tk: Tokens<'_>) -> Tokens<'_> {
    let h = tk.headers;
    let mut total = tk.cols.len();
    let mut cols = Vec::with_capacity(total);
    let mut v = Vec::new(); // every row's sub-token starts, k per row
    for col in tk.cols {
        let TokCol::Data(rs) = &col else {
            cols.push(col);
            continue;
        };
        // a mode qualifies if every row splits into the same k > 1 tokens
        let split = (0..3).find_map(|m| {
            v.clear();
            let mut k0 = 0;
            let ok = rs.iter().enumerate().all(|(r, &(s, e))| {
                let n = v.len();
                push_starts(simd, h, s as usize, e as usize, m, 0, &mut v);
                if r == 0 {
                    k0 = v.len();
                    return k0 > 1 && total + k0 - 1 <= MAX_COLS;
                }
                v.len() - n == k0
            });
            ok.then_some(k0)
        });
        let Some(k) = split else {
            cols.push(col);
            continue;
        };
        total += k - 1;
        let tok = |&(s, e): &(u32, u32)| &h[s as usize..e as usize];
        for j in 0..k {
            let part: Vec<(u32, u32)> = rs
                .iter()
                .enumerate()
                .map(|(r, &(_, e))| {
                    let end = if j + 1 < k { v[r * k + j + 1] } else { e };
                    (v[r * k + j], end)
                })
                .collect();
            cols.push(if part.iter().all(|p| tok(p) == tok(&part[0])) {
                TokCol::Const(part[0].0, part[0].1)
            } else {
                TokCol::Data(part)
            });
        }
    }
    Tokens { headers: h, cols }
}

/// Tokens of every name, or `None` if the names do not all have the same token count.
/// Tries digit/alpha/punct runs, then digit/non-digit, then alnum/delimiter (UUIDs, hex IDs),
/// then fields of one delimiter byte (fields whose shape varies, e.g. `0.93` vs `0`).
fn tokenize<'a>(headers: &'a [u8], lens: &[u64]) -> Option<Tokens<'a>> {
    // the CPU's best vector level (detected once and cached), for the byte scans
    dispatch!(Level::new(), simd => tokenize_with(simd, headers, lens))
}

#[inline(always)]
fn tokenize_with<'a, S: Simd>(simd: S, headers: &'a [u8], lens: &[u64]) -> Option<Tokens<'a>> {
    // ponytail: u32 offsets; a multi-GiB header block just falls back to zstd
    u32::try_from(headers.len()).ok()?;
    let delim = delimiter(headers.get(..*lens.first()? as usize)?);
    'mode: for mode in 0..4 {
        if mode == 3 && delim.is_none() {
            break;
        }
        let mut starts: Vec<u32> = Vec::new();
        let mut nt0 = 0; // tokens per row
        let mut end0 = 0; // end of row 0
        let mut same: Vec<bool> = Vec::new();
        let mut runs: Vec<(usize, usize)> = Vec::new();
        let mut off = 0usize;
        for (row, &len) in lens.iter().enumerate() {
            let name = headers.get(off..off + len as usize)?;
            let row0 = starts.len();
            push_starts(
                simd,
                headers,
                off,
                off + name.len(),
                mode,
                delim.unwrap_or(0),
                &mut starts,
            );
            let nt = starts.len() - row0;
            let row_end = off + name.len();
            off = row_end;
            if row == 0 {
                if nt == 0 || nt > MAX_COLS {
                    continue 'mode;
                }
                (nt0, end0) = (nt, row_end);
                same = vec![true; nt];
                runs = vec![(0, nt)];
                starts.reserve(lens.len() * nt);
                continue;
            }
            if nt != nt0 {
                continue 'mode;
            }
            // const detection: compare each run of still-const columns as one byte span
            // against row 0; only a mismatching run is re-checked token by token
            let (st, st0) = (&starts[row0..], &starts[..nt0]);
            let span = |s: &[u32], c0: usize, c1: usize, end: usize| {
                s[c0] as usize..s.get(c1).map_or(end, |&e| e as usize)
            };
            let mut dirty = false;
            for &(c0, c1) in &runs {
                if headers[span(st, c0, c1, row_end)] == headers[span(st0, c0, c1, end0)] {
                    continue;
                }
                for c in c0..c1 {
                    same[c] &=
                        headers[span(st, c, c + 1, row_end)] == headers[span(st0, c, c + 1, end0)];
                }
                dirty = true;
            }
            if dirty {
                runs = same_runs(&same);
            }
        }
        if nt0 > 0 {
            starts.push(off as u32);
            let cols = (0..nt0)
                .map(|c| {
                    if same[c] {
                        TokCol::Const(starts[c], starts[c + 1])
                    } else {
                        let tok = |r: usize| (starts[r * nt0 + c], starts[r * nt0 + c + 1]);
                        TokCol::Data((0..lens.len()).map(tok).collect())
                    }
                })
                .collect();
            let tk = Tokens { headers, cols };
            return Some(if mode == 3 { refine(simd, tk) } else { tk });
        }
    }
    None
}

// ---------- numeric columns ----------

/// Value of the 8 ASCII digits in `w` (memory order, most significant first), or `None`
/// if any byte is not a digit (SWAR check and multiply-shift combine, as in simdjson).
#[inline]
fn digits8(w: u64) -> Option<u64> {
    let hi = w & 0xf0f0_f0f0_f0f0_f0f0;
    let carry = (w.wrapping_add(0x0606_0606_0606_0606) & 0xf0f0_f0f0_f0f0_f0f0) >> 4;
    if hi | carry != 0x3333_3333_3333_3333 {
        return None;
    }
    let v = w - 0x3030_3030_3030_3030;
    let v = (v * 10) + (v >> 8);
    let v = ((v & 0x0000_00ff_0000_00ff).wrapping_mul(100 + (1_000_000 << 32))
        + ((v >> 16) & 0x0000_00ff_0000_00ff).wrapping_mul(1 + (10_000 << 32)))
        >> 32;
    Some(v)
}

/// Decimal value of `h[s..e]` (1..=19 bytes), or `None` if it is not all digits.
#[inline]
fn parse_digits(h: &[u8], s: usize, e: usize) -> Option<u64> {
    let len = e - s;
    let load = |end: usize| u64::from_le_bytes(h[end - 8..end].try_into().unwrap());
    if len <= 8 && e >= 8 {
        // the 8 bytes ending at `e`, with the bytes before the token forced to '0'
        let pad = mask(8 * (8 - len) as u32);
        digits8((load(e) & !pad) | (0x3030_3030_3030_3030 & pad))
    } else if (9..=16).contains(&len) && e >= 16 {
        let pad = mask(8 * (16 - len) as u32);
        let hi = digits8((load(e - 8) & !pad) | (0x3030_3030_3030_3030 & pad))?;
        Some(hi * 100_000_000 + digits8(load(e))?)
    } else {
        let t = &h[s..e];
        t.iter()
            .all(u8::is_ascii_digit)
            .then(|| t.iter().fold(0u64, |a, &d| a * 10 + u64::from(d - b'0')))
    }
}

/// Parses digit tokens (ranges into `h`) into `(values, width)`; `width` is the common token
/// length (zero-padded on decode) or 0 when lengths vary without leading zeros.
fn parse_num(h: &[u8], rs: &[(u32, u32)]) -> Option<(Vec<u64>, u8)> {
    let w0 = (rs[0].1 - rs[0].0) as usize;
    let (mut fixed, mut lead0) = (true, false);
    let mut vals = Vec::with_capacity(rs.len());
    for &(s, e) in rs {
        let (s, e) = (s as usize, e as usize);
        if e == s || e - s > MAX_DIGITS {
            return None;
        }
        fixed &= e - s == w0;
        lead0 |= e - s > 1 && h[s] == b'0';
        vals.push(parse_digits(h, s, e)?);
    }
    // varying widths are only reproducible without leading zeros
    if !fixed && lead0 {
        return None;
    }
    Some((vals, if fixed { w0 as u8 } else { 0 }))
}

fn varint_len(v: u64) -> usize {
    (bits_for(v).max(1) as usize).div_ceil(7)
}

/// The distinct values of `vals`: counted up front, listed (with a `value -> index`
/// lookup) only by [`Distinct::values`], so an unpromising dictionary costs no more.
enum Distinct {
    /// `vals` is non-decreasing: the index is a running count.
    Sorted,
    /// Small range: occupancy bitmap over `v - lo` with per-word rank prefix (filled by
    /// [`Distinct::values`]).
    Bitmap {
        lo: u64,
        words: Vec<u64>,
        rank: Vec<u32>,
    },
    /// Anything else: binary search in the sorted distinct values.
    Search(Vec<u64>),
}

/// Distinct-value count of `vals` and the lookup to build its dictionary from.
fn distinct(vals: &[u64], lo: u64, hi: u64, sorted: bool) -> (usize, Distinct) {
    if sorted {
        let changes = vals.windows(2).filter(|p| p[0] != p[1]).count();
        return (changes + 1, Distinct::Sorted);
    }
    // ponytail: bitmap when it is at most ~4 words per value; wider ranges sort instead
    let nw = ((hi - lo) / 64) as usize + 1;
    if nw <= 4 * vals.len() {
        let mut words = vec![0u64; nw];
        for &v in vals {
            let o = v - lo;
            words[(o / 64) as usize] |= 1 << (o % 64);
        }
        let count = words.iter().map(|w| w.count_ones() as usize).sum();
        let rank = Vec::new();
        return (count, Distinct::Bitmap { lo, words, rank });
    }
    let mut u = vals.to_vec();
    u.sort_unstable();
    u.dedup();
    (u.len(), Distinct::Search(u))
}

impl Distinct {
    /// The sorted distinct values of `vals` (and the bitmap's rank prefix).
    fn values(&mut self, vals: &[u64]) -> Vec<u64> {
        match self {
            Distinct::Sorted => {
                let mut u = vals.to_vec();
                u.dedup();
                u
            }
            Distinct::Bitmap { lo, words, rank } => {
                let mut u = Vec::new();
                let mut acc = 0u32;
                rank.reserve(words.len());
                for (i, &w) in words.iter().enumerate() {
                    rank.push(acc);
                    acc += w.count_ones();
                    let mut b = w;
                    while b != 0 {
                        u.push(*lo + i as u64 * 64 + u64::from(b.trailing_zeros()));
                        b &= b - 1;
                    }
                }
                u
            }
            Distinct::Search(u) => u.clone(),
        }
    }
}

/// Rice payload of zigzag deltas `zz` with parameter `k`, as two back-to-back bit streams
/// (no padding between them, so the size is the classic interleaved one): first the low
/// `k` bits of every value, bit-packed, then every quotient as that many ones and a zero.
/// Neither half needs a serial cursor through variable-length codes to decode.
fn rice_bits(zz: &[u64], k: u32, bits: u128) -> Vec<u8> {
    let mut w = BitWriter::with_bits(bits);
    for &z in zz {
        w.put_wide(z, k);
    }
    for &z in zz {
        let mut q = z >> k;
        while q >= 56 {
            w.put(mask(56), 56);
            q -= 56;
        }
        w.put(mask(q as u32), q as u32 + 1); // q ones, then a zero
    }
    w.finish()
}

/// Inverse of [`rice_bits`] for `m` values.
fn unrice(body: &[u8], m: usize, k: u32) -> Result<Vec<u64>> {
    let mut r = BitReader::new(body);
    r.ensure(m as u128 * u128::from(k))?;
    let off = m * k as usize; // the unary stream starts after the remainders
    // quotients: gaps between the zero bits of the unary stream, read as 64-bit words
    // realigned from its bit offset (bits past the end count as ones)
    let (b0, sh) = (off / 8, off % 8);
    let mut qs = Vec::with_capacity(m);
    let mut next = 0u64; // unary bit where the current quotient starts
    let mut wi = 0;
    while qs.len() < m && off + wi * 64 < r.end {
        let at = b0 + wi * 8;
        let w = (u128::from_le_bytes(r.buf[at..at + 16].try_into().unwrap()) >> sh) as u64;
        let mut z = !w & mask((r.end - off - wi * 64).min(64) as u32);
        while z != 0 && qs.len() < m {
            let pos = wi as u64 * 64 + u64::from(z.trailing_zeros());
            qs.push(pos - next);
            next = pos + 1;
            z &= z - 1;
        }
        wi += 1;
    }
    // every quotient is below the stream length, so one bound covers the shifts
    if qs.len() < m
        || (k > 0 && r.end as u64 > u64::MAX >> k && qs.iter().any(|&q| q > u64::MAX >> k))
    {
        return Err(bad());
    }
    Ok(qs.into_iter().map(|q| (q << k) | r.get_wide(k)).collect())
}

/// Bit-packed index of each value in the sorted distinct values `u`.
fn dict_index(vals: &[u64], u: &[u64], lookup: &Distinct, bits: u32) -> Vec<u8> {
    let mut bw = BitWriter::with_bits(vals.len() as u128 * u128::from(bits));
    match lookup {
        Distinct::Sorted => {
            let mut i = 0u64;
            bw.put(0, bits);
            for p in vals.windows(2) {
                i += u64::from(p[1] != p[0]);
                bw.put(i, bits);
            }
        }
        Distinct::Bitmap { lo, words, rank } => {
            for &v in vals {
                let o = v - lo;
                let (wi, b) = ((o / 64) as usize, (o % 64) as u32);
                let r = rank[wi] + (words[wi] & mask(b)).count_ones();
                bw.put(u64::from(r), bits);
            }
        }
        Distinct::Search(_) => {
            for v in vals {
                bw.put(u.binary_search(v).unwrap() as u64, bits);
            }
        }
    }
    bw.finish()
}

/// The numeric mode `encode_num` settled on.
enum Pick {
    Pack,
    Rice(u32),
    Built(Vec<u8>),
}

fn encode_num(vals: &[u64], width: u8, cctx: &mut zstd_safe::CCtx) -> Result<Vec<u8>> {
    let n = vals.len();
    let (mut lo, mut hi, mut sorted) = (vals[0], vals[0], true);
    for p in vals.windows(2) {
        lo = lo.min(p[1]);
        hi = hi.max(p[1]);
        sorted &= p[0] <= p[1];
    }
    // Bit-pack and Rice sizes are exact up front, so only the winner gets written; the
    // zstd-backed candidates are built to be priced. Ties keep the earlier mode.
    let bits = bits_for(hi - lo);
    let packed_len = 3 + varint_len(lo) + (n as u128 * u128::from(bits)).div_ceil(8) as usize;
    let (mut pick, mut best_len) = (Pick::Pack, packed_len);

    // zigzag deltas: Rice codes, and byte planes + zstd
    let zz: Vec<u64> = vals
        .windows(2)
        .map(|p| zigzag(p[1].wrapping_sub(p[0]).cast_signed()))
        .collect();
    // the best Rice parameter sits near log2 of the mean, so only a few are priced
    let mean = (zz.iter().map(|&z| u128::from(z)).sum::<u128>() / zz.len() as u128) as u64;
    let k0 = bits_for(mean);
    let kmin = k0.saturating_sub(2);
    let kmax = (k0 + 1).min(63);
    let mut sums = [0u64; 4]; // sum of z >> k for k = kmin.. (saturating: only small sums matter)
    for &z in &zz {
        for (j, s) in sums.iter_mut().enumerate() {
            *s = s.saturating_add(z >> (kmin + j as u32).min(63));
        }
    }
    let cost = |k: u32| -> u128 {
        u128::from(sums[(k - kmin) as usize]) + zz.len() as u128 * (1 + u128::from(k))
    };
    let k = (kmin..=kmax).min_by_key(|&k| cost(k)).unwrap();
    if cost(k).div_ceil(8) < packed_len as u128 {
        let rice_len = 3 + varint_len(vals[0]) + cost(k).div_ceil(8) as usize;
        if rice_len < best_len {
            (pick, best_len) = (Pick::Rice(k), rice_len);
        }
        // ponytail: planes+zstd can only beat bit-packing when the deltas have structure,
        // which Rice already shows; skipping it on unordered columns saves a zstd call.
        let w = width_for(zz.iter().copied().max().unwrap_or(0));
        let mut c = vec![width, M_DELTA];
        put_varint(&mut c, vals[0]);
        c.push(w as u8);
        put_zstd(&mut c, &planes(&zz, w), cctx)?;
        if c.len() < best_len {
            best_len = c.len();
            pick = Pick::Built(c);
        }
    }

    // dictionary of the block's distinct values (sorted, delta coded) + bit-packed index
    {
        let (nu, mut lookup) = distinct(vals, lo, hi, sorted);
        // price the dictionary before building it: index bits + gap bits per distinct value
        let est = (n as u64 * u64::from(bits_for(nu as u64 - 1))
            + nu as u64 * u64::from(bits_for((hi - lo) / nu as u64) + 1))
            / 8;
        if nu < n && (est as f64) < best_len as f64 * 1.15 {
            let u = lookup.values(vals);
            let du: Vec<u64> = std::iter::once(u[0])
                .chain(u.windows(2).map(|p| p[1] - p[0]))
                .collect();
            let w = width_for(du.iter().copied().max().unwrap());
            let bits = bits_for(u.len() as u64 - 1);
            let mut c = vec![width, M_DICT];
            put_varint(&mut c, u.len() as u64);
            c.push(w as u8);
            put_zstd(&mut c, &planes(&du, w), cctx)?;
            c.extend(dict_index(vals, &u, &lookup, bits));
            if c.len() < best_len {
                pick = Pick::Built(c);
            }
        }
    }
    Ok(match pick {
        Pick::Built(c) => c,
        Pick::Pack => {
            let mut c = vec![width, M_BITPACK];
            put_varint(&mut c, lo);
            c.push(bits as u8);
            let mut w = BitWriter::with_bits(n as u128 * u128::from(bits));
            for &v in vals {
                w.put_wide(v - lo, bits);
            }
            c.extend(w.finish());
            c
        }
        Pick::Rice(k) => {
            let mut c = vec![width, M_RICE];
            put_varint(&mut c, vals[0]);
            c.push(k as u8);
            c.extend(rice_bits(&zz, k, cost(k)));
            c
        }
    })
}

fn decode_num(body: &[u8], n: usize, dctx: &mut zstd_safe::DCtx) -> Result<(Vec<u64>, u8)> {
    let mut cur = Cur(body);
    let width = cur.u8()?;
    let mode = cur.u8()?;
    let mut vals = Vec::with_capacity(n);
    match mode {
        M_BITPACK => {
            let lo = cur.varint()?;
            let bits = u32::from(cur.u8()?);
            if bits > 64 {
                return Err(bad());
            }
            let mut r = BitReader::new(cur.0);
            r.ensure(n as u128 * u128::from(bits))?;
            vals.extend((0..n).map(|_| lo.wrapping_add(r.get_wide(bits))));
        }
        M_DELTA | M_RICE => {
            let mut prev = cur.varint()?;
            vals.push(prev);
            let zz: Vec<u64> = if mode == M_DELTA {
                let w = usize::from(cur.u8()?);
                if !(1..=8).contains(&w) {
                    return Err(bad());
                }
                let raw = get_zstd(&mut cur, dctx, (n - 1) * w)?;
                unplanes(&raw, n - 1, w)
            } else {
                let k = u32::from(cur.u8()?);
                if k > 63 {
                    return Err(bad());
                }
                unrice(cur.0, n - 1, k)?
            };
            for z in zz {
                prev = prev.wrapping_add(unzigzag(z).cast_unsigned());
                vals.push(prev);
            }
        }
        M_DICT => {
            let nd = cur.len()?;
            let w = usize::from(cur.u8()?);
            if nd == 0 || nd > n || !(1..=8).contains(&w) {
                return Err(bad());
            }
            let raw = get_zstd(&mut cur, dctx, nd * w)?;
            let mut acc = 0u64;
            let dict: Vec<u64> = unplanes(&raw, nd, w)
                .into_iter()
                .map(|d| {
                    acc = acc.wrapping_add(d);
                    acc
                })
                .collect();
            let bits = bits_for(nd as u64 - 1);
            let mut r = BitReader::new(cur.0);
            r.ensure(n as u128 * u128::from(bits))?;
            for _ in 0..n {
                vals.push(*dict.get(r.get(bits) as usize).ok_or_else(bad)?);
            }
        }
        _ => return Err(bad()),
    }
    Ok((vals, width))
}

// ---------- block encode / decode ----------

/// Which rows a column's values land on. With `stride` 1 every column is lane 0 (all rows).
/// With `stride` 2 (interleaved mates) lane 0 repeats each value on both mates of a pair,
/// lane 1 is the first mate's tokens only and lane 2 the second mate's.
const LANE_BOTH: u8 = 0;

/// Whether a column of `lane` writes to the `mate` (0 or 1) row of each pair.
fn applies(stride: usize, lane: u8, mate: usize) -> bool {
    stride == 1 || lane == LANE_BOTH || usize::from(lane) == mate + 1
}

/// One output column before serialization.
enum Content {
    Const(Vec<u8>),
    Data(Vec<(u32, u32)>), // token ranges, one per row of the lane
}
struct Item {
    lane: u8,
    content: Content,
}

fn same_tokens(h: &[u8], a: &[(u32, u32)], b: &[(u32, u32)]) -> bool {
    let tok = |&(s, e): &(u32, u32)| &h[s as usize..e as usize];
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| tok(x) == tok(y))
}

/// Adjacent constants of the same lane merge into one column.
fn push_const(items: &mut Vec<Item>, lane: u8, t: &[u8]) {
    if let Some(Item {
        lane: l,
        content: Content::Const(b),
    }) = items.last_mut()
        && *l == lane
    {
        b.extend_from_slice(t);
        return;
    }
    items.push(Item {
        lane,
        content: Content::Const(t.to_vec()),
    });
}

/// Splits the tokenized columns into lane items. Unpaired blocks are one lane; paired
/// blocks keep a column once when both mates agree on every row, and otherwise code each
/// mate's tokens separately (a mate that is itself constant, like `/1`, costs only bytes).
fn lane_items(tk: Tokens, stride: usize) -> Vec<Item> {
    let h = tk.headers;
    let mut items: Vec<Item> = Vec::new();
    for col in tk.cols {
        let rs = match col {
            TokCol::Const(s, e) => {
                push_const(&mut items, LANE_BOTH, &h[s as usize..e as usize]);
                continue;
            }
            TokCol::Data(rs) => rs,
        };
        if stride == 1 {
            items.push(Item {
                lane: LANE_BOTH,
                content: Content::Data(rs),
            });
            continue;
        }
        let ev: Vec<(u32, u32)> = rs.iter().step_by(2).copied().collect();
        let od: Vec<(u32, u32)> = rs.iter().skip(1).step_by(2).copied().collect();
        if same_tokens(h, &ev, &od) {
            items.push(Item {
                lane: LANE_BOTH,
                content: Content::Data(ev),
            });
            continue;
        }
        for (lane, v) in [(1u8, ev), (2u8, od)] {
            let t0 = &h[v[0].0 as usize..v[0].1 as usize];
            if v.iter().all(|&(s, e)| &h[s as usize..e as usize] == t0) {
                push_const(&mut items, lane, t0);
            } else {
                items.push(Item {
                    lane,
                    content: Content::Data(v),
                });
            }
        }
    }
    items
}

/// Tokenize and encode a block's names (`lens[i]` bytes each, concatenated in `headers`),
/// appending the payload to `out`. `stride` is 2 for interleaved mate pairs, else 1.
/// Returns `false` (leaving `out` untouched) if the block can't be tokenized.
pub(crate) fn encode(
    headers: &[u8],
    lens: &[u64],
    stride: usize,
    cctx: &mut zstd_safe::CCtx,
    out: &mut Vec<u8>,
) -> Result<bool> {
    // ponytail: NUL is the str-column separator; names containing one just fall back to zstd
    if lens.is_empty() || !lens.len().is_multiple_of(stride) || headers.contains(&0) {
        return Ok(false);
    }
    let Some(tk) = tokenize(headers, lens) else {
        return Ok(false);
    };
    let items = lane_items(tk, stride);
    let mut buf = vec![stride as u8];
    put_varint(&mut buf, items.len() as u64);
    // earlier data columns, for `dup` detection: (emitted index, token ranges)
    let mut data: Vec<(usize, &Vec<(u32, u32)>)> = Vec::new();
    for (idx, item) in items.iter().enumerate() {
        let (kind, body) = match &item.content {
            Content::Const(t) => (K_CONST, t.clone()),
            Content::Data(rs) => {
                let prev = data.iter().find(|(_, p)| same_tokens(headers, p, rs));
                let r = if let Some(&(j, _)) = prev {
                    let mut b = Vec::new();
                    put_varint(&mut b, j as u64);
                    (K_DUP, b)
                } else if let Some((vals, width)) = parse_num(headers, rs) {
                    (K_NUM, encode_num(&vals, width, cctx)?)
                } else {
                    let toks: Vec<&[u8]> = rs
                        .iter()
                        .map(|&(s, e)| &headers[s as usize..e as usize])
                        .collect();
                    match pack_str(&toks, cctx)? {
                        // the text can only beat the packing on repeats zstd cannot see in
                        // packed bytes that it could not shrink, or whose tokens straddle
                        // byte boundaries; otherwise skip pricing the str coding
                        Some((p, false)) => (K_PACK, p),
                        pack => {
                            let joined = toks.join(&0u8);
                            let mut b = Vec::new();
                            put_zstd(&mut b, &joined, cctx)?;
                            put_varint(&mut b, joined.len() as u64);
                            match pack {
                                // ponytail: a marginal win is not worth the slower decode
                                Some((p, _)) if p.len() * 10 < b.len() * 9 => (K_PACK, p),
                                _ => (K_STR, b),
                            }
                        }
                    }
                };
                data.push((idx, rs));
                r
            }
        };
        buf.push(kind | item.lane << 4);
        put_varint(&mut buf, body.len() as u64);
        buf.extend_from_slice(&body);
    }
    out.extend_from_slice(&buf);
    Ok(true)
}

/// Bit-packs a column of equal-width tokens over `ACGT` (via `bitnuc`) or lowercase hex.
/// Body: `[alphabet u8][width varint][flag u8][payload]`, the payload raw (flag 0) or one
/// zstd frame (flag 1), whichever is smaller, and whether a str coding could still be
/// smaller: only if zstd shrank the packing and tokens are not byte-aligned in it.
/// `None` if the column does not fit.
fn pack_str(toks: &[&[u8]], cctx: &mut zstd_safe::CCtx) -> Result<Option<(Vec<u8>, bool)>> {
    let w = toks[0].len();
    if w == 0 || toks.iter().any(|t| t.len() != w) {
        return Ok(None);
    }
    let all = |f: fn(u8) -> bool| toks.iter().all(|t| t.iter().all(|&b| f(b)));
    let text = toks.concat();
    let (alphabet, packed, aligned) = if all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        let mut packed = Vec::new();
        bitnuc::encode_resize(&text, &mut packed);
        (ALPHA_ACGT, packed, w.is_multiple_of(4))
    } else {
        // lowercase hex: nibble value, or 0x10 for any other byte, checked once at the end
        static NIB: [u8; 256] = {
            let mut t = [0x10u8; 256];
            let mut i = 0;
            while i < 16 {
                t[b"0123456789abcdef"[i] as usize] = i as u8;
                i += 1;
            }
            t
        };
        let mut bad = 0u8;
        let packed = text
            .chunks(2)
            .map(|c| {
                let (lo, hi) = (
                    NIB[usize::from(c[0])],
                    c.get(1).map_or(0, |&b| NIB[usize::from(b)]),
                );
                bad |= lo | hi;
                lo | hi << 4
            })
            .collect();
        if bad & 0x10 != 0 {
            return Ok(None);
        }
        (ALPHA_HEX, packed, w.is_multiple_of(2))
    };
    let mut z = Vec::new();
    sized_compress(&mut z, &packed, cctx)?;
    let mut body = vec![alphabet];
    put_varint(&mut body, w as u64);
    let zstd = z.len() < packed.len();
    body.push(u8::from(zstd));
    body.extend_from_slice(if zstd { &z } else { &packed });
    Ok(Some((body, zstd && !aligned)))
}

/// Inverse of [`pack_str`] for `m` tokens: a [`Col::Fixed`] of width `w`.
fn unpack_str(body: &[u8], m: usize, max_bytes: usize, dctx: &mut zstd_safe::DCtx) -> Result<Col> {
    let mut b = Cur(body);
    let alphabet = b.u8()?;
    let w = b.len()?;
    let flag = b.u8()?;
    let total = m
        .checked_mul(w)
        .filter(|&t| w >= 1 && t <= max_bytes)
        .ok_or_else(bad)?;
    let packed_len = match alphabet {
        ALPHA_ACGT => total.div_ceil(4),
        ALPHA_HEX => total.div_ceil(2),
        _ => return Err(bad()),
    };
    let packed = match flag {
        0 if b.0.len() == packed_len => b.0.to_vec(),
        1 => unzstd(dctx, b.0, packed_len)?,
        _ => return Err(bad()),
    };
    let mut text = Vec::new();
    if alphabet == ALPHA_ACGT {
        bitnuc::decode_resize(&packed, total, &mut text).map_err(|_| bad())?;
    } else {
        // each packed byte is two hex digits, low nibble first
        static PAIRS: [[u8; 2]; 256] = {
            let hex = b"0123456789abcdef";
            let mut t = [[0u8; 2]; 256];
            let mut i = 0;
            while i < 256 {
                t[i] = [hex[i & 15], hex[i >> 4]];
                i += 1;
            }
            t
        };
        text = packed.iter().flat_map(|&p| PAIRS[usize::from(p)]).collect();
        text.truncate(total);
    }
    Ok(Col::Fixed(text, w))
}

enum Col {
    Const(Vec<u8>),
    Dup(usize),
    Num(Vec<u64>, usize),
    Str(Vec<u8>, Vec<usize>), // joined tokens, start offsets + sentinel
    Fixed(Vec<u8>, usize),    // concatenated tokens of one width
}

/// One column of the row assembly, with the longest token it can write.
enum Op<'c> {
    Const(&'c [u8]),
    /// Values, their written lengths, and the longest.
    Num(&'c [u64], Vec<u8>, usize),
    Str(&'c [u8], &'c [usize], usize),
    Fixed(&'c [u8], usize),
}
impl Op<'_> {
    fn max_len(&self) -> usize {
        match self {
            Op::Const(t) => t.len(),
            Op::Num(_, _, l) | Op::Str(_, _, l) | Op::Fixed(_, l) => *l,
        }
    }
}

/// Decode a payload of `n` names, appending to `headers` and `lens`. `max_bytes` bounds the
/// decoded size (a block never holds more header bytes than its block size), so a corrupt
/// payload cannot request a huge allocation.
pub(crate) fn decode(
    payload: &[u8],
    n: usize,
    max_bytes: usize,
    dctx: &mut zstd_safe::DCtx,
    headers: &mut Vec<u8>,
    lens: &mut Vec<u64>,
) -> Result<()> {
    decode_with(payload, n, max_bytes, false, dctx, headers, lens)
}

/// [`decode`], each name followed by a NUL (counted in its length and by `max_bytes`) if
/// `nul`.
pub(crate) fn decode_with(
    payload: &[u8],
    n: usize,
    max_bytes: usize,
    nul: bool,
    dctx: &mut zstd_safe::DCtx,
    headers: &mut Vec<u8>,
    lens: &mut Vec<u64>,
) -> Result<()> {
    let mut cur = Cur(payload);
    let stride = usize::from(cur.u8()?);
    let ncols = cur.len()?;
    if !(1..=2).contains(&stride) || n == 0 || !n.is_multiple_of(stride) || n > max_bytes {
        return Err(bad());
    }
    if ncols == 0 || ncols > 2 * MAX_COLS {
        return Err(bad());
    }
    let m = n / stride; // values per lane
    let cols = decode_cols(&mut cur, ncols, m, stride, max_bytes, dctx)?;
    let ops: Vec<(Op, u8)> = cols
        .iter()
        .map(|(lane, c)| {
            let c = match c {
                Col::Dup(j) => &cols[*j].1, // j < i and dups point at a non-dup column
                c => c,
            };
            let op = match c {
                Col::Const(t) => Op::Const(t),
                Col::Num(v, w) => {
                    // lengths up front, off the row loop's serial chain of positions
                    let lens: Vec<u8> = v.iter().map(|&x| digits(x).max(*w) as u8).collect();
                    let hi = lens.iter().copied().max().unwrap_or(1);
                    Op::Num(v, lens, usize::from(hi))
                }
                Col::Str(raw, offs) => {
                    let hi = offs.windows(2).map(|o| o[1] - o[0] - 1).max().unwrap_or(0);
                    Op::Str(raw, offs, hi)
                }
                Col::Fixed(t, w) => Op::Fixed(t, *w),
                Col::Dup(_) => unreachable!(),
            };
            (op, *lane)
        })
        .collect();
    // Row-major: each name is written once, left to right, at a running position. The
    // output grows a row bound at a time (its zero fill is the only cost of that), and the
    // running size is checked against `max_bytes` so a corrupt payload stays bounded.
    let lists: Vec<Vec<&Op>> = (0..stride)
        .map(|mate| {
            ops.iter()
                .filter(|(_, l)| applies(stride, *l, mate))
                .map(|(o, _)| o)
                .collect()
        })
        .collect();
    let bounds: Vec<usize> = lists
        .iter()
        .map(|l| l.iter().map(|o| o.max_len()).sum::<usize>() + usize::from(nul))
        .collect();
    let start = headers.len();
    // 8 bytes of slack past every row bound for `write_num`'s whole-word writes
    let hint = (m * bounds.iter().sum::<usize>()).min(max_bytes) + 8;
    headers.resize(start + hint, 0);
    lens.reserve(n);
    let mut pos = start;
    for p in 0..m {
        for (mate, list) in lists.iter().enumerate() {
            if pos + bounds[mate] + 8 > headers.len() {
                let want = (2 * (headers.len() - start)).max(pos - start + bounds[mate] + 8);
                headers.resize(start + want, 0);
            }
            let out = &mut headers[..];
            let row = pos;
            for op in list {
                match op {
                    Op::Const(t) => {
                        copy_small(out, pos, t);
                        pos += t.len();
                    }
                    Op::Num(v, lens, _) => {
                        let len = usize::from(lens[p]);
                        write_num(out, pos, len, v[p]);
                        pos += len;
                    }
                    Op::Str(raw, offs, _) => {
                        let t = &raw[offs[p]..offs[p + 1] - 1];
                        copy_small(out, pos, t);
                        pos += t.len();
                    }
                    Op::Fixed(t, w) => {
                        copy_small(out, pos, &t[p * w..(p + 1) * w]);
                        pos += w;
                    }
                }
            }
            if nul {
                out[pos] = 0;
                pos += 1;
            }
            if pos - start > max_bytes {
                return Err(bad());
            }
            lens.push((pos - row) as u64);
        }
    }
    headers.truncate(pos);
    Ok(())
}

/// Parses the `ncols` column bodies of a payload; each has `m` values per lane.
///
/// Every column writes at least some bytes of output (a number at least a digit per row, a
/// string its tokens, ...), charged against `max_bytes` before the column is decoded, so a
/// payload of many columns cannot allocate far more than the names it claims to hold.
fn decode_cols(
    cur: &mut Cur,
    ncols: usize,
    m: usize,
    stride: usize,
    max_bytes: usize,
    dctx: &mut zstd_safe::DCtx,
) -> Result<Vec<(u8, Col)>> {
    let mut cols: Vec<(u8, Col)> = Vec::with_capacity(ncols);
    let mut charges: Vec<usize> = Vec::with_capacity(ncols);
    let mut budget = max_bytes;
    let charge = |budget: &mut usize, n: usize| -> Result<()> {
        *budget = budget.checked_sub(n).ok_or_else(bad)?;
        Ok(())
    };
    for i in 0..ncols {
        let tag = cur.u8()?;
        let (kind, lane) = (tag & 0x0f, tag >> 4);
        if lane > if stride == 1 { 0 } else { 2 } {
            return Err(bad());
        }
        let len = cur.len()?;
        let body = cur.take(len)?;
        let before = budget;
        let col = match kind {
            K_CONST => {
                charge(&mut budget, body.len().saturating_mul(m))?;
                Col::Const(body.to_vec())
            }
            K_DUP => {
                let j = Cur(body).len()?;
                if j >= i {
                    return Err(bad());
                }
                charge(&mut budget, charges[j])?;
                Col::Dup(match cols[j].1 {
                    Col::Dup(k) => k,
                    _ => j,
                })
            }
            K_NUM => {
                charge(&mut budget, m)?; // at least one digit per row
                let (v, w) = decode_num(body, m, dctx)?;
                Col::Num(v, usize::from(w))
            }
            K_PACK => {
                let col = unpack_str(body, m, budget, dctx)?;
                if let Col::Fixed(_, w) = col {
                    charge(&mut budget, m * w)?;
                }
                col
            }
            K_STR => {
                let mut b = Cur(body);
                // frame length comes first, then the raw length after it
                let zlen = b.len()?;
                let z = b.take(zlen)?;
                let raw_len = b.len()?;
                // m tokens are separated by m - 1 NULs, which `max_bytes` does not count
                let text = raw_len.checked_add(1).and_then(|l| l.checked_sub(m));
                charge(&mut budget, text.ok_or_else(bad)?)?;
                let raw = unzstd(dctx, z, raw_len)?;
                let mut offs = Vec::with_capacity(m + 1);
                offs.push(0usize);
                offs.extend(
                    raw.iter()
                        .enumerate()
                        .filter(|&(_, &c)| c == 0)
                        .map(|(p, _)| p + 1),
                );
                if offs.len() != m {
                    return Err(bad());
                }
                offs.push(raw_len + 1); // sentinel: every token ends one before the next start
                Col::Str(raw, offs)
            }
            _ => return Err(bad()),
        };
        charges.push(before - budget);
        cols.push((lane, col));
    }
    Ok(cols)
}

/// `out[p..p + t.len()] = t` with at most two overlapping fixed-size copies for short
/// tokens (no `memcpy` call, nothing written outside the range).
#[inline]
fn copy_small(out: &mut [u8], p: usize, t: &[u8]) {
    let l = t.len();
    let o = &mut out[p..p + l];
    if l >= 16 {
        o.copy_from_slice(t);
    } else if l >= 8 {
        o[..8].copy_from_slice(&t[..8]);
        o[l - 8..].copy_from_slice(&t[l - 8..]);
    } else if l >= 4 {
        o[..4].copy_from_slice(&t[..4]);
        o[l - 4..].copy_from_slice(&t[l - 4..]);
    } else if l > 0 {
        o[0] = t[0];
        o[l / 2] = t[l / 2];
        o[l - 1] = t[l - 1];
    }
}

/// Decimal digit count of `x` (1 for 0).
#[inline]
fn digits(x: u64) -> usize {
    x.checked_ilog10().map_or(1, |d| d as usize + 1)
}

static DIGIT_PAIRS: [u8; 200] = {
    let mut t = [0u8; 200];
    let mut i = 0;
    while i < 100 {
        t[2 * i] = b'0' + (i / 10) as u8;
        t[2 * i + 1] = b'0' + (i % 10) as u8;
        i += 1;
    }
    t
};

/// The 8 zero-padded decimal digits of `x < 10^8` as ASCII, most significant in the low
/// byte (memory order), by splitting into 4-, 2- and 1-digit lanes with multiply-shifts.
#[inline]
fn ascii8(x: u64) -> u64 {
    let v = (x / 10_000) | ((x % 10_000) << 32); // two lanes < 10^4
    let hi = ((v * 5243) >> 19) & 0x0000_007f_0000_007f; // lane / 100, exact below 43699
    let v = hi | ((v - hi * 100) << 16); // four 16-bit lanes < 100
    let hi = ((v * 103) >> 10) & 0x000f_000f_000f_000f; // lane / 10, exact below 1029
    (hi | ((v - hi * 10) << 8)) + 0x3030_3030_3030_3030
}

/// Writes `x` right-aligned into `out[p..p + len]`, zero-padded; up to 8 bytes past it
/// may be overwritten (callers leave that slack and write over it next).
#[inline]
fn write_num(out: &mut [u8], p: usize, len: usize, x: u64) {
    if len <= 8 {
        // the len low digits, shifted down to the first bytes
        let w = ascii8(x) >> (8 * (8 - len));
        out[p..p + 8].copy_from_slice(&w.to_le_bytes());
    } else {
        write_digits(&mut out[p..p + len], x);
    }
}

/// Writes `x` right-aligned into `buf`, zero-padding the left.
#[inline]
fn write_digits(buf: &mut [u8], mut x: u64) {
    let mut i = buf.len();
    while i >= 2 {
        let d = (x % 100) as usize * 2;
        x /= 100;
        buf[i - 2..i].copy_from_slice(&DIGIT_PAIRS[d..d + 2]);
        i -= 2;
    }
    if i == 1 {
        buf[0] = b'0' + (x % 10) as u8;
    }
}

#[cfg(test)]
#[allow(clippy::format_collect)]
mod tests {
    use super::*;

    fn roundtrip(names: &[Vec<u8>]) -> Option<usize> {
        roundtrip_stride(names, 1)
    }

    fn roundtrip_stride(names: &[Vec<u8>], stride: usize) -> Option<usize> {
        let headers: Vec<u8> = names.concat();
        let lens: Vec<u64> = names.iter().map(|n| n.len() as u64).collect();
        let mut cctx = zstd_safe::CCtx::create();
        let mut out = Vec::new();
        if !encode(&headers, &lens, stride, &mut cctx, &mut out).unwrap() {
            assert!(out.is_empty());
            return None;
        }
        let (mut h, mut l) = (Vec::new(), Vec::new());
        decode(
            &out,
            names.len(),
            headers.len().max(names.len()), // the bound a block passes
            &mut zstd_safe::DCtx::create(),
            &mut h,
            &mut l,
        )
        .unwrap();
        assert_eq!(h, headers);
        assert_eq!(l, lens);
        Some(out.len())
    }

    fn lcg(s: &mut u64) -> u64 {
        *s = s
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        *s >> 33
    }

    fn illumina(n: usize, shuffle: bool) -> Vec<Vec<u8>> {
        let mut s = 7;
        let mut y = 1000u64;
        let mut v: Vec<Vec<u8>> = (0..n)
            .map(|i| {
                y += lcg(&mut s) % 3 * 16;
                format!(
                    "SRR1.{} LH00544:371:232MVLLT3:8:1101:{}:{y}/1",
                    i + 1,
                    lcg(&mut s) % 35000
                )
                .into_bytes()
            })
            .collect();
        if shuffle {
            for i in (1..v.len()).rev() {
                v.swap(i, lcg(&mut s) as usize % (i + 1));
            }
        }
        v
    }

    /// Names that are one string token each: the string column holds the names and a
    /// NUL between each, more than the names' own bytes the decoder is bounded by.
    /// Many cheap columns share one budget: 512 zero-width numeric columns over 1000 rows
    /// claim at least 512 KB of names, far past a 9 KB bound, so they are refused before
    /// any is decoded (each alone fits the bound).
    #[test]
    fn columns_share_one_budget() {
        let (m, ncols) = (1000, 512);
        let mut payload = Vec::new();
        for _ in 0..ncols {
            payload.push(K_NUM);
            put_varint(&mut payload, 4);
            payload.extend_from_slice(&[0, 0, 0, 0]); // width 0, bitpack, lo 0, 0 bits
        }
        let mut dctx = zstd_safe::DCtx::create();
        let mut decode = |ncols| decode_cols(&mut Cur(&payload), ncols, m, 1, 9 * m, &mut dctx);
        assert!(decode(8).is_ok());
        assert!(decode(ncols).is_err());
    }

    #[test]
    fn single_string_column_within_bound() {
        for names in [
            vec![&b"abcdefgh"[..], b"zzzzqqqq", b"mmmmnnnn", b"pqrstuvw"],
            vec![&b"abc"[..], b"zzzzqqqq", b"m", b"pqrstuvwxyz"],
        ] {
            let names: Vec<Vec<u8>> = names.into_iter().map(<[u8]>::to_vec).collect();
            assert!(roundtrip(&names).is_some());
        }
    }

    #[test]
    fn roundtrips_common_formats() {
        let raw: usize = illumina(4000, false).iter().map(Vec::len).sum();
        let sorted = roundtrip(&illumina(4000, false)).unwrap();
        let shuffled = roundtrip(&illumina(4000, true)).unwrap();
        assert!(sorted * 8 < raw, "{sorted} vs {raw}");
        assert!(shuffled < raw / 3, "{shuffled} vs {raw}");

        // Ultima-like: zero-padded serial, optional UMI
        let ug: Vec<Vec<u8>> = (0..500)
            .map(|i| format!("025430_2-Z0107-{:010}_TGTCAACATG/1", i * 580 + 3).into_bytes())
            .collect();
        assert!(roundtrip(&ug).is_some());
        // uuids (alnum tokenizer), SRA-stripped, single name
        let uuid: Vec<Vec<u8>> = (0..300u64)
            .map(|i| format!("ae9d5bc3-{:04x}-4d34-b780-{:012x}/1", i * 7, i * 99991).into_bytes())
            .collect();
        assert!(roundtrip(&uuid).is_some());
        let sra: Vec<Vec<u8>> = (1..200)
            .map(|i| format!("SRR14878684.{i} {i}/1").into_bytes())
            .collect();
        assert!(roundtrip(&sra).is_some());
        assert!(roundtrip(&[b"read/1".to_vec()]).is_some());
    }

    #[test]
    fn parse_digits_matches_reference() {
        let mut s = 11;
        let mut h = Vec::new();
        let mut spans = Vec::new();
        for i in 0..20_000 {
            let len = 1 + i % 20;
            let start = h.len();
            for _ in 0..len {
                // mostly digits, sometimes a neighbouring non-digit byte
                let r = lcg(&mut s) % 40;
                h.push(if r < 37 {
                    b'0' + (r % 10) as u8
                } else {
                    [b'/', b':', 0xff][r as usize - 37]
                });
            }
            spans.push((start, h.len()));
        }
        for (s, e) in spans {
            let t = &h[s..e];
            let want = (t.len() <= MAX_DIGITS && t.iter().all(u8::is_ascii_digit))
                .then(|| t.iter().fold(0u64, |a, &d| a * 10 + u64::from(d - b'0')));
            if e - s <= MAX_DIGITS {
                assert_eq!(parse_digits(&h, s, e), want, "{:?}", std::str::from_utf8(t));
            }
        }
    }

    #[test]
    fn write_digits_matches_format() {
        let mut s = 5;
        for i in 0..200_000u64 {
            let x = match i % 4 {
                0 => i,
                1 => lcg(&mut s),
                2 => lcg(&mut s) << 31 | lcg(&mut s),
                _ => u64::MAX - i,
            };
            let d = digits(x);
            assert_eq!(d, x.to_string().len());
            for len in [d, d + 1, d + 7, 17, 25].into_iter().filter(|&l| l >= d) {
                let mut out = vec![b'#'; len + 8];
                write_digits(&mut out[..len], x);
                assert_eq!(&out[..len], format!("{x:0len$}").as_bytes());
                assert!(out[len..].iter().all(|&b| b == b'#'));
            }
        }
    }

    const GOLDEN: &str =
        "0105000652554e3a313a020702000a043096fc00013a020a0302bc0506e3388e635500022f31";

    #[test]
    fn decode_rejects_oversized_claims() {
        let mut dctx = zstd_safe::DCtx::create();
        let mut run = |payload: &[u8], n: usize, max: usize| {
            decode(payload, n, max, &mut dctx, &mut Vec::new(), &mut Vec::new())
        };
        // one str column claiming a 2 GiB (or overflowing) raw string behind an empty frame
        for raw_len in [1 << 31, u64::MAX] {
            let mut body = vec![0u8]; // zlen = 0
            put_varint(&mut body, raw_len);
            let mut payload = vec![1, 1, K_STR]; // stride 1, one column
            put_varint(&mut payload, body.len() as u64);
            payload.extend(&body);
            assert!(run(&payload, 2, 1 << 20).is_err());
        }
        // a const column repeated over many rows would exceed the byte cap
        let payload = [
            1, 1, K_CONST, 8, b'a', b'a', b'a', b'a', b'a', b'a', b'a', b'a',
        ];
        assert!(run(&payload, 1000, 4000).is_err());
        assert!(run(&payload, 1000, 8000).is_ok());
        // more names than bytes
        assert!(run(&payload, 10_000, 4000).is_err());
    }

    /// Pins the byte layout: any change to the format needs a new codec id.
    #[test]
    fn golden_payload() {
        let names: Vec<Vec<u8>> = (0..6u64)
            .map(|i| format!("RUN:1:{}:{}/1", 10 + i * 3, 700 - i * 50).into_bytes())
            .collect();
        let headers = names.concat();
        let lens: Vec<u64> = names.iter().map(|n| n.len() as u64).collect();
        let mut out = Vec::new();
        assert!(encode(&headers, &lens, 1, &mut zstd_safe::CCtx::create(), &mut out).unwrap());
        let hex: String = out.iter().map(|b| format!("{b:02x}")).collect();
        assert_eq!(hex, GOLDEN, "payload layout changed");
    }

    /// Interleaved mates: names equal but for the mate number ("/1" -> "/2").
    fn pairs(n: usize, shuffle: bool) -> Vec<Vec<u8>> {
        let mut out = Vec::new();
        for a in illumina(n, shuffle) {
            let mut b = a.clone();
            *b.last_mut().unwrap() = b'2';
            out.push(a);
            out.push(b);
        }
        out
    }

    #[test]
    fn paired_mates_cost_about_one_mate() {
        let clean = pairs(2000, false);
        let paired = roundtrip_stride(&clean, 2).unwrap();
        let flat = roundtrip_stride(&clean, 1).unwrap();
        let single = roundtrip(&illumina(2000, false)).unwrap();
        assert!(
            paired * 10 < flat * 8,
            "paired {paired} vs interleaved-as-singles {flat}"
        );
        assert!(
            paired < single * 11 / 10,
            "paired {paired} vs one mate {single}"
        );
        // a mate with a different shape falls back instead of mis-coding
        let mut ragged = clean.clone();
        ragged[7].extend_from_slice(b":x");
        assert!(roundtrip_stride(&ragged, 2).is_none());
        // shuffled pairs still round-trip, and so do mates that differ in several places
        assert!(roundtrip_stride(&pairs(500, true), 2).is_some());
        let diff: Vec<Vec<u8>> = (0..300u64)
            .flat_map(|i| {
                [
                    format!("A{i}:{}:{}:1:N:0:ACGT", i * 3, 900 - i).into_bytes(),
                    format!("A{i}:{}:{}:2:N:0:TTGA", i * 3, 910 - i).into_bytes(),
                ]
            })
            .collect();
        assert!(roundtrip_stride(&diff, 2).is_some());
        // odd counts cannot be paired
        assert!(roundtrip_stride(&clean[..3], 2).is_none());
    }

    #[test]
    fn paired_corrupt_payload_is_error_not_panic() {
        let names = pairs(200, false);
        let headers = names.concat();
        let lens: Vec<u64> = names.iter().map(|n| n.len() as u64).collect();
        let mut out = Vec::new();
        assert!(encode(&headers, &lens, 2, &mut zstd_safe::CCtx::create(), &mut out).unwrap());
        let mut dctx = zstd_safe::DCtx::create();
        for i in 0..out.len() {
            for flip in [0x01, 0x55, 0xff] {
                let mut b = out.clone();
                b[i] ^= flip;
                let _ = decode(
                    &b,
                    names.len(),
                    1 << 30,
                    &mut dctx,
                    &mut Vec::new(),
                    &mut Vec::new(),
                );
            }
            let _ = decode(
                &out[..i],
                names.len(),
                1 << 30,
                &mut dctx,
                &mut Vec::new(),
                &mut Vec::new(),
            );
        }
        // a stride the block cannot honour
        assert!(
            decode(
                &out,
                names.len() + 1,
                1 << 30,
                &mut dctx,
                &mut Vec::new(),
                &mut Vec::new()
            )
            .is_err()
        );
    }

    #[test]
    fn packed_columns_roundtrip_and_shrink() {
        let mut st = 3;
        // random UMIs and hex ids: incompressible text, so packing must win over zstd
        let umi: Vec<Vec<u8>> = (0..2000)
            .map(|i| {
                let u: String = (0..10)
                    .map(|_| ["A", "C", "G", "T"][lcg(&mut st) as usize % 4])
                    .collect();
                format!("r{i}_{u}/1").into_bytes()
            })
            .collect();
        let hex: Vec<Vec<u8>> = (0..2000)
            .map(|i| format!("{i}:{:09x}", lcg(&mut st) * 7919 % 0xf_ffff_ffff).into_bytes())
            .collect();
        let odd: Vec<Vec<u8>> = (0..300)
            .map(|i| format!("q{i}:{:05x}", lcg(&mut st) % 0xfffff).into_bytes())
            .collect();
        for names in [&umi, &hex, &odd] {
            roundtrip(names).unwrap();
        }
        let size = roundtrip(&umi).unwrap();
        // 10 bases = 2.5 B per UMI; the counter and constants add a little
        assert!(size < 2000 * 3 + 2000 / 2, "{size}");
        // N or lowercase bases are not packable but still round-trip
        let n: Vec<Vec<u8>> = (0..50)
            .map(|i| format!("r{i}_ACGN{}", i % 7).into_bytes())
            .collect();
        roundtrip(&n).unwrap();
    }

    #[test]
    fn wide_names() {
        // 100 tokens per name (key=value pairs) is fine; more than MAX_COLS falls back
        let wide = |k: usize| -> Vec<Vec<u8>> {
            (0..50)
                .map(|i| {
                    (0..k)
                        .map(|j| format!("k{j}={};", (i * 7 + j) % 50))
                        .collect::<String>()
                        .into_bytes()
                })
                .collect()
        };
        assert!(roundtrip(&wide(30)).is_some()); // ~120 tokens
        assert!(roundtrip(&wide(300)).is_none());
    }

    /// Real names from each sequencer / archive format we've met (`data/headers`, the first
    /// 512 names of public runs): each must tokenize into the expected column count,
    /// round-trip, and beat a minimum compression ratio, single-end and as mate pairs.
    #[test]
    fn real_header_corpus() {
        // (fixture, columns, min raw/encoded ratio: ~80% of the ratio when added)
        let cases = [
            ("sra_numbered", 8, 160.0),
            ("sra_illumina", 25, 20.0),
            ("sra_ont", 15, 2.6),
            ("illumina_novaseq6000", 16, 18.0),
            ("illumina_novaseqx", 18, 22.0),
            ("illumina_comment_r1", 26, 18.0),
            ("ont_promethion", 9, 1.8),
            ("pacbio_revio", 13, 9.0),
            ("ultima_10x", 35, 8.5),
        ];
        let load = |name: &str| -> Vec<Vec<u8>> {
            let p = format!("{}/data/headers/{name}.txt", env!("CARGO_MANIFEST_DIR"));
            std::fs::read(p)
                .unwrap()
                .split(|&b| b == b'\n')
                .filter(|l| !l.is_empty())
                .map(<[u8]>::to_vec)
                .collect()
        };
        for (name, ncols, ratio) in cases {
            let names = load(name);
            let headers = names.concat();
            let lens: Vec<u64> = names.iter().map(|n| n.len() as u64).collect();
            let tk = tokenize(&headers, &lens).unwrap_or_else(|| panic!("{name}: no tokens"));
            let size = roundtrip(&names).unwrap();
            let r = headers.len() as f64 / size as f64;
            eprintln!("{name}: {} cols, {size} B, {r:.1}x", tk.cols.len());
            assert_eq!(tk.cols.len(), ncols, "{name}");
            assert!(r >= ratio, "{name}: {r:.1}x < {ratio}x");
        }
        // mates interleaved (stride 2)
        let (r1, r2) = (load("illumina_comment_r1"), load("illumina_comment_r2"));
        let pairs: Vec<Vec<u8>> = r1.into_iter().zip(r2).flat_map(|(a, b)| [a, b]).collect();
        assert!(roundtrip_stride(&pairs, 2).is_some());
        for name in cases.map(|c| c.0) {
            let names = load(name);
            let pairs: Vec<Vec<u8>> = names.iter().flat_map(|n| [n.clone(), n.clone()]).collect();
            assert!(roundtrip_stride(&pairs, 2).is_some(), "{name} paired");
        }
    }

    #[test]
    fn class_bits_match_scalar() {
        // every byte value at every alignment, through the SIMD path and the buffer end
        let all: Vec<u8> = (0..=255u8).chain(0..=255u8).collect();
        dispatch!(Level::new(), simd => for p in 0..all.len() {
            let len = (all.len() - p).min(64);
            let (d, a) = class_bits(simd, &all, p, len);
            for (i, &b) in all[p..p + len].iter().enumerate() {
                assert_eq!(d >> i & 1 == 1, b.is_ascii_digit(), "{b}");
                assert_eq!(a >> i & 1 == 1, b.is_ascii_alphabetic(), "{b}");
                for x in [b':', b'_', 0xff] {
                    assert_eq!(eq_bits(simd, &all, p, len, x) >> i & 1 == 1, b == x, "{b} {x}");
                }
            }
        });
    }

    #[test]
    fn write_num_matches_format() {
        let mut out = [0u8; 32];
        for x in (0..100_000)
            .chain((0..99_999_999).step_by(9973))
            .chain([99_999_999, 123_456_789])
        {
            for len in digits(x)..=10 {
                write_num(&mut out, 3, len, x);
                assert_eq!(&out[3..3 + len], format!("{x:0len$}").as_bytes());
            }
        }
    }

    #[test]
    fn edge_cases() {
        // varying width, big values, leading zeros (fixed width), mixed signs of delta
        let names: Vec<Vec<u8>> = [0u64, 5, 99, 1_000, 9_999_999_999_999_999_999, 3, 3, 12]
            .iter()
            .map(|v| format!("r{v}x").into_bytes())
            .collect();
        assert!(roundtrip(&names).is_some());
        let names: Vec<Vec<u8>> = [7u64, 0, 12, 12, 900]
            .iter()
            .map(|v| format!("{v:05}").into_bytes())
            .collect();
        assert!(roundtrip(&names).is_some());
        // 20-digit numbers and unpadded leading zeros fall to str columns but still round-trip
        let names: Vec<Vec<u8>> = ["r07", "r100", "r9"]
            .iter()
            .map(|s| s.as_bytes().to_vec())
            .collect();
        assert!(roundtrip(&names).is_some());
        let names: Vec<Vec<u8>> = (0..50)
            .map(|i| format!("a{}", u128::from(u64::MAX) * 10 + i).into_bytes())
            .collect();
        assert!(roundtrip(&names).is_some());
        // all identical, and with empty names mixed in (shape mismatch -> fallback)
        assert!(roundtrip(&vec![b"same:1".to_vec(); 10]).is_some());
        assert!(roundtrip(&[b"a1".to_vec(), Vec::new()]).is_none());
        // different shapes and NUL bytes -> fallback
        assert!(roundtrip(&[b"a1".to_vec(), b"a1:2".to_vec()]).is_none());
        // same field count, field shapes differ (Ultima `0.93` vs `0`) -> delimiter mode;
        // empty fields and a trailing delimiter still round-trip
        assert!(roundtrip(&[b"V1:7:0.93:N".to_vec(), b"V1:8:0:N".to_vec()]).is_some());
        assert!(roundtrip(&[b"a::1.5:".to_vec(), b"a::2:".to_vec()]).is_some());
        // varying fields of consistent shape are split further: `130 2` -> 130, ' ', 2;
        // the shape-varying `1.5` / `2` field stays one column
        let h = b"a:1.5:130 2a:2:131 7";
        let tk = tokenize(h, &[11, 9]).unwrap();
        assert_eq!(tk.cols.len(), 7);
        assert!(roundtrip(&[h[..11].to_vec(), h[11..].to_vec()]).is_some());
        assert!(roundtrip(&[b"a\x001".to_vec(), b"a\x002".to_vec()]).is_none());
    }

    #[test]
    fn random_fuzz_and_corrupt_input() {
        let mut s = 99;
        for _ in 0..200 {
            let n = 1 + lcg(&mut s) as usize % 40;
            let ncol = 1 + lcg(&mut s) as usize % 5;
            let names: Vec<Vec<u8>> = (0..n)
                .map(|_| {
                    (0..ncol)
                        .map(|c| match c % 3 {
                            0 => format!(
                                "{}",
                                lcg(&mut s) % [3, 1000, 1 << 40][lcg(&mut s) as usize % 3]
                            ),
                            // draws (and ignores) a value to keep the generator's sequence
                            1 => {
                                lcg(&mut s);
                                "/".to_string()
                            }
                            _ => ["AC", "GT", "xyz"][lcg(&mut s) as usize % 3].to_string(),
                        })
                        .collect::<String>()
                        .into_bytes()
                })
                .collect();
            roundtrip(&names);
        }
        // truncated / flipped payloads must error, not panic: Illumina (num columns) and
        // bcl-convert style names with index barcodes (str columns)
        let bcl: Vec<Vec<u8>> = (0..300)
            .map(|i| {
                let bc = ["CGCGCACTTA", "CNCGCACTTA", "CGCGCAATTA"][lcg(&mut s) as usize % 3];
                format!(
                    "LH00181:37:22GTKCLT4:1:1101:{}:{} 1:N:0:{bc}+ANAATACAGG",
                    lcg(&mut s) % 40000,
                    1000 + i * 7
                )
                .into_bytes()
            })
            .collect();
        for names in [illumina(300, false), bcl] {
            let headers = names.concat();
            let lens: Vec<u64> = names.iter().map(|n| n.len() as u64).collect();
            let mut out = Vec::new();
            assert!(encode(&headers, &lens, 1, &mut zstd_safe::CCtx::create(), &mut out).unwrap());
            let mut dctx = zstd_safe::DCtx::create();
            for cut in 0..out.len() {
                let _ = decode(
                    &out[..cut],
                    names.len(),
                    1 << 30,
                    &mut dctx,
                    &mut Vec::new(),
                    &mut Vec::new(),
                );
            }
            for i in 0..out.len() {
                for x in [0x01, 0x55, 0x80, 0xff] {
                    let mut b = out.clone();
                    b[i] ^= x;
                    let _ = decode(
                        &b,
                        names.len(),
                        1 << 30,
                        &mut dctx,
                        &mut Vec::new(),
                        &mut Vec::new(),
                    );
                }
            }
        }
    }

    /// Every numeric mode round-trips, and truncated / bit-flipped bodies error, not panic.
    #[test]
    fn num_modes_roundtrip_and_reject_corruption() {
        let mut s = 3;
        let n = 700;
        let mut y = 1000u64;
        let gens: Vec<Vec<u64>> = vec![
            (0..n).map(|_| lcg(&mut s) % 35000).collect(), // random: bitpack
            (0..n)
                .map(|_| {
                    y += lcg(&mut s) % 3 * 16;
                    y
                })
                .collect(), // sorted gaps
            (0..n).map(|i| i * 580 + lcg(&mut s) % 500).collect(), // ug-like serial: rice
            (0..n)
                .map(|_| [5, 900, 31000, 7][lcg(&mut s) as usize % 4])
                .collect(), // dict
            // short and non-decreasing: the only shape cheap enough to price the
            // dictionary with the running-count lookup (longer sorted runs delta-code)
            vec![0, 0, 1 << 40],
            (0..n).map(|_| lcg(&mut s) << 31 | lcg(&mut s)).collect(), // wide
            (0..n)
                .map(|i| if i % 50 == 0 { 1 << 40 } else { i })
                .collect(), // outliers
            (0..n).map(|i| u64::MAX - (i % 3)).collect(),
        ];
        let mut cctx = zstd_safe::CCtx::create();
        let mut dctx = zstd_safe::DCtx::create();
        let mut seen = [false; 8];
        for vals in &gens {
            let body = encode_num(vals, 0, &mut cctx).unwrap();
            seen[usize::from(body[1])] = true;
            assert_eq!(&decode_num(&body, vals.len(), &mut dctx).unwrap().0, vals);
            for cut in 0..body.len() {
                let _ = decode_num(&body[..cut], vals.len(), &mut dctx);
            }
            for i in 0..body.len() {
                for x in [0x01, 0x10, 0x55, 0x80, 0xff] {
                    let mut b = body.clone();
                    b[i] ^= x;
                    let _ = decode_num(&b, vals.len(), &mut dctx);
                }
            }
        }
        assert!(seen[..4].iter().all(|&m| m), "{seen:?}");
    }

    /// Per numeric column: chosen mode, encode / decode ns per value.
    /// `HDR=<names> cargo test --release --lib header_codec_profile -- --ignored --nocapture`
    #[test]
    #[ignore = "profiling: prints per-column sizes"]
    fn header_codec_profile() {
        use std::time::Instant;
        let data = std::fs::read(std::env::var("HDR").unwrap()).unwrap();
        let per: usize = std::env::var("BLK").map_or(4200, |v| v.parse().unwrap());
        let names: Vec<&[u8]> = data
            .split(|&b| b == b'\n')
            .filter(|l| !l.is_empty())
            .collect();
        let mut cctx = zstd_safe::CCtx::create();
        let mut dctx = zstd_safe::DCtx::create();
        // column index -> (mode counts, enc s, dec s, values, bytes)
        let mut st: Vec<([usize; 8], f64, f64, usize, usize)> =
            vec![([0; 8], 0.0, 0.0, 0, 0); MAX_COLS];
        for c in names.chunks(per) {
            let h = c.concat();
            let l: Vec<u64> = c.iter().map(|n| n.len() as u64).collect();
            let tk = tokenize(&h, &l).unwrap();
            for (ci, col) in tk.cols.iter().enumerate() {
                let TokCol::Data(rs) = col else {
                    continue;
                };
                let Some((vals, w)) = parse_num(&h, rs) else {
                    continue;
                };
                let t = Instant::now();
                let e = encode_num(&vals, w, &mut cctx).unwrap();
                let te = t.elapsed().as_secs_f64();
                let t = Instant::now();
                let (d, _) = decode_num(&e, vals.len(), &mut dctx).unwrap();
                let td = t.elapsed().as_secs_f64();
                assert_eq!(d, vals);
                let s = &mut st[ci];
                s.0[usize::from(e[1])] += 1;
                s.1 += te;
                s.2 += td;
                s.3 += vals.len();
                s.4 += e.len();
            }
        }
        for (ci, s) in st.iter().enumerate().filter(|s| s.1.3 > 0) {
            println!(
                "col {ci:2} modes(bp,dl,rice,dict) {:?} enc {:.1} dec {:.1} ns/val {:.3} B/val",
                &s.0[..4],
                s.1 / s.3 as f64 * 1e9,
                s.2 / s.3 as f64 * 1e9,
                s.4 as f64 / s.3 as f64
            );
        }
    }

    /// `cargo test --release --lib header_codec_bench -- --ignored --nocapture`
    /// HDR=<names file, one per line> BLK=<names per block>
    #[test]
    #[ignore = "benchmark: run with --release --nocapture"]
    fn header_codec_bench() {
        use std::time::Instant;
        let data = std::fs::read(std::env::var("HDR").unwrap()).unwrap();
        let per: usize = std::env::var("BLK").map_or(4200, |v| v.parse().unwrap());
        let mut names: Vec<&[u8]> = data
            .split(|&b| b == b'\n')
            .filter(|l| !l.is_empty())
            .collect();
        if std::env::var("SHUF").is_ok() {
            // shuffle within each block: order-free modes only
            let mut s = 1;
            for c in names.chunks_mut(per) {
                for i in (1..c.len()).rev() {
                    c.swap(i, lcg(&mut s) as usize % (i + 1));
                }
            }
        }
        let blocks: Vec<(Vec<u8>, Vec<u64>)> = names
            .chunks(per)
            .map(|c| (c.concat(), c.iter().map(|n| n.len() as u64).collect()))
            .collect();
        let raw: usize = blocks.iter().map(|b| b.0.len()).sum();
        let mut cctx = zstd_safe::CCtx::create();
        let mut dctx = zstd_safe::DCtx::create();
        let (mut te, mut td, mut tz, mut tzd) = (0.0, 0.0, 0.0, 0.0);
        let (mut size, mut hash) = (0, 0);
        for _ in 0..3 {
            let t = Instant::now();
            let mut encs = Vec::new();
            for (h, l) in &blocks {
                let mut out = Vec::new();
                assert!(encode(h, l, 1, &mut cctx, &mut out).unwrap());
                encs.push(out);
            }
            te += t.elapsed().as_secs_f64();
            size = encs.iter().map(Vec::len).sum();
            hash = encs.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, e| {
                e.iter()
                    .fold(h, |h, &b| (h ^ u64::from(b)).wrapping_mul(0x100_0000_01b3))
            });
            // output buffers are reused across blocks, as `ColumnarBlock` does
            let (mut oh, mut ol) = (Vec::new(), Vec::new());
            let t = Instant::now();
            for ((h, l), e) in blocks.iter().zip(&encs) {
                oh.clear();
                ol.clear();
                decode(e, l.len(), 1 << 30, &mut dctx, &mut oh, &mut ol).unwrap();
                assert_eq!(&oh, h);
            }
            td += t.elapsed().as_secs_f64();
            // zstd reference: headers + length column
            let t = Instant::now();
            let mut zs = Vec::new();
            for (h, l) in &blocks {
                let mut a = Vec::new();
                let mut b = Vec::new();
                sized_compress(&mut a, h, &mut cctx).unwrap();
                sized_compress(&mut b, bytemuck::cast_slice(l), &mut cctx).unwrap();
                zs.push((a, b));
            }
            tz += t.elapsed().as_secs_f64();
            let t = Instant::now();
            for ((h, l), (a, b)) in blocks.iter().zip(&zs) {
                oh.clear();
                oh.resize(h.len(), 0);
                ol.clear();
                ol.resize(l.len(), 0);
                dctx.decompress(&mut oh, a).unwrap();
                dctx.decompress(bytemuck::cast_slice_mut::<u64, u8>(&mut ol), b)
                    .unwrap();
            }
            tzd += t.elapsed().as_secs_f64();
        }
        let n = names.len() as f64 * 3.0;
        let t = Instant::now();
        for _ in 0..3 {
            for (h, l) in &blocks {
                std::hint::black_box(tokenize(h, l));
            }
        }
        println!(
            "  tokenize only {:.0} ns/read",
            t.elapsed().as_secs_f64() / n * 1e9
        );
        println!(
            "tok enc {:.0} ns/read dec {:.0} ns/read | zstd enc {:.0} dec {:.0} | {:.3} B/read, raw {:.1} B/read | {hash:016x}",
            te / n * 1e9,
            td / n * 1e9,
            tz / n * 1e9,
            tzd / n * 1e9,
            size as f64 / names.len() as f64,
            raw as f64 / names.len() as f64
        );
    }
}
