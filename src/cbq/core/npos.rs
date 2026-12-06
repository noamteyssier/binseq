//! Decoding of the `NPos` column: the positions of `N`s in a block, written as a serialized
//! `sucds::mii_sequences::EliasFano`.
//!
//! The column is untrusted input (its checksum is no defense against a crafted file), and
//! sucds' `deserialize_from` sizes buffers from unchecked length prefixes and its iterator
//! panics on inconsistent fields. So the reader parses the layout itself, bounds every
//! length by the bytes present, validates the Elias-Fano fields against each other and
//! decodes the positions directly. The serialized rank/select indexes are skipped, never
//! trusted: decoding only needs the raw high and low bits.
//!
//! ponytail: layout tied to sucds 0.9.1 (identical to 0.8.3 on 64-bit targets, which wrote
//! binseq 0.9 files); `tests::golden_layout` fails if sucds' serialization changes.
//!
//! ```text
//! EliasFano  = high_bits: DArray | low_bits: BitVector | low_len: usize | universe: u64
//! DArray     = bv: BitVector | s1: DArrayIndex | s0: Option<DArrayIndex> | r9: Option<Rank9SelIndex>
//! BitVector  = words: Vec<u64> | len: usize
//! DArrayIndex = Vec<isize> | Vec<u16> | Vec<usize> | num_positions: usize | over_one: bool
//! Rank9SelIndex = len: usize | Vec<usize> | Option<Vec<usize>> | Option<Vec<usize>>
//! Vec<T>     = len: u64 | len × T        Option<T> = bool u8 | T if nonzero
//! ```
//! (all integers little-endian, `usize` as 8 bytes)

use crate::{Result, error::CbqError};

fn bad(msg: &'static str) -> crate::Error {
    CbqError::MalformedBlock(msg).into()
}

/// A bounds-checked reader over the serialized bytes.
struct Cur<'a>(&'a [u8]);

impl<'a> Cur<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if n > self.0.len() {
            return Err(bad("truncated N positions"));
        }
        let (head, rest) = self.0.split_at(n);
        self.0 = rest;
        Ok(head)
    }
    fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn usize(&mut self) -> Result<usize> {
        usize::try_from(self.u64()?).map_err(|_| bad("N positions length overflow"))
    }
    fn option(&mut self) -> Result<bool> {
        Ok(self.u8()? != 0)
    }
    /// A `Vec<T>` of `elem`-byte items, bounded by the bytes remaining.
    fn vec(&mut self, elem: usize) -> Result<&'a [u8]> {
        let len = self.usize()?;
        let n = len
            .checked_mul(elem)
            .ok_or(bad("N positions length overflow"))?;
        self.take(n)
    }
    /// A `BitVector` as (words, bit length), its words exactly covering its length.
    fn bit_vector(&mut self) -> Result<(&'a [u8], usize)> {
        let words = self.vec(8)?;
        let len = self.usize()?;
        if words.len() / 8 != len.div_ceil(64) {
            return Err(bad("N positions bit vector length mismatch"));
        }
        Ok((words, len))
    }
    fn skip_darray_index(&mut self) -> Result<()> {
        self.vec(8)?; // block_inventory
        self.vec(2)?; // subblock_inventory
        self.vec(8)?; // overflow_positions
        self.take(8 + 1)?; // num_positions, over_one
        Ok(())
    }
    fn skip_rank9sel_index(&mut self) -> Result<()> {
        self.take(8)?; // len
        self.vec(8)?; // block_rank_pairs
        for _ in 0..2 {
            // select1_hints, select0_hints
            if self.option()? {
                self.vec(8)?;
            }
        }
        Ok(())
    }
}

/// Bit `i` of little-endian `u64` words (`i` within the words).
fn bit(words: &[u8], i: usize) -> bool {
    words[i / 8] >> (i % 8) & 1 == 1
}

/// Decodes serialized Elias-Fano `bytes` into strictly increasing positions below
/// `nuclen`, appending them to `out`. Rejects anything the sucds builder would not write.
pub(crate) fn decode(bytes: &[u8], nuclen: u64, out: &mut Vec<u64>) -> Result<()> {
    let mut cur = Cur(bytes);
    let (high, high_len) = cur.bit_vector()?;
    cur.skip_darray_index()?; // s1
    if cur.option()? {
        cur.skip_darray_index()?; // s0
    }
    if cur.option()? {
        cur.skip_rank9sel_index()?; // r9
    }
    let (low, low_len_bits) = cur.bit_vector()?;
    let low_len = cur.usize()?;
    let universe = cur.u64()?;
    if !cur.0.is_empty() {
        return Err(bad("trailing bytes after N positions"));
    }

    // Each position indexes the block's sequence, so universe (the exclusive bound on the
    // positions, the block's nucleotide count when written) cannot exceed it; that also
    // bounds everything below by the block size.
    if universe > nuclen {
        return Err(bad("N positions universe exceeds the block"));
    }
    let n = (0..high_len).filter(|&i| bit(high, i)).count();
    // positions are distinct, so at most `universe` of them; the builder needs at least one
    if n == 0 || n as u64 > universe {
        return Err(bad("invalid N positions count"));
    }
    // the builder's parameters for `n` values below `universe` (`EliasFanoBuilder::new`)
    let expected_low_len = (universe / n as u64).checked_ilog2().unwrap_or(0) as usize;
    if low_len != expected_low_len
        || high_len != n + 2 + (universe >> low_len) as usize
        || low_len_bits != n * low_len
    {
        return Err(bad("inconsistent N positions encoding"));
    }

    // value k = (high part: position of the k-th set high bit minus k) << low_len | low bits
    out.reserve(n);
    let mut prev: Option<u64> = None;
    for (k, i) in (0..high_len).filter(|&i| bit(high, i)).enumerate() {
        let low_bits = (0..low_len).fold(0u64, |acc, j| {
            acc | u64::from(bit(low, k * low_len + j)) << j
        });
        let value = ((i - k) as u64) << low_len | low_bits;
        if value >= universe || prev.is_some_and(|p| p >= value) {
            return Err(bad("N positions out of order or out of range"));
        }
        out.push(value);
        prev = Some(value);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use sucds::{
        Serializable,
        mii_sequences::{EliasFano, EliasFanoBuilder},
    };

    use super::*;

    fn serialize(universe: u64, vals: &[u64]) -> Vec<u8> {
        let mut b = EliasFanoBuilder::new(universe, vals.len()).unwrap();
        b.extend(vals.iter().copied()).unwrap();
        let mut bytes = Vec::new();
        b.build().serialize_into(&mut bytes).unwrap();
        bytes
    }

    fn decoded(bytes: &[u8], nuclen: u64) -> Result<Vec<u64>> {
        let mut out = Vec::new();
        decode(bytes, nuclen, &mut out).map(|()| out)
    }

    /// The exact bytes sucds 0.9.1 writes: a change here means the layout `decode` parses
    /// changed, and old files must keep decoding.
    #[test]
    fn golden_layout() {
        let bytes = serialize(10, &[1, 4, 9]);
        let golden: &[u8] = &[
            1, 0, 0, 0, 0, 0, 0, 0, 0x49, 0, 0, 0, 0, 0, 0, 0, // high bv words: bits 0, 3, 6
            10, 0, 0, 0, 0, 0, 0, 0, // high bv len
            1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, // s1 block_inventory
            1, 0, 0, 0, 0, 0, 0, 0, 0, 0, // s1 subblock_inventory
            0, 0, 0, 0, 0, 0, 0, 0, // s1 overflow_positions
            3, 0, 0, 0, 0, 0, 0, 0, 1, // s1 num_positions, over_one
            0, 0, // s0, r9: none
            1, 0, 0, 0, 0, 0, 0, 0, 0x05, 0, 0, 0, 0, 0, 0, 0, // low bv words: lows 1, 0, 1
            3, 0, 0, 0, 0, 0, 0, 0, // low bv len
            1, 0, 0, 0, 0, 0, 0, 0, // low_len
            10, 0, 0, 0, 0, 0, 0, 0, // universe
        ];
        assert_eq!(bytes, golden);
        assert_eq!(decoded(&bytes, 10).unwrap(), [1, 4, 9]);
        let ef = EliasFano::deserialize_from(golden).unwrap();
        assert_eq!(ef.iter(0).collect::<Vec<_>>(), [1, 4, 9]);
    }

    /// `serialize` builds exactly as `ColumnarBlock::fill_npos` does: universe = the block's
    /// nucleotide count, `n` = the number of (distinct, sorted) N positions.
    fn assert_round_trip(universe: u64, vals: &[u64]) {
        let bytes = serialize(universe, vals);
        let out = decoded(&bytes, universe);
        assert_eq!(
            out.ok().as_deref(),
            Some(vals),
            "universe {universe} n {}",
            vals.len()
        );
    }

    /// The strict invariants must accept everything the sucds builder writes: exhaustively
    /// for small blocks (first n, last n, evenly spaced positions)...
    #[test]
    fn round_trips_builder_output_exhaustive() {
        // split across threads to stay fast in debug builds
        std::thread::scope(|s| {
            for lane in 0..8u64 {
                s.spawn(move || {
                    for universe in (1..=300u64).filter(|u| u % 8 == lane) {
                        for n in 1..=universe {
                            assert_round_trip(universe, &(0..n).collect::<Vec<_>>());
                            let last: Vec<u64> = (universe - n..universe).collect();
                            assert_round_trip(universe, &last);
                            let spaced: Vec<u64> = (0..n).map(|i| i * universe / n).collect();
                            assert_round_trip(universe, &spaced);
                        }
                    }
                });
            }
        });
    }

    /// ...and on seeded random cases up to ~1e6, with the edge shapes forced in.
    #[test]
    fn round_trips_builder_output_random() {
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move || {
            // xorshift64*
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_f491_4f6c_dd1d)
        };
        for case in 0..3000u64 {
            let universe = match case % 4 {
                0 => 1 << (1 + next() % 20),
                1 => (1 << (1 + next() % 20)) - 1,
                2 => (1 << (1 + next() % 19)) + 1,
                _ => 1 + next() % 1_000_000,
            };
            let n = match case % 5 {
                0 => 1,
                1 => universe.min(4096), // universe = n when small
                _ => 1 + next() % universe.min(2000),
            };
            // n distinct sorted positions: a random subset via sorted sampling
            let mut vals: Vec<u64> = (0..n).map(|_| next() % universe).collect();
            vals.sort_unstable();
            vals.dedup();
            if case % 5 == 1 && universe <= 4096 {
                vals = (0..universe).collect();
            }
            assert_round_trip(universe, &vals);
        }
    }

    #[test]
    fn rejects_universe_beyond_block() {
        let bytes = serialize(1000, &[3, 7]);
        assert!(decoded(&bytes, 999).is_err());
    }

    #[test]
    fn rejects_truncation_and_trailing_bytes() {
        let bytes = serialize(1000, &[3, 7, 999]);
        for len in 0..bytes.len() {
            assert!(decoded(&bytes[..len], 1000).is_err(), "len {len}");
        }
        let mut long = bytes.clone();
        long.push(0);
        assert!(decoded(&long, 1000).is_err());
    }

    /// Every single-byte corruption errors or decodes in range; none panics.
    #[test]
    fn corruptions_never_panic() {
        let bytes = serialize(1000, &[3, 7, 999]);
        for i in 0..bytes.len() {
            for v in [0, 1, 0x40, 0x7f, 0xff] {
                let mut b = bytes.clone();
                b[i] = v;
                if let Ok(out) = decoded(&b, 1000) {
                    assert!(out.iter().all(|&p| p < 1000));
                }
            }
        }
    }

    /// Minimized fuzz crashes (`NPos` column bytes) that panicked or exhausted memory in
    /// sucds' `deserialize_from` / `iter`.
    #[test]
    fn fuzz_regressions() {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/npos");
        for (name, nuclen) in [
            ("low-len-nuclen1671.bin", 1671),
            ("iter-low-word-nuclen1806.bin", 1806),
            ("iter-high-unwrap-nuclen1806.bin", 1806),
            ("capacity-overflow-nuclen1806.bin", 1806),
            ("huge-alloc-nuclen1806.bin", 1806),
        ] {
            let bytes = std::fs::read(format!("{dir}/{name}")).unwrap();
            assert!(decoded(&bytes, nuclen).is_err(), "{name}");
        }
    }
}
