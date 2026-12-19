//! Helpers for decoded (ASCII) nucleotide sequences

/// Byte-wise complement table: IUPAC pairs swap, case is preserved, and every
/// other byte (including `N`, `S`, `W` and non-nucleotides) maps to itself.
#[allow(clippy::cast_possible_truncation)]
const COMPLEMENT: [u8; 256] = {
    let mut table = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = i as u8;
        i += 1;
    }
    let pairs = [
        (b'A', b'T'),
        (b'C', b'G'),
        (b'R', b'Y'),
        (b'K', b'M'),
        (b'B', b'V'),
        (b'D', b'H'),
    ];
    let mut j = 0;
    while j < pairs.len() {
        let (a, b) = pairs[j];
        table[a as usize] = b;
        table[b as usize] = a;
        table[a.to_ascii_lowercase() as usize] = b.to_ascii_lowercase();
        table[b.to_ascii_lowercase() as usize] = a.to_ascii_lowercase();
        j += 1;
    }
    table
};

/// Complement one IUPAC nucleotide, preserving case.
///
/// `N`, `S`, `W` and any byte that is not a nucleotide are returned unchanged.
/// `U` is not treated as RNA and is also returned unchanged.
///
/// ```
/// use binseq::utils::complement;
/// assert_eq!(complement(b'A'), b'T');
/// assert_eq!(complement(b'r'), b'y');
/// assert_eq!(complement(b'N'), b'N');
/// ```
#[must_use]
#[inline]
pub fn complement(base: u8) -> u8 {
    COMPLEMENT[base as usize]
}

/// Reverse complement a decoded sequence in place.
///
/// Uses [`complement`] for each base, so case is preserved and `N` stays `N`.
///
/// ```
/// use binseq::utils::reverse_complement;
/// let mut seq = b"ACGTNacgtRY".to_vec();
/// reverse_complement(&mut seq);
/// assert_eq!(seq, b"RYacgtNACGT");
/// ```
pub fn reverse_complement(seq: &mut [u8]) {
    seq.reverse();
    for base in seq {
        *base = complement(*base);
    }
}

/// Column order of [`BaseComposition::counts`].
pub const BASES: [u8; 5] = *b"ACGTN";

/// Byte to [`BASES`] index: A/C/G/T in either case, everything else N.
#[allow(clippy::cast_possible_truncation)]
const BASE_INDEX: [u8; 256] = {
    let mut table = [4u8; 256];
    let mut i = 0;
    while i < 4 {
        table[BASES[i] as usize] = i as u8;
        table[BASES[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    table
};

/// Per-position counts of A, C, G, T and N in decoded sequences.
///
/// Bases are case-insensitive. Ambiguity codes and any other byte count as N.
/// Positions grow to the longest sequence seen, so shorter sequences add
/// nothing past their end.
///
/// ```
/// use binseq::utils::BaseComposition;
/// let mut comp = BaseComposition::default();
/// comp.push(b"ACN");
/// comp.push(b"aR");
/// assert_eq!(comp.counts(), &[[2, 0, 0, 0, 0], [0, 1, 0, 0, 1], [0, 0, 0, 0, 1]]);
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct BaseComposition {
    counts: Vec<[usize; 5]>,
}

impl BaseComposition {
    /// Count the bases of one sequence by position.
    pub fn push(&mut self, seq: &[u8]) {
        if self.counts.len() < seq.len() {
            self.counts.resize(seq.len(), [0; 5]);
        }
        for (&base, counts) in seq.iter().zip(&mut self.counts) {
            counts[BASE_INDEX[base as usize] as usize] += 1;
        }
    }

    /// Add the counts of another composition, for example from another thread.
    pub fn merge(&mut self, other: &Self) {
        if self.counts.len() < other.counts.len() {
            self.counts.resize(other.counts.len(), [0; 5]);
        }
        for (dst, src) in self.counts.iter_mut().zip(&other.counts) {
            for (d, s) in dst.iter_mut().zip(src) {
                *d += s;
            }
        }
    }

    /// Counts per position, with columns in [`BASES`] order.
    #[must_use]
    pub fn counts(&self) -> &[[usize; 5]] {
        &self.counts
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairs_and_case() {
        let mut seq = b"ACGTRYKMBVDHSWN acgtrykmbvdhswn".to_vec();
        for b in &mut seq {
            *b = complement(*b);
        }
        assert_eq!(seq, b"TGCAYRMKVBHDSWN tgcayrmkvbhdswn");
    }

    #[test]
    fn complement_is_an_involution() {
        for b in 0..=u8::MAX {
            assert_eq!(complement(complement(b)), b, "byte {b}");
        }
    }

    #[test]
    fn reverse_complement_lengths() {
        for (input, expected) in [
            (&b""[..], &b""[..]),
            (b"A", b"T"),
            (b"AC", b"GT"),
            (b"ACG", b"CGT"),
            (b"ANNGT", b"ACNNT"),
        ] {
            let mut seq = input.to_vec();
            reverse_complement(&mut seq);
            assert_eq!(seq, expected);
            reverse_complement(&mut seq);
            assert_eq!(seq, input);
        }
    }

    #[test]
    fn composition_push_and_merge() {
        let mut left = BaseComposition::default();
        left.push(b"");
        assert!(left.counts().is_empty());
        left.push(b"AcGt");
        left.push(b"N-");
        let mut right = BaseComposition::default();
        right.push(b"TTTTTT");
        left.merge(&right);
        assert_eq!(
            left.counts(),
            &[
                [1, 0, 0, 1, 1],
                [0, 1, 0, 1, 1],
                [0, 0, 1, 1, 0],
                [0, 0, 0, 2, 0],
                [0, 0, 0, 1, 0],
                [0, 0, 0, 1, 0],
            ]
        );
        // Merging into an empty composition copies the counts.
        let mut empty = BaseComposition::default();
        empty.merge(&left);
        assert_eq!(empty, left);
    }
}
