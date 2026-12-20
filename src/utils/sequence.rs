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
}
