use crate::{BitSize, Result, error::WriteError};

/// One segment of a [`SequencingRecord`]: a sequence with optional quality scores and
/// header.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SequencingSegment<'a> {
    pub seq: &'a [u8],
    pub qual: Option<&'a [u8]>,
    pub header: Option<&'a [u8]>,
}

impl<'a> SequencingSegment<'a> {
    /// A segment with a sequence and no qualities or header.
    #[inline]
    #[must_use]
    pub const fn new(seq: &'a [u8]) -> Self {
        Self {
            seq,
            qual: None,
            header: None,
        }
    }

    /// Sets the quality scores.
    #[inline]
    #[must_use]
    pub const fn qual(mut self, qual: &'a [u8]) -> Self {
        self.qual = Some(qual);
        self
    }

    /// Sets the header.
    #[inline]
    #[must_use]
    pub const fn header(mut self, header: &'a [u8]) -> Self {
        self.header = Some(header);
        self
    }
}

/// A zero-copy (borrowed) record used to write sequences to any BINSEQ format: a flag and
/// one or more segments.
///
/// The writer checks the record against its configuration when it is pushed: the record
/// needs at least as many segments as the writer writes (extra ones are ignored), a header
/// and qualities on each of them if the writer stores those, qualities as long as their
/// sequence, and a flag if the writer stores flags.
///
/// # Example
///
/// ```
/// use binseq::{SequencingRecord, SequencingSegment};
///
/// let segments = [
///     SequencingSegment::new(b"ACGTACGT").qual(b"IIIIFFFF").header(b"seq_001"),
///     SequencingSegment::new(b"TGCATGCA").qual(b"FFFFHHHH").header(b"seq_001"),
/// ];
/// let record = SequencingRecord::new(&segments, Some(42));
/// assert_eq!(record.num_segments(), 2);
/// ```
#[derive(Clone, Copy, Debug, Default)]
pub struct SequencingRecord<'a> {
    pub segments: &'a [SequencingSegment<'a>],
    pub flag: Option<u64>,
}

impl<'a> SequencingRecord<'a> {
    #[inline]
    #[must_use]
    pub const fn new(segments: &'a [SequencingSegment<'a>], flag: Option<u64>) -> Self {
        Self { segments, flag }
    }

    #[inline]
    #[must_use]
    pub fn num_segments(&self) -> usize {
        self.segments.len()
    }

    #[inline]
    #[must_use]
    pub fn has_flags(&self) -> bool {
        self.flag.is_some()
    }

    /// True if any segment has a header.
    #[inline]
    #[must_use]
    pub fn has_headers(&self) -> bool {
        self.segments.iter().any(|s| s.header.is_some())
    }

    /// True if any segment has quality scores.
    #[inline]
    #[must_use]
    pub fn has_qualities(&self) -> bool {
        self.segments.iter().any(|s| s.qual.is_some())
    }

    /// Checks the record against a writer that writes `num_segments` segments and the given
    /// optional attributes. Extra segments and attributes are allowed (and ignored).
    pub(crate) fn validate(
        &self,
        num_segments: usize,
        flags: bool,
        headers: bool,
        qualities: bool,
    ) -> Result<()> {
        if self.segments.len() < num_segments {
            return Err(WriteError::SegmentCount {
                expected: num_segments,
                found: self.segments.len(),
            }
            .into());
        }
        let mismatch = |attribute| WriteError::ConfigurationMismatch {
            attribute,
            expected: true,
            actual: false,
        };
        if flags && self.flag.is_none() {
            return Err(mismatch("flag").into());
        }
        for (i, segment) in self.segments[..num_segments].iter().enumerate() {
            if headers && segment.header.is_none() {
                return Err(mismatch("header").into());
            }
            if qualities {
                let Some(qual) = segment.qual else {
                    return Err(mismatch("qualities").into());
                };
                if qual.len() != segment.seq.len() {
                    return Err(WriteError::QualityLength {
                        segment: i,
                        seq: segment.seq.len(),
                        qual: qual.len(),
                    }
                    .into());
                }
            }
        }
        Ok(())
    }

    /// The first `num_segments` segments (callers validate first).
    pub(crate) fn written(&self, num_segments: usize) -> &'a [SequencingSegment<'a>] {
        &self.segments[..num_segments]
    }

    /// Returns the encoded size of this record for CBQ, given the writer configuration.
    ///
    /// Extra data the writer won't use is not counted.
    #[inline]
    #[must_use]
    pub fn configured_size_cbq(
        &self,
        num_segments: usize,
        has_flags: bool,
        has_headers: bool,
        has_qualities: bool,
    ) -> usize {
        // CBQ uses 2-bit encoding: 32 nucleotides per u64 word
        const NUCS_PER_WORD: usize = 32;

        let mut size = if has_flags { 8 } else { 0 };
        for segment in self.segments.iter().take(num_segments) {
            size += segment.seq.len().div_ceil(NUCS_PER_WORD) * 8;
            if has_headers {
                size += segment.header.map_or(0, <[u8]>::len);
            }
            if has_qualities {
                size += segment.qual.map_or(0, <[u8]>::len);
            }
        }
        size
    }

    /// Returns the encoded size of this record for VBQ (row-based, length-prefixed),
    /// given the writer configuration.
    ///
    /// Extra data the writer won't use is not counted.
    /// See [`vbq`](crate::vbq) for the record layout.
    #[inline]
    #[must_use]
    pub fn configured_size_vbq(
        &self,
        is_paired: bool,
        has_flags: bool,
        has_headers: bool,
        has_qualities: bool,
        bitsize: BitSize,
    ) -> usize {
        // VBQ packs sequences into u64 words of 32 (2-bit) or 16 (4-bit) nucleotides
        let nucs_per_word = if matches!(bitsize, BitSize::Two) {
            32
        } else {
            16
        };

        // Length prefixes: s_len and x_len (always present), and the flag
        let mut size = 16 + if has_flags { 8 } else { 0 };
        for segment in self.segments.iter().take(1 + usize::from(is_paired)) {
            size += segment.seq.len().div_ceil(nucs_per_word) * 8;
            if has_qualities {
                size += segment.qual.map_or(0, <[u8]>::len);
            }
            if has_headers && let Some(h) = segment.header {
                size += 8 + h.len(); // length prefix + header bytes
            }
        }
        size
    }

    // Two-segment accessors for the deprecated BQ and VBQ writers.
    pub(crate) fn s_seq(&self) -> &'a [u8] {
        self.segments.first().map_or(&[], |s| s.seq)
    }
    pub(crate) fn x_seq(&self) -> Option<&'a [u8]> {
        self.segments.get(1).map(|s| s.seq)
    }
    pub(crate) fn s_qual(&self) -> Option<&'a [u8]> {
        self.segments.first().and_then(|s| s.qual)
    }
    pub(crate) fn x_qual(&self) -> Option<&'a [u8]> {
        self.segments.get(1).and_then(|s| s.qual)
    }
    pub(crate) fn s_header(&self) -> Option<&'a [u8]> {
        self.segments.first().and_then(|s| s.header)
    }
    pub(crate) fn x_header(&self) -> Option<&'a [u8]> {
        self.segments.get(1).and_then(|s| s.header)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Error;

    fn seg<'a>(seq: &'a [u8], qual: Option<&'a [u8]>) -> SequencingSegment<'a> {
        SequencingSegment {
            seq,
            qual,
            header: Some(b"h"),
        }
    }

    #[test]
    fn test_validate() {
        let segs = [seg(b"ACGT", Some(b"IIII")), seg(b"TT", Some(b"FF"))];
        let record = SequencingRecord::new(&segs, None);
        assert!(record.validate(2, false, true, true).is_ok());
        // extra segments are ignored
        assert!(record.validate(1, false, true, true).is_ok());
        assert!(matches!(
            record.validate(3, false, false, false),
            Err(Error::WriteError(WriteError::SegmentCount {
                expected: 3,
                found: 2
            }))
        ));
        assert!(record.validate(1, true, false, false).is_err());

        let segs = [seg(b"ACGT", Some(b"III"))];
        let record = SequencingRecord::new(&segs, None);
        assert!(matches!(
            record.validate(1, false, false, true),
            Err(Error::WriteError(WriteError::QualityLength {
                segment: 0,
                seq: 4,
                qual: 3
            }))
        ));
        // qualities the writer does not store are not checked
        assert!(record.validate(1, false, false, false).is_ok());

        let segs = [seg(b"ACGT", None)];
        let record = SequencingRecord::new(&segs, None);
        assert!(record.validate(1, false, false, true).is_err());
        assert!(!record.has_qualities() && record.has_headers());
    }

    #[test]
    fn test_configured_size_cbq() {
        let segs = [seg(b"ACGT", Some(b"IIII")), seg(&[b'A'; 33], None)];
        let record = SequencingRecord::new(&segs, Some(1));
        assert_eq!(record.configured_size_cbq(1, false, false, false), 8);
        assert_eq!(
            record.configured_size_cbq(2, true, true, true),
            8 + 8 + 16 + 2 + 4
        );
    }
}
