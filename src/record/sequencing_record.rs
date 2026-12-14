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

    /// Sets the quality scores from an `Option` (as parsers return them).
    #[inline]
    #[must_use]
    pub const fn opt_qual(mut self, qual: Option<&'a [u8]>) -> Self {
        self.qual = qual;
        self
    }

    /// Sets the header from an `Option`.
    #[inline]
    #[must_use]
    pub const fn opt_header(mut self, header: Option<&'a [u8]>) -> Self {
        self.header = header;
        self
    }
}

/// Most segments a record built with [`SequencingRecord::segment`] can hold. Use
/// [`SequencingRecord::from_segments`] for more.
pub const MAX_INLINE_SEGMENTS: usize = 8;

/// A zero-copy record used to write sequences to any BINSEQ format: a flag and one or more
/// segments, each borrowing its sequence, qualities and header.
///
/// Build it with [`segment`](Self::segment) (up to [`MAX_INLINE_SEGMENTS`] segments, stored
/// in the record), or from a slice of any length with [`from_segments`](Self::from_segments).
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
/// let record = SequencingRecord::new()
///     .segment(SequencingSegment::new(b"ACGTACGT").qual(b"IIIIFFFF").header(b"seq_001"))
///     .segment(SequencingSegment::new(b"TGCATGCA").qual(b"FFFFHHHH").header(b"seq_001"))
///     .flag(42);
/// assert_eq!(record.num_segments(), 2);
/// ```
#[derive(Clone, Copy, Debug, Default)]
pub struct SequencingRecord<'a> {
    segments: Segments<'a>,
    pub flag: Option<u64>,
    /// Tags as SAM/BAM aux bytes (see [`Tags`](crate::Tags)); empty for none. CBQ only.
    pub tags: &'a [u8],
}

// ponytail: the inline array makes every record ~400 bytes even for one segment; it avoids
// a borrow or an allocation per record. Shrink MAX_INLINE_SEGMENTS if push copies show up.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Copy, Debug)]
enum Segments<'a> {
    /// `len` counts every segment added, so it exceeds the capacity on overflow (an error
    /// when the record is pushed).
    Inline {
        segments: [SequencingSegment<'a>; MAX_INLINE_SEGMENTS],
        len: usize,
    },
    Borrowed(&'a [SequencingSegment<'a>]),
}

impl Default for Segments<'_> {
    fn default() -> Self {
        Self::Inline {
            segments: [SequencingSegment::default(); MAX_INLINE_SEGMENTS],
            len: 0,
        }
    }
}

impl<'a> SequencingRecord<'a> {
    /// An empty record: add segments with [`segment`](Self::segment).
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// A record over a slice of segments (any number of them).
    #[inline]
    #[must_use]
    pub const fn from_segments(segments: &'a [SequencingSegment<'a>], flag: Option<u64>) -> Self {
        Self {
            segments: Segments::Borrowed(segments),
            flag,
            tags: &[],
        }
    }

    /// Adds a segment. A record holds up to [`MAX_INLINE_SEGMENTS`]; pushing one with more
    /// is an error.
    #[inline]
    #[must_use]
    pub fn segment(mut self, segment: SequencingSegment<'a>) -> Self {
        if let Segments::Borrowed(borrowed) = self.segments {
            let mut segments = [SequencingSegment::default(); MAX_INLINE_SEGMENTS];
            let n = borrowed.len().min(MAX_INLINE_SEGMENTS);
            segments[..n].copy_from_slice(&borrowed[..n]);
            self.segments = Segments::Inline {
                segments,
                len: borrowed.len(),
            };
        }
        if let Segments::Inline { segments, len } = &mut self.segments {
            if let Some(slot) = segments.get_mut(*len) {
                *slot = segment;
            }
            *len += 1;
        }
        self
    }

    /// Sets the flag.
    #[inline]
    #[must_use]
    pub fn flag(mut self, flag: u64) -> Self {
        self.flag = Some(flag);
        self
    }

    /// Sets the tags: SAM/BAM aux bytes, e.g. from [`TagBuf`](crate::TagBuf) or copied
    /// from a BAM record. Checked when a CBQ writer takes the record; BQ and VBQ
    /// writers reject a record with tags.
    #[inline]
    #[must_use]
    pub fn tags(mut self, tags: &'a [u8]) -> Self {
        self.tags = tags;
        self
    }

    /// An error if the record has tags, for formats that cannot store them.
    pub(crate) fn reject_tags(&self) -> Result<()> {
        if self.tags.is_empty() {
            return Ok(());
        }
        Err(WriteError::ConfigurationMismatch {
            attribute: "tags",
            expected: false,
            actual: true,
        }
        .into())
    }

    /// The record's segments.
    #[inline]
    #[must_use]
    pub fn segments(&self) -> &[SequencingSegment<'a>] {
        match &self.segments {
            Segments::Inline { segments, len } => &segments[..(*len).min(MAX_INLINE_SEGMENTS)],
            Segments::Borrowed(segments) => segments,
        }
    }

    #[inline]
    #[must_use]
    pub fn num_segments(&self) -> usize {
        match self.segments {
            Segments::Inline { len, .. } => len,
            Segments::Borrowed(segments) => segments.len(),
        }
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
        self.segments().iter().any(|s| s.header.is_some())
    }

    /// True if any segment has quality scores.
    #[inline]
    #[must_use]
    pub fn has_qualities(&self) -> bool {
        self.segments().iter().any(|s| s.qual.is_some())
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
        if self.num_segments() > self.segments().len() {
            return Err(WriteError::TooManySegments {
                found: self.num_segments(),
                max: MAX_INLINE_SEGMENTS,
            }
            .into());
        }
        if self.num_segments() < num_segments {
            return Err(WriteError::SegmentCount {
                expected: num_segments,
                found: self.num_segments(),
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
        for (i, segment) in self.segments()[..num_segments].iter().enumerate() {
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
    pub(crate) fn written(&self, num_segments: usize) -> &[SequencingSegment<'a>] {
        &self.segments()[..num_segments]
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

        let mut size = if has_flags { 8 } else { 0 } + self.tags.len();
        for segment in self.segments().iter().take(num_segments) {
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
        for segment in self.segments().iter().take(1 + usize::from(is_paired)) {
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
        self.segments().first().map_or(&[], |s| s.seq)
    }
    pub(crate) fn x_seq(&self) -> Option<&'a [u8]> {
        self.segments().get(1).map(|s| s.seq)
    }
    pub(crate) fn s_qual(&self) -> Option<&'a [u8]> {
        self.segments().first().and_then(|s| s.qual)
    }
    pub(crate) fn x_qual(&self) -> Option<&'a [u8]> {
        self.segments().get(1).and_then(|s| s.qual)
    }
    pub(crate) fn s_header(&self) -> Option<&'a [u8]> {
        self.segments().first().and_then(|s| s.header)
    }
    pub(crate) fn x_header(&self) -> Option<&'a [u8]> {
        self.segments().get(1).and_then(|s| s.header)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Error;

    fn seg<'a>(seq: &'a [u8], qual: Option<&'a [u8]>) -> SequencingSegment<'a> {
        SequencingSegment::new(seq)
            .opt_qual(qual)
            .opt_header(Some(b"h"))
    }

    #[test]
    fn test_validate() {
        let segs = [seg(b"ACGT", Some(b"IIII")), seg(b"TT", Some(b"FF"))];
        let record = SequencingRecord::from_segments(&segs, None);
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
        let record = SequencingRecord::from_segments(&segs, None);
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
        let record = SequencingRecord::from_segments(&segs, None);
        assert!(record.validate(1, false, false, true).is_err());
        assert!(!record.has_qualities() && record.has_headers());
    }

    #[test]
    fn test_inline_and_borrowed_segments() {
        let a = SequencingSegment::new(b"A");
        let record = SequencingRecord::new().segment(a).segment(a).flag(3);
        assert_eq!(record.num_segments(), 2);
        assert_eq!(record.flag, Some(3));
        assert!(record.validate(2, true, false, false).is_ok());

        // a borrowed record can grow by copying into the record
        let slice = [a; 3];
        let record = SequencingRecord::from_segments(&slice, None).segment(seg(b"C", None));
        assert_eq!(record.num_segments(), 4);
        assert_eq!(record.segments()[3].seq, b"C");

        // more than MAX_INLINE_SEGMENTS: an error inline, fine borrowed
        let mut record = SequencingRecord::new();
        for _ in 0..=MAX_INLINE_SEGMENTS {
            record = record.segment(a);
        }
        assert_eq!(record.num_segments(), MAX_INLINE_SEGMENTS + 1);
        assert_eq!(record.segments().len(), MAX_INLINE_SEGMENTS);
        assert!(matches!(
            record.validate(1, false, false, false),
            Err(Error::WriteError(WriteError::TooManySegments {
                found: 9,
                max: 8
            }))
        ));
        let many = [a; 20];
        assert!(
            SequencingRecord::from_segments(&many, None)
                .validate(20, false, false, false)
                .is_ok()
        );
    }

    #[test]
    fn test_configured_size_cbq() {
        let segs = [seg(b"ACGT", Some(b"IIII")), seg(&[b'A'; 33], None)];
        let record = SequencingRecord::from_segments(&segs, Some(1));
        assert_eq!(record.configured_size_cbq(1, false, false, false), 8);
        assert_eq!(
            record.configured_size_cbq(2, true, true, true),
            8 + 8 + 16 + 2 + 4
        );
    }
}
