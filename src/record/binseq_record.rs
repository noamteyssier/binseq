use crate::Result;

/// A record read from any BINSEQ variant: a flag and one or more segments.
///
/// Each segment (for example a read mate, or a barcode read) has a sequence, quality
/// scores and a header. Segments are numbered `0..num_segments()` in the order they were
/// written. Sequences are ASCII nucleotides.
///
/// Implemented by the records each reader passes to a
/// [`ParallelProcessor`](crate::ParallelProcessor). Use [`segment`](Self::segment) or
/// [`segments`](Self::segments) for a view of one segment.
///
/// # Panics
///
/// The `seg_*` methods panic if `i >= num_segments()`.
pub trait BinseqRecord {
    /// Returns the global index of the record.
    fn index(&self) -> u64;

    /// Returns the flag value of this record
    fn flag(&self) -> Option<u64>;

    /// Returns the number of segments in this record (1 for single reads, 2 for pairs).
    fn num_segments(&self) -> usize;

    /// Returns the sequence of segment `i` (ASCII).
    fn seg_seq(&self, i: usize) -> &[u8];

    /// Returns the quality scores of segment `i`.
    ///
    /// Files without qualities return the reader's default score for every base.
    fn seg_qual(&self, i: usize) -> &[u8];

    /// Returns the header of segment `i`.
    ///
    /// Files without headers return the record's index.
    fn seg_header(&self, i: usize) -> &[u8];

    /// Returns the record's tags (empty for formats and files without them).
    fn tags(&self) -> crate::Tags<'_> {
        crate::Tags::EMPTY
    }

    /// Returns the length of segment `i`.
    fn seg_len(&self, i: usize) -> usize {
        self.seg_seq(i).len()
    }

    /// Returns a view of segment `i`.
    ///
    /// # Panics
    ///
    /// Panics if `i >= num_segments()`.
    fn segment(&self, i: usize) -> Segment<'_, Self> {
        if i >= self.num_segments() {
            segment_out_of_range(i, self.num_segments());
        }
        Segment {
            record: self,
            index: i,
        }
    }

    /// Returns a view of every segment, in order.
    fn segments(&self) -> impl ExactSizeIterator<Item = Segment<'_, Self>> {
        (0..self.num_segments()).map(move |index| Segment {
            record: self,
            index,
        })
    }

    /// Returns true if the record has associated quality scores.
    fn has_quality(&self) -> bool {
        !self.seg_qual(0).is_empty()
    }

    /// Returns the decoded primary sequence.
    #[deprecated(since = "0.12.0", note = "use `seg_seq(0)`")]
    fn sseq(&self) -> &[u8] {
        self.seg_seq(0)
    }

    /// Returns the decoded extended sequence (empty if not paired).
    #[deprecated(since = "0.12.0", note = "use `seg_seq(1)`")]
    fn xseq(&self) -> &[u8] {
        x(self, Self::seg_seq)
    }

    /// Returns the quality scores of the primary sequence.
    #[deprecated(since = "0.12.0", note = "use `seg_qual(0)`")]
    fn squal(&self) -> &[u8] {
        self.seg_qual(0)
    }

    /// Returns the quality scores of the extended sequence (empty if not paired).
    #[deprecated(since = "0.12.0", note = "use `seg_qual(1)`")]
    fn xqual(&self) -> &[u8] {
        x(self, Self::seg_qual)
    }

    /// Returns the header of the primary sequence.
    #[deprecated(since = "0.12.0", note = "use `seg_header(0)`")]
    fn sheader(&self) -> &[u8] {
        self.seg_header(0)
    }

    /// Returns the header of the extended sequence (empty if not paired).
    #[deprecated(since = "0.12.0", note = "use `seg_header(1)`")]
    fn xheader(&self) -> &[u8] {
        x(self, Self::seg_header)
    }

    /// Returns the length of the primary sequence.
    #[deprecated(since = "0.12.0", note = "use `seg_len(0)`")]
    fn slen(&self) -> u64 {
        self.seg_len(0) as u64
    }

    /// Returns the length of the extended sequence (0 if not paired).
    #[deprecated(since = "0.12.0", note = "use `seg_len(1)`")]
    fn xlen(&self) -> u64 {
        x(self, Self::seg_seq).len() as u64
    }

    /// Appends the primary sequence to `buf`.
    #[deprecated(since = "0.12.0", note = "use `seg_seq(0)`")]
    fn decode_s(&self, buf: &mut Vec<u8>) -> Result<()> {
        buf.extend_from_slice(self.seg_seq(0));
        Ok(())
    }

    /// Appends the extended sequence to `buf` (nothing if not paired).
    #[deprecated(since = "0.12.0", note = "use `seg_seq(1)`")]
    fn decode_x(&self, buf: &mut Vec<u8>) -> Result<()> {
        buf.extend_from_slice(x(self, Self::seg_seq));
        Ok(())
    }

    /// Returns the primary sequence in a new buffer.
    #[deprecated(since = "0.12.0", note = "use `seg_seq(0).to_vec()`")]
    fn decode_s_alloc(&self) -> Result<Vec<u8>> {
        Ok(self.seg_seq(0).to_vec())
    }

    /// Returns the extended sequence in a new buffer (empty if not paired).
    #[deprecated(since = "0.12.0", note = "use `seg_seq(1).to_vec()`")]
    fn decode_x_alloc(&self) -> Result<Vec<u8>> {
        Ok(x(self, Self::seg_seq).to_vec())
    }

    /// Returns true if the record has two segments.
    #[deprecated(since = "0.12.0", note = "use `num_segments()`")]
    fn is_paired(&self) -> bool {
        self.num_segments() > 1
    }
}

/// Panics for a segment index past the record's segments (shared by the `seg_*` impls).
#[cold]
#[track_caller]
pub(crate) fn segment_out_of_range(i: usize, n: usize) -> ! {
    panic!("segment {i} out of range ({n} segments)")
}

/// Segment 1 through `f`, or empty if there is none (what the old `x*` methods returned).
fn x<'a, R: BinseqRecord + ?Sized>(record: &'a R, f: fn(&'a R, usize) -> &'a [u8]) -> &'a [u8] {
    if record.num_segments() > 1 {
        f(record, 1)
    } else {
        &[]
    }
}

/// A view of one segment of a [`BinseqRecord`].
///
/// Holds only a reference to the record and the segment's index; every accessor forwards
/// to the record.
pub struct Segment<'a, R: BinseqRecord + ?Sized> {
    record: &'a R,
    index: usize,
}

impl<R: BinseqRecord + ?Sized> Clone for Segment<'_, R> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<R: BinseqRecord + ?Sized> Copy for Segment<'_, R> {}

impl<'a, R: BinseqRecord + ?Sized> Segment<'a, R> {
    /// The segment's position in its record.
    #[must_use]
    pub fn index(&self) -> usize {
        self.index
    }

    /// The record this segment belongs to.
    #[must_use]
    pub fn record(&self) -> &'a R {
        self.record
    }

    /// The sequence length.
    #[must_use]
    pub fn len(&self) -> usize {
        self.record.seg_len(self.index)
    }

    /// True if the sequence is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The sequence (ASCII).
    #[must_use]
    pub fn seq(&self) -> &'a [u8] {
        self.record.seg_seq(self.index)
    }

    /// The quality scores.
    #[must_use]
    pub fn qual(&self) -> &'a [u8] {
        self.record.seg_qual(self.index)
    }

    /// The header.
    #[must_use]
    pub fn header(&self) -> &'a [u8] {
        self.record.seg_header(self.index)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Implements only the required methods, so the provided ones get covered.
    struct MockRecord {
        seqs: Vec<&'static [u8]>,
        quals: Vec<&'static [u8]>,
    }

    impl BinseqRecord for MockRecord {
        fn index(&self) -> u64 {
            7
        }
        fn flag(&self) -> Option<u64> {
            Some(3)
        }
        fn num_segments(&self) -> usize {
            self.seqs.len()
        }
        fn seg_seq(&self, i: usize) -> &[u8] {
            self.seqs[i]
        }
        fn seg_qual(&self, i: usize) -> &[u8] {
            self.quals[i]
        }
        fn seg_header(&self, _i: usize) -> &[u8] {
            b"7"
        }
    }

    fn single() -> MockRecord {
        MockRecord {
            seqs: vec![b"ACGT"],
            quals: vec![b""],
        }
    }

    fn triple() -> MockRecord {
        MockRecord {
            seqs: vec![b"ACGT", b"TT", b""],
            quals: vec![b"IIII", b"FF", b""],
        }
    }

    #[test]
    fn test_segments() {
        let record = triple();
        let segs: Vec<_> = record.segments().collect();
        assert_eq!(segs.len(), 3);
        assert_eq!(segs[1].index(), 1);
        assert_eq!(segs[1].seq(), b"TT");
        assert_eq!(segs[1].qual(), b"FF");
        assert_eq!(segs[1].header(), b"7");
        assert_eq!(segs[0].len(), 4);
        assert!(segs[2].is_empty());
        assert_eq!(record.segment(0).record().index(), 7);
    }

    #[test]
    #[should_panic(expected = "out of range")]
    fn test_segment_out_of_range() {
        let _ = single().segment(1);
    }

    #[test]
    fn test_has_quality() {
        assert!(!single().has_quality());
        assert!(triple().has_quality());
    }

    #[test]
    #[allow(deprecated)]
    fn test_deprecated_aliases() {
        let record = triple();
        assert_eq!(record.sseq(), b"ACGT");
        assert_eq!(record.xseq(), b"TT");
        assert_eq!(record.squal(), b"IIII");
        assert_eq!(record.xqual(), b"FF");
        assert_eq!(record.sheader(), b"7");
        assert_eq!(record.xheader(), b"7");
        assert_eq!((record.slen(), record.xlen()), (4, 2));
        assert_eq!(record.decode_x_alloc().unwrap(), b"TT");
        assert!(record.is_paired());
        let mut buf = Vec::new();
        record.decode_s(&mut buf).unwrap();
        record.decode_x(&mut buf).unwrap();
        assert_eq!(buf, b"ACGTTT");
        assert!(record.tags().is_empty());

        let record = single();
        assert_eq!(record.xseq(), b"");
        assert_eq!(record.xheader(), b"");
        assert_eq!(record.xlen(), 0);
        assert!(!record.is_paired());
        assert_eq!(record.decode_s_alloc().unwrap(), b"ACGT");
        assert_eq!(record.decode_x_alloc().unwrap(), b"");
    }
}
