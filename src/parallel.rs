use std::fs::File;
use std::io::{Cursor, Read};
use std::ops::Range;
use std::path::Path;

use crate::{
    BinseqRecord, Result, bq, cbq,
    error::{FormatError, ReadError},
    vbq,
    write::Format,
};

/// Number of leading bytes read from a file to identify its BINSEQ format.
///
/// This must be at least as long as the longest format magic sequence (CBQ's, at 7 bytes).
const MAGIC_PEEK_LEN: usize = 7;

/// Determines the BINSEQ format of a file by inspecting its leading magic bytes.
fn sniff_format<P: AsRef<Path>>(path: P) -> Result<Format> {
    let file = File::open(path.as_ref())?;
    let mut buffer = [0u8; MAGIC_PEEK_LEN];
    file.take(MAGIC_PEEK_LEN as u64).read_exact(&mut buffer)?;
    Format::sniff(&buffer).ok_or_else(|| {
        FormatError::UnrecognizedMagicBytes(path.as_ref().to_string_lossy().to_string()).into()
    })
}

/// An enum abstraction for BINSEQ readers that can process records in parallel
///
/// This is a convenience enum that can be used for general workflows where the
/// distinction between BINSEQ readers is not important.
///
/// For more specialized workflows see [`bq::MmapReader`], [`vbq::MmapReader`], and [`cbq::MmapReader`].
#[non_exhaustive]
pub enum BinseqReader {
    Bq(bq::MmapReader),
    Vbq(vbq::MmapReader),
    Cbq(Box<cbq::MmapReader>),
    /// A CBQ stream (see [`from_reader`](Self::from_reader)): its record count is unknown
    /// until it has been read.
    CbqStream(Box<cbq::Reader<Box<dyn Read + Send>>>),
}
impl BinseqReader {
    /// Opens a stream (stdin, a pipe, a socket), detecting its format from its magic bytes.
    ///
    /// Only CBQ can be read from a stream; other formats return
    /// [`FormatError::StreamUnsupported`]. Records are decoded in parallel as the stream
    /// is read, but [`num_records`](Self::num_records) is `None`.
    ///
    /// ```no_run
    /// # fn main() -> binseq::Result<()> {
    /// let reader = binseq::BinseqReader::from_reader(std::io::stdin())?;
    /// # Ok(())
    /// # }
    /// ```
    pub fn from_reader<R: Read + Send + 'static>(mut reader: R) -> Result<Self> {
        let mut magic = [0u8; MAGIC_PEEK_LEN];
        reader.read_exact(&mut magic)?;
        match Format::sniff(&magic) {
            Some(Format::Cbq) => {
                let stream: Box<dyn Read + Send> = Box::new(Cursor::new(magic).chain(reader));
                Ok(Self::CbqStream(Box::new(cbq::Reader::new(stream)?)))
            }
            Some(format) => Err(FormatError::StreamUnsupported(format).into()),
            None => Err(FormatError::UnrecognizedMagicBytes("<stream>".to_string()).into()),
        }
    }

    pub fn new<P: AsRef<Path>>(path: P) -> Result<Self> {
        match sniff_format(&path)? {
            Format::Bq => Ok(Self::Bq(bq::MmapReader::new(path)?)),
            Format::Vbq => Ok(Self::Vbq(vbq::MmapReader::new(path)?)),
            Format::Cbq => Ok(Self::Cbq(Box::new(cbq::MmapReader::new(path)?))),
        }
    }

    /// Decode only `attributes` (and their dependencies); see [`cbq::AttributeSet`].
    ///
    /// Note: This setting applies to CBQ readers only.
    pub fn set_decode(&mut self, attributes: cbq::AttributeSet) {
        match self {
            Self::Bq(_) | Self::Vbq(_) => {
                // no-op
            }
            Self::Cbq(reader) => reader.set_decode(attributes),
            Self::CbqStream(reader) => reader.set_decode(attributes),
        }
    }

    pub fn set_default_quality_score(&mut self, score: u8) {
        match self {
            Self::Bq(reader) => reader.set_default_quality_score(score),
            Self::Vbq(reader) => reader.set_default_quality_score(score),
            Self::Cbq(reader) => reader.set_default_quality_score(score),
            Self::CbqStream(reader) => reader.set_default_quality_score(score),
        }
    }

    /// Segments per record (1 for single reads, 2 for pairs).
    #[must_use]
    pub fn num_segments(&self) -> usize {
        match self {
            Self::Bq(reader) => 1 + usize::from(reader.is_paired()),
            Self::Vbq(reader) => 1 + usize::from(reader.is_paired()),
            Self::Cbq(reader) => reader.num_segments(),
            Self::CbqStream(reader) => reader.header().num_segments(),
        }
    }

    /// The file's metadata: `None` for BQ and VBQ, which cannot store it.
    #[must_use]
    pub fn metadata(&self) -> Option<&crate::cbq::Metadata> {
        match self {
            Self::Bq(_) | Self::Vbq(_) => None,
            Self::Cbq(reader) => Some(reader.metadata()),
            Self::CbqStream(reader) => Some(reader.metadata()),
        }
    }

    /// Returns true if records have more than one segment.
    #[deprecated(since = "0.12.0", note = "use `num_segments()`")]
    #[must_use]
    pub fn is_paired(&self) -> bool {
        self.num_segments() > 1
    }

    /// The number of records, or `None` for a stream, whose count is unknown until it
    /// has been read.
    pub fn num_records(&self) -> Result<Option<usize>> {
        match self {
            Self::Bq(reader) => Ok(Some(reader.num_records())),
            Self::Vbq(reader) => reader.num_records().map(Some),
            Self::Cbq(reader) => Ok(Some(reader.num_records())),
            Self::CbqStream(_) => Ok(None),
        }
    }

    /// Process records in parallel within a specified range
    ///
    /// Inherent convenience for [`ParallelReader::process_parallel_range`], callable
    /// without importing the trait.
    pub fn process_parallel_range<P: ParallelProcessor>(
        self,
        processor: P,
        num_threads: usize,
        range: Range<usize>,
    ) -> Result<()> {
        <Self as ParallelReader>::process_parallel_range(self, processor, num_threads, range)
    }
}
impl ParallelReader for BinseqReader {
    fn process_parallel<P: ParallelProcessor>(
        self,
        processor: P,
        num_threads: usize,
    ) -> Result<()> {
        match self {
            Self::Bq(reader) => reader.process_parallel(processor, num_threads),
            Self::Vbq(reader) => reader.process_parallel(processor, num_threads),
            Self::Cbq(reader) => reader.process_parallel(processor, num_threads),
            Self::CbqStream(reader) => reader.process_parallel(processor, num_threads),
        }
    }

    fn process_parallel_range<P: ParallelProcessor>(
        self,
        processor: P,
        num_threads: usize,
        range: Range<usize>,
    ) -> Result<()> {
        match self {
            Self::Bq(reader) => reader.process_parallel_range(processor, num_threads, range),
            Self::Vbq(reader) => reader.process_parallel_range(processor, num_threads, range),
            Self::Cbq(reader) => reader.process_parallel_range(processor, num_threads, range),
            Self::CbqStream(reader) => reader.process_parallel_range(processor, num_threads, range),
        }
    }
}

/// Validate that a record range is well-formed and within the file's bounds
pub(crate) fn validate_range(total_records: usize, range: &Range<usize>) -> Result<()> {
    // an empty range is valid, including `0..0` in a file without records
    if range.start > total_records {
        Err(ReadError::OutOfRange {
            requested_index: range.start,
            max_index: total_records,
        }
        .into())
    } else if range.end > total_records {
        Err(ReadError::OutOfRange {
            requested_index: range.end,
            max_index: total_records,
        }
        .into())
    } else if range.start > range.end {
        Err(ReadError::InvalidRange {
            start: range.start,
            end: range.end,
        }
        .into())
    } else {
        Ok(())
    }
}

/// Clamp a requested thread count to the available parallelism.
///
/// A request of 0 means "use all available cores".
pub(crate) fn clamp_threads(num_threads: usize) -> usize {
    let available = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
    if num_threads == 0 {
        available
    } else {
        num_threads.min(available)
    }
}

/// Trait for BINSEQ readers that can process records in parallel
///
/// This is implemented by the **reader** not by the **processor**.
/// For the **processor**, see the [`ParallelProcessor`] trait.
pub trait ParallelReader {
    fn process_parallel<P: ParallelProcessor>(self, processor: P, num_threads: usize)
    -> Result<()>;

    /// Process a range of record indices in parallel, distributed across `num_threads`
    fn process_parallel_range<P: ParallelProcessor>(
        self,
        processor: P,
        num_threads: usize,
        range: Range<usize>,
    ) -> Result<()>;
}

/// Trait for types that can process records in parallel.
///
/// This is implemented by the **processor** not by the **reader**.
/// For the **reader**, see the [`ParallelReader`] trait.
pub trait ParallelProcessor: Send + Clone {
    /// Process a single record
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> Result<()>;

    /// Called when a thread finishes processing its batch
    /// Default implementation does nothing
    fn on_batch_complete(&mut self) -> Result<()> {
        Ok(())
    }

    /// Called when a thread finished processing all its batches
    /// Default implementation does nothing
    fn on_thread_complete(&mut self) -> Result<()> {
        Ok(())
    }

    /// Called once on a worker's processor when its thread stops with an error
    /// (from the reader or from this processor), before the error is returned.
    ///
    /// The other workers stop at their next block or batch, but the run only
    /// returns once they all have. A processor sharing state with them (say,
    /// a queue they may block on) can use this to release them. The error that
    /// [`ParallelReader::process_parallel_range`] returns is the first in thread
    /// order, which may not be this one. Default implementation does nothing.
    fn on_thread_error(&mut self, _err: &crate::Error) {}

    /// Set the thread ID for this processor
    ///
    /// Each thread should call this method with its own unique ID.
    fn set_tid(&mut self, _tid: usize) {
        // Default implementation does nothing
    }

    /// Get the thread ID for this processor
    fn get_tid(&self) -> Option<usize> {
        None
    }
}

#[cfg(test)]
mod testing {
    use std::sync::Arc;
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

    use parking_lot::Mutex;

    use super::*;

    #[test]
    fn test_new_ignores_extension_uses_magic_bytes() {
        let dir = std::env::temp_dir();

        // A CBQ file saved with a .bq extension should still be read as CBQ.
        let wrong_ext = dir.join("binseq_sniff_wrong_ext.bq");
        std::fs::copy("./data/subset.cbq", &wrong_ext).unwrap();
        let reader = BinseqReader::new(&wrong_ext).unwrap();
        assert!(matches!(reader, BinseqReader::Cbq(_)));

        // A BQ file with no extension at all should still be detected.
        let no_ext = dir.join("binseq_sniff_no_ext");
        std::fs::copy("./data/subset.bq", &no_ext).unwrap();
        let reader = BinseqReader::new(&no_ext).unwrap();
        assert!(matches!(reader, BinseqReader::Bq(_)));

        std::fs::remove_file(&wrong_ext).unwrap();
        std::fs::remove_file(&no_ext).unwrap();
    }

    #[test]
    fn test_new_unrecognized_file_errors() {
        let dir = std::env::temp_dir();
        let junk = dir.join("binseq_sniff_junk.cbq");
        std::fs::write(&junk, b"not a binseq file at all").unwrap();
        assert!(BinseqReader::new(&junk).is_err());
        std::fs::remove_file(&junk).unwrap();
    }

    #[derive(Clone, Default)]
    struct TestProcessor {
        pub n_records: Arc<Mutex<usize>>,
    }
    impl ParallelProcessor for TestProcessor {
        fn process_record<R: BinseqRecord>(&mut self, _record: R) -> Result<()> {
            *self.n_records.lock() += 1;
            Ok(())
        }
    }

    /// A CBQ stream reads like the file; other formats and junk are rejected.
    #[test]
    fn test_from_reader() {
        let count = |reader: BinseqReader, range: Option<Range<usize>>| {
            let processor = TestProcessor::default();
            match range {
                Some(r) => reader.process_parallel_range(processor.clone(), 3, r),
                None => reader.process_parallel(processor.clone(), 3),
            }
            .unwrap();
            *processor.n_records.lock()
        };
        let open = || BinseqReader::from_reader(File::open("./data/subset.cbq").unwrap()).unwrap();

        let file = BinseqReader::new("./data/subset.cbq").unwrap();
        let n = file.num_records().unwrap().unwrap();
        let stream = open();
        assert!(matches!(stream, BinseqReader::CbqStream(_)));
        assert_eq!(stream.num_records().unwrap(), None);
        assert_eq!(stream.num_segments(), file.num_segments());
        assert_eq!(count(stream, None), n);
        assert_eq!(count(open(), Some(10..n / 2)), n / 2 - 10);

        for ext in ["bq", "vbq"] {
            let f = File::open(format!("./data/subset.{ext}")).unwrap();
            let err = BinseqReader::from_reader(f).err().unwrap();
            assert!(
                matches!(
                    err,
                    crate::Error::FormatError(FormatError::StreamUnsupported(_))
                ),
                "{ext}: {err}"
            );
        }
        assert!(BinseqReader::from_reader(&b"not a binseq stream"[..]).is_err());
        assert!(
            BinseqReader::from_reader(&b"CBQ"[..]).is_err(),
            "shorter than the magic"
        );
    }

    #[test]
    fn test_parallel_processor() {
        for ext in ["bq", "vbq", "cbq"] {
            eprintln!("Testing {ext}");
            let reader = BinseqReader::new(format!("./data/subset.{ext}")).unwrap();
            let num_records = reader.num_records().unwrap().unwrap();
            let processor = TestProcessor::default();
            assert!(reader.process_parallel(processor.clone(), 0).is_ok());
            assert_eq!(*processor.n_records.lock(), num_records);
        }
    }

    /// A processor that borrows stack state, so it is not `'static`.
    #[derive(Clone)]
    struct BorrowingProcessor<'a> {
        n_records: &'a AtomicUsize,
    }
    impl ParallelProcessor for BorrowingProcessor<'_> {
        fn process_record<R: BinseqRecord>(&mut self, _record: R) -> Result<()> {
            self.n_records.fetch_add(1, Ordering::Relaxed);
            Ok(())
        }
    }

    #[test]
    fn test_parallel_processor_non_static() {
        for ext in ["bq", "vbq", "cbq"] {
            let reader = BinseqReader::new(format!("./data/subset.{ext}")).unwrap();
            let num_records = reader.num_records().unwrap().unwrap();
            let n_records = AtomicUsize::new(0);
            let processor = BorrowingProcessor {
                n_records: &n_records,
            };
            reader.process_parallel(processor, 0).unwrap();
            assert_eq!(n_records.into_inner(), num_records);
        }
    }

    #[derive(Clone)]
    struct FailingProcessor;
    impl ParallelProcessor for FailingProcessor {
        fn process_record<R: BinseqRecord>(&mut self, _record: R) -> Result<()> {
            Err(std::io::Error::other("processor failure").into())
        }
    }

    #[test]
    fn test_parallel_processor_error_propagates() {
        for ext in ["bq", "vbq", "cbq"] {
            let reader = BinseqReader::new(format!("./data/subset.{ext}")).unwrap();
            assert!(reader.process_parallel(FailingProcessor, 0).is_err());
        }
    }

    /// Fails on record 0. Every other worker waits after each batch until the
    /// failure is reported, so a record it processes after that wait means the
    /// reader handed out more work after the failure.
    #[derive(Clone, Default)]
    struct StopProcessor {
        errors: Arc<AtomicUsize>,
        completes: Arc<AtomicUsize>,
        failed: Arc<AtomicBool>,
        late: Arc<AtomicUsize>,
        waited: bool,
        /// Fail on record 0 and wait after each batch (otherwise only count).
        fail: bool,
    }
    impl ParallelProcessor for StopProcessor {
        fn process_record<R: BinseqRecord>(&mut self, record: R) -> Result<()> {
            if self.fail && record.index() == 0 {
                return Err(std::io::Error::other("record 0").into());
            }
            if self.waited {
                self.late.fetch_add(1, Ordering::Relaxed);
            }
            Ok(())
        }
        fn on_batch_complete(&mut self) -> Result<()> {
            let start = std::time::Instant::now();
            while self.fail && !self.failed.load(Ordering::Acquire) {
                assert!(start.elapsed().as_secs() < 10, "failure never reported");
                std::thread::sleep(std::time::Duration::from_millis(1));
            }
            self.waited = true;
            Ok(())
        }
        fn on_thread_complete(&mut self) -> Result<()> {
            self.completes.fetch_add(1, Ordering::Relaxed);
            Ok(())
        }
        fn on_thread_error(&mut self, err: &crate::Error) {
            assert!(err.to_string().contains("record 0"), "{err}");
            self.errors.fetch_add(1, Ordering::Relaxed);
            self.failed.store(true, Ordering::Release);
        }
    }

    /// A failed worker gets `on_thread_error` once, and the others stop at
    /// their next block or batch instead of reading to the end of the range.
    #[test]
    fn test_parallel_error_stops_other_threads() {
        let cbq_stream =
            || BinseqReader::from_reader(File::open("./data/subset.cbq").unwrap()).unwrap();
        for (name, reader) in [
            ("bq", BinseqReader::new("./data/subset.bq").unwrap()),
            ("vbq", BinseqReader::new("./data/subset.vbq").unwrap()),
            ("cbq", BinseqReader::new("./data/subset.cbq").unwrap()),
            ("cbq stream", cbq_stream()),
        ] {
            let p = StopProcessor {
                fail: true,
                ..Default::default()
            };
            let err = reader.process_parallel(p.clone(), 2).unwrap_err();
            assert!(err.to_string().contains("record 0"), "{name}: {err}");
            assert_eq!(p.errors.load(Ordering::Relaxed), 1, "{name}");
            assert_eq!(p.late.load(Ordering::Relaxed), 0, "{name}: not stopped");
        }
    }

    /// BQ calls `on_thread_complete` even on a thread with no records in the range.
    #[test]
    fn test_bq_thread_complete_without_records() {
        let reader = BinseqReader::new("./data/subset.bq").unwrap();
        let p = StopProcessor::default();
        // 4 threads over 5 records: 2 per thread, so the last thread gets none
        reader.process_parallel_range(p.clone(), 4, 1..6).unwrap();
        assert_eq!(p.completes.load(Ordering::Relaxed), 4);
    }

    #[test]
    fn test_parallel_processor_range() {
        for ext in ["bq", "vbq", "cbq"] {
            eprintln!("Testing {ext}");
            let reader = BinseqReader::new(format!("./data/subset.{ext}")).unwrap();
            let processor = TestProcessor::default();
            assert!(
                reader
                    .process_parallel_range(processor.clone(), 0, 0..10)
                    .is_ok()
            );
            assert_eq!(*processor.n_records.lock(), 10);
        }
    }

    #[test]
    fn test_parallel_processor_out_of_range_start() {
        for ext in ["bq", "vbq", "cbq"] {
            eprintln!("Testing {ext}");
            let reader = BinseqReader::new(format!("./data/subset.{ext}")).unwrap();
            let processor = TestProcessor::default();
            assert!(
                reader
                    .process_parallel_range(processor, 0, 1_000_000..1_000_001)
                    .is_err()
            );
        }
    }

    #[test]
    fn test_parallel_processor_out_of_range_end() {
        for ext in ["bq", "vbq", "cbq"] {
            eprintln!("Testing {ext}");
            let reader = BinseqReader::new(format!("./data/subset.{ext}")).unwrap();
            let processor = TestProcessor::default();
            assert!(
                reader
                    .process_parallel_range(processor, 0, 0..1_000_000)
                    .is_err()
            );
        }
    }

    #[test]
    // A backwards range (start > end) is intentionally passed here to verify
    // that the function rejects it as invalid, not iterated over.
    #[allow(clippy::reversed_empty_ranges)]
    fn test_parallel_processor_backwards_range() {
        for ext in ["bq", "vbq", "cbq"] {
            eprintln!("Testing {ext}");
            let reader = BinseqReader::new(format!("./data/subset.{ext}")).unwrap();
            let processor = TestProcessor::default();
            assert!(reader.process_parallel_range(processor, 0, 100..0).is_err());
        }
    }

    #[test]
    fn test_set_default_quality_score() {
        for ext in ["bq", "vbq", "cbq"] {
            let default_score = b'#';
            eprintln!("Testing {ext} - default score: {default_score}");
            let mut reader = BinseqReader::new(format!("./data/subset.{ext}")).unwrap();
            reader.set_default_quality_score(default_score);
            let num_records = reader.num_records().unwrap().unwrap();
            let processor = TestProcessor::default();
            assert!(reader.process_parallel(processor.clone(), 0).is_ok());
            assert_eq!(*processor.n_records.lock(), num_records);
        }
    }

    /// `set_decode` limits what CBQ decodes (file and stream) and changes nothing for BQ
    /// and VBQ, which always decode everything.
    #[test]
    #[allow(deprecated)]
    fn test_set_decode_every_reader() {
        #[derive(Clone, Default)]
        struct Lens(Arc<Mutex<(usize, usize)>>); // (bases, quality scores)
        impl ParallelProcessor for Lens {
            fn process_record<R: BinseqRecord>(&mut self, r: R) -> Result<()> {
                let mut l = self.0.lock();
                l.0 += r.seg_seq(0).len();
                l.1 += r.seg_qual(0).len();
                Ok(())
            }
        }
        let seq_only = cbq::AttributeSet::new(&[cbq::Attribute::Seq]);
        let lens = |mut reader: BinseqReader, attributes: Option<cbq::AttributeSet>| {
            assert_eq!(reader.is_paired(), reader.num_segments() > 1);
            if let Some(a) = attributes {
                reader.set_decode(a);
            }
            let lens = Lens::default();
            reader.process_parallel(lens.clone(), 2).unwrap();
            *lens.0.lock()
        };
        for ext in ["bq", "vbq", "cbq"] {
            let path = format!("./data/subset.{ext}");
            let all = lens(BinseqReader::new(&path).unwrap(), None);
            let some = lens(BinseqReader::new(&path).unwrap(), Some(seq_only));
            assert!(all.0 > 0 && all.1 > 0, "{ext}");
            if ext == "cbq" {
                assert_eq!(some, (all.0, 0), "{ext}");
                let stream = BinseqReader::from_reader(File::open(&path).unwrap()).unwrap();
                assert_eq!(lens(stream, Some(seq_only)), some);
            } else {
                assert_eq!(some, all, "{ext}");
            }
        }
    }
}
