//! Parallel encoding of FASTX (FASTA/FASTQ) files into BINSEQ formats via `paraseq`.

use std::{
    io::{Read, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

use paraseq::{
    ReaderBuilder, Record, fastx,
    prelude::{
        IntoParaseqError, MultiParallelProcessor, PairedParallelProcessor, ParallelProcessor,
    },
};
use parking_lot::Mutex;

use crate::{
    BinseqWriter, BinseqWriterBuilder, IntoBinseqError, Result, SequencingRecord,
    SequencingSegment, error::WriteError,
};

type BoxedRead = Box<dyn Read + Send>;
type BoxedWrite<'a> = Box<dyn Write + Send + 'a>;

/// One FASTX input
#[derive(Debug, Clone)]
enum Source {
    Stdin,
    Path(PathBuf),
}

/// Files read together into one record each: one per segment, or one interleaved file.
type Group = Vec<Source>;

/// Builder for encoding FASTX files to BINSEQ format
///
/// Created by [`BinseqWriterBuilder::encode_fastx`]; configures the input source
/// and threading before running the encoding.
///
/// Can be ordered or unordered;
/// though unordered takes better advantage of parallelism, ordering preserves
/// the input order in the fastx.
///
/// # Example
///
/// ```rust,no_run
/// use binseq::write::{BinseqWriterBuilder, Format};
/// use std::fs::File;
///
/// // Encode paired-end FASTQ to CBQ
/// BinseqWriterBuilder::new(Format::Cbq)
///     .quality(true)
///     .headers(true)
///     .encode_fastx(Box::new(File::create("output.cbq")?))
///     .input_paired("R1.fastq", "R2.fastq")
///     .threads(8)
///     .run()?;
/// # Ok::<(), binseq::Error>(())
/// ```
pub struct FastxEncoderBuilder<'a> {
    builder: BinseqWriterBuilder,
    output: BoxedWrite<'a>,
    input: Vec<Group>,
    ordered: bool,
    threads: usize,
    batch_size: Option<usize>,
}

impl<'a> FastxEncoderBuilder<'a> {
    /// Create a new encoder builder
    pub(crate) fn new(builder: BinseqWriterBuilder, output: BoxedWrite<'a>) -> Self {
        Self {
            builder,
            output,
            input: Vec::new(),
            threads: 0,     // 0 means use all available cores
            ordered: false, // default to unordered for speed
            batch_size: None,
        }
    }

    /// Read from a single FASTX file
    #[must_use]
    pub fn input<P: AsRef<Path>>(mut self, path: P) -> Self {
        self.input = vec![vec![Source::Path(path.as_ref().to_path_buf())]];
        self
    }

    /// Read from stdin
    #[must_use]
    pub fn input_stdin(mut self) -> Self {
        self.input = vec![vec![Source::Stdin]];
        self
    }

    /// Read from paired FASTX files (R1, R2); sets the writer to two segments
    #[must_use]
    pub fn input_paired<P: AsRef<Path>>(self, r1: P, r2: P) -> Self {
        self.inputs([r1, r2])
    }

    /// Read one FASTX file per segment, in segment order (for example R1, R2 and an
    /// index read); more than one file sets the writer's segment count to the number of
    /// files. Files are
    /// read in lockstep, so they must hold the same number of records.
    ///
    /// For one interleaved file, use [`input`](Self::input) with
    /// [`BinseqWriterBuilder::segments`] instead.
    #[must_use]
    pub fn inputs<P: AsRef<Path>>(self, paths: impl IntoIterator<Item = P>) -> Self {
        self.input_groups([paths])
    }

    /// Read several groups of FASTX files into one output: for example the R1/R2 pairs
    /// of several lanes or samples.
    ///
    /// With [`ordered(true)`](Self::ordered) groups run one after another, each with every
    /// thread, and the output keeps group order. Otherwise they run concurrently, splitting
    /// the threads between them: each file is parsed (and decompressed) on one thread, so
    /// many small groups encode several times faster this way.
    ///
    /// Each group is what [`inputs`](Self::inputs) takes: one file per segment, read in
    /// lockstep. Every group must hold the same number of files. Groups of more than one
    /// file set the writer's segment count to the group size; groups of one file are
    /// interleaved when [`BinseqWriterBuilder::segments`] is above one.
    ///
    /// ```rust,no_run
    /// use binseq::write::{BinseqWriterBuilder, Format};
    /// use std::fs::File;
    ///
    /// BinseqWriterBuilder::new(Format::Cbq)
    ///     .quality(true)
    ///     .headers(true)
    ///     .encode_fastx(File::create("lanes.cbq")?)
    ///     .input_groups([["L1_R1.fq.gz", "L1_R2.fq.gz"], ["L2_R1.fq.gz", "L2_R2.fq.gz"]])
    ///     .ordered(true)
    ///     .run()?;
    /// # Ok::<(), binseq::Error>(())
    /// ```
    #[must_use]
    pub fn input_groups<P: AsRef<Path>, G: IntoIterator<Item = P>>(
        mut self,
        groups: impl IntoIterator<Item = G>,
    ) -> Self {
        self.input = groups
            .into_iter()
            .map(|g| {
                g.into_iter()
                    .map(|p| Source::Path(p.as_ref().to_path_buf()))
                    .collect()
            })
            .collect();
        if let Some(n) = self.input.first().map(Vec::len).filter(|&n| n > 1) {
            self.builder = self.builder.segments(u8::try_from(n).unwrap_or(u8::MAX));
        }
        self
    }

    /// Set the number of threads for parallel processing (0: all available cores)
    #[must_use]
    pub fn threads(mut self, n: usize) -> Self {
        self.threads = n;
        self
    }

    /// Set the number of records per batch handed to a thread (default: paraseq's)
    ///
    /// Lower it for few, long records (e.g. genomes) to spread them across threads.
    /// Interleaved input rounds it down to whole records.
    #[must_use]
    pub fn batch_size(mut self, n: usize) -> Self {
        self.batch_size = Some(n);
        self
    }

    /// Set whether the output should be ordered as input (small perf cost, switch off for speed)
    ///
    /// Ordered output is also reproducible for any thread count; see [`run`](Self::run).
    #[must_use]
    pub fn ordered(mut self, ordered: bool) -> Self {
        self.ordered = ordered;
        self
    }

    /// Execute the FASTX encoding, consuming the builder
    ///
    /// With [`ordered(true)`](Self::ordered), the output is reproducible: the same input,
    /// settings and binseq version (recorded in CBQ file headers) give byte-identical
    /// files for any thread count. CBQ's [`CodecPolicy::Auto`](crate::cbq::CodecPolicy::Auto)
    /// is decided once, from the first block's worth of input, for every thread.
    ///
    /// FASTA input has no quality scores, so FASTA turns quality off. All inputs must be
    /// FASTA, or all FASTQ.
    ///
    /// Returns how many records were written, and how many the writer skipped (see
    /// [`Policy`](crate::Policy)).
    pub fn run(mut self) -> Result<EncodeCounts> {
        let mut groups = std::mem::take(&mut self.input).into_iter();
        let first = groups.next().filter(|g| !g.is_empty());
        let Some(first) = first else {
            return Err(WriteError::MissingInput.into());
        };
        let width = first.len();
        // check sizes before encoding anything: ordered, later groups open only when their turn comes
        let groups: Vec<_> = groups.collect();
        if let Some((i, g)) = groups.iter().enumerate().find(|(_, g)| g.len() != width) {
            return Err(WriteError::InputGroupSize {
                group: i + 1,
                expected: width,
                found: g.len(),
            }
            .into());
        }
        // a single input with more than one segment configured is interleaved
        let n = usize::from(self.builder.segments);
        let interleaved = width == 1 && n > 1;
        let mut readers = open(&first, n, interleaved, self.batch_size)?;
        let format = readers[0].format();
        if readers.iter().any(|r| r.format() != format) {
            return Err(WriteError::MixedFastxFormats.into());
        }
        if format == fastx::Format::Fasta {
            self.builder = self.builder.quality(false);
        }

        // Read ahead the first batch of records, for lengths and codec decisions.
        let per_reader = if interleaved { n } else { 1 };
        let mut sets: Vec<_> = readers
            .iter_mut()
            .map(|r| peek(r, per_reader))
            .collect::<Result<_>>()?;
        let slen = seq_len(&sets[0], 0)?;
        let xlen = match n {
            1 => 0,
            _ if interleaved => seq_len(&sets[0], 1)?,
            _ => seq_len(&sets[1], 0)?,
        };
        self.builder = self.builder.slen(slen as u32).xlen(xlen as u32);

        let mut writer = self.builder.build(self.output)?;
        if let BinseqWriter::Cbq(w) = &mut writer {
            let mut iters: Vec<_> = sets.iter().map(fastx::RecordSet::iter).collect();
            'sample: loop {
                let mut records = Vec::with_capacity(n);
                for i in 0..n {
                    match iters[if interleaved { 0 } else { i }].next() {
                        Some(rec) => records.push(rec.map_err(IntoBinseqError::into_binseq_error)?),
                        None => break 'sample,
                    }
                }
                if !with_record(&records, |record| w.push_sample(record))? {
                    break;
                }
            }
            w.settle_codec_policies()?;
        }
        for (reader, set) in readers.iter_mut().zip(&mut sets) {
            reader
                .reload(set)
                .map_err(IntoBinseqError::into_binseq_error)?;
        }

        // Ordered: groups run one after another through one encoder, so output stays in
        // input order across groups. Unordered: all groups go to paraseq at once.
        let mut encoder = Encoder::new(writer, self.ordered)?;
        let mut pending = readers;
        for group in groups {
            if self.ordered {
                process(
                    std::mem::take(&mut pending),
                    n,
                    interleaved,
                    &mut encoder,
                    self.threads,
                )?;
            }
            let readers = open(&group, n, interleaved, self.batch_size)?;
            if readers.iter().any(|r| r.format() != format) {
                return Err(WriteError::MixedFastxFormats.into());
            }
            pending.extend(readers);
        }
        process(pending, n, interleaved, &mut encoder, self.threads)?;
        encoder.finish()?;

        Ok(*encoder.totals.lock())
    }
}

/// Records written and skipped by [`FastxEncoderBuilder::run`]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct EncodeCounts {
    /// Records written to the output
    pub written: usize,
    /// Records the writer's [`Policy`](crate::Policy) skipped
    pub skipped: usize,
}
impl EncodeCounts {
    /// Adds `other` into `self` and zeroes `other`.
    fn drain(&mut self, other: &mut Self) {
        self.written += other.written;
        self.skipped += other.skipped;
        *other = Self::default();
    }
}

/// Opens one group's readers.
fn open(
    group: &[Source],
    n: usize,
    interleaved: bool,
    batch_size: Option<usize>,
) -> Result<Vec<fastx::Reader<BoxedRead>>> {
    let mut readers = group
        .iter()
        .map(|source| {
            match source {
                Source::Stdin => ReaderBuilder::stdin(),
                #[cfg(feature = "gcs")]
                Source::Path(path) if path.starts_with("gs://") => {
                    ReaderBuilder::gcs(path.to_string_lossy().as_ref())
                }
                Source::Path(path) => ReaderBuilder::path(path),
            }
            .build()
            .map_err(IntoBinseqError::into_binseq_error)
        })
        .collect::<Result<Vec<_>>>()?;
    let per_reader = if interleaved { n } else { 1 };
    // paraseq splits interleaved batches into whole records
    let batch = batch_size.map(|b| (b / per_reader).max(1) * per_reader);
    let batch = batch.or((interleaved && n > 2).then(|| paraseq::DEFAULT_MAX_RECORDS / n * n));
    if let Some(batch) = batch {
        for reader in &mut readers {
            reader
                .set_batch_size(batch)
                .map_err(IntoBinseqError::into_binseq_error)?;
        }
    }
    Ok(readers)
}

/// Encodes the records of one or more groups into `encoder`, groups running concurrently.
fn process(
    readers: Vec<fastx::Reader<BoxedRead>>,
    n: usize,
    interleaved: bool,
    encoder: &mut Encoder<'_>,
    threads: usize,
) -> Result<()> {
    use fastx::CollectionType as C;
    let ctype = match (n, interleaved) {
        (1, _) => C::Single,
        (2, true) => C::Interleaved,
        (2, false) => C::Paired,
        (arity, true) => C::InterleavedMulti { arity },
        (arity, false) => C::Multi { arity },
    };
    let collection =
        fastx::Collection::new(readers, ctype).map_err(IntoBinseqError::into_binseq_error)?;
    match ctype {
        C::Single => collection.process_parallel(encoder, threads, None),
        C::Interleaved => collection.process_parallel_interleaved(encoder, threads, None),
        C::Paired => collection.process_parallel_paired(encoder, threads, None),
        C::InterleavedMulti { .. } => {
            collection.process_parallel_multi_interleaved(encoder, threads, None)
        }
        C::Multi { .. } => collection.process_parallel_multi(encoder, threads, None),
    }
    .map_err(IntoBinseqError::into_binseq_error)
}

/// Records read ahead per segment, for lengths and codec decisions
const SAMPLE_RECORDS: usize = 4096;

/// Fills a record set with the reader's first [`SAMPLE_RECORDS`] spots (of `per_reader`
/// records each); give it back with `reload`.
fn peek(reader: &mut fastx::Reader<BoxedRead>, per_reader: usize) -> Result<fastx::RecordSet> {
    let mut rset = reader.new_record_set_with_size(SAMPLE_RECORDS * per_reader);
    rset.fill(reader)
        .map_err(IntoBinseqError::into_binseq_error)?;
    Ok(rset)
}

/// Calls `f` with a record holding one segment per FASTX record.
fn with_record<Rf: Record, T>(records: &[Rf], f: impl FnOnce(SequencingRecord) -> T) -> T {
    // ponytail: two Vecs per record; only the sample and >2-segment paths come here
    let seqs: Vec<_> = records.iter().map(Record::seq).collect();
    let segments: Vec<_> = records
        .iter()
        .zip(&seqs)
        .map(|(rec, seq)| {
            SequencingSegment::new(seq)
                .opt_qual(rec.qual())
                .header(rec.id())
        })
        .collect();
    f(SequencingRecord::from_segments(&segments, None))
}

/// The sequence length of the `n`th record in `rset`.
fn seq_len(rset: &fastx::RecordSet, n: usize) -> Result<usize> {
    let rec = rset
        .iter()
        .nth(n)
        .ok_or(WriteError::EmptyFastxFile)?
        .map_err(IntoBinseqError::into_binseq_error)?;
    Ok(rec.seq().len())
}

/// Parallel encoder implementing `paraseq`'s processor traits
struct Encoder<'a> {
    /// Global writer (shared across threads)
    writer: Arc<Mutex<BinseqWriter<BoxedWrite<'a>>>>,
    /// Thread-local writer buffer
    thread_writer: BinseqWriter<Vec<u8>>,
    /// Whether the output should follow same order as input
    ordered: bool,
    /// Turn of the CBQ block in `thread_writer` this thread still has to compress
    pending: Option<crate::cbq::DeferredTurn>,
    /// This thread's counts since its last batch
    counts: EncodeCounts,
    /// Counts of every finished batch
    totals: Arc<Mutex<EncodeCounts>>,
}
/// paraseq clones each worker from a template; a turn belongs to one thread, so clones start without one.
impl Clone for Encoder<'_> {
    fn clone(&self) -> Self {
        Self {
            writer: Arc::clone(&self.writer),
            thread_writer: self.thread_writer.clone(),
            ordered: self.ordered,
            pending: None,
            counts: EncodeCounts::default(),
            totals: Arc::clone(&self.totals),
        }
    }
}

impl<'a> Encoder<'a> {
    /// Create a new encoder with a global writer
    pub fn new(writer: BinseqWriter<BoxedWrite<'a>>, ordered: bool) -> Result<Self> {
        let thread_writer = writer.new_headless_buffer()?;
        Ok(Self {
            writer: Arc::new(Mutex::new(writer)),
            thread_writer,
            ordered,
            pending: None,
            counts: EncodeCounts::default(),
            totals: Arc::default(),
        })
    }
    /// Pushes a record into the thread-local writer, counting it as written or skipped.
    fn push(&mut self, record: &SequencingRecord) -> paraseq::Result<()> {
        let written = self
            .thread_writer
            .push(*record)
            .map_err(IntoParaseqError::into_paraseq_error)?;
        if written {
            self.counts.written += 1;
        } else {
            self.counts.skipped += 1;
        }
        Ok(())
    }
    /// Finish the stream on the global writer
    pub fn finish(&mut self) -> Result<()> {
        self.writer.lock().finish()?;
        Ok(())
    }
    /// Runs in batch order when ordered, so it only moves records: an ordered CBQ batch
    /// hands its block encoding back to this thread (see `compress_pending`).
    fn flush_batch(&mut self) -> paraseq::Result<()> {
        self.compress_pending()?; // a no-op: on_batch_released did it
        self.totals.lock().drain(&mut self.counts);
        let mut writer = self.writer.lock();
        match (&mut *writer, &mut self.thread_writer) {
            (BinseqWriter::Cbq(w), BinseqWriter::Cbq(t)) if self.ordered => {
                w.ingest_deferred(t).map(|turn| self.pending = turn)
            }
            (w, t) if self.ordered => w.ingest(t),
            (w, t) => w.ingest_completed(t),
        }
        .map_err(IntoParaseqError::into_paraseq_error)
    }
    /// Encodes the block `flush_batch` left this thread, outside the writer's lock and
    /// after the order gate let later batches through, and hands it back to be written in turn.
    fn compress_pending(&mut self) -> paraseq::Result<()> {
        let (Some(turn), BinseqWriter::Cbq(t)) = (self.pending.take(), &mut self.thread_writer)
        else {
            return Ok(());
        };
        t.flush_block()
            .and_then(|()| match &mut *self.writer.lock() {
                BinseqWriter::Cbq(w) => w.submit(turn, t),
                _ => unreachable!("pending turns come from CBQ writers"),
            })
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn complete_thread(&mut self) -> paraseq::Result<()> {
        self.compress_pending()?;
        self.totals.lock().drain(&mut self.counts);
        self.writer
            .lock()
            .ingest(&mut self.thread_writer)
            .map_err(IntoParaseqError::into_paraseq_error)
    }
}

impl<Rf: Record> ParallelProcessor<Rf> for Encoder<'_> {
    fn process_record(&mut self, record: Rf) -> paraseq::Result<()> {
        let seq = record.seq();
        let seq_record = SequencingRecord::new().segment(
            SequencingSegment::new(&seq)
                .opt_qual(record.qual())
                .header(record.id()),
        );
        self.push(&seq_record)
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.flush_batch()
    }

    fn on_batch_released(&mut self) -> paraseq::Result<()> {
        self.compress_pending()
    }

    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.complete_thread()
    }

    fn requires_ordering(&self) -> bool {
        self.ordered
    }
}

impl<Rf: Record> PairedParallelProcessor<Rf> for Encoder<'_> {
    fn process_record_pair(&mut self, record1: Rf, record2: Rf) -> paraseq::Result<()> {
        let sseq = record1.seq();
        let xseq = record2.seq();
        let seq_record = SequencingRecord::new()
            .segment(
                SequencingSegment::new(&sseq)
                    .opt_qual(record1.qual())
                    .header(record1.id()),
            )
            .segment(
                SequencingSegment::new(&xseq)
                    .opt_qual(record2.qual())
                    .header(record2.id()),
            );

        self.push(&seq_record)
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.flush_batch()
    }

    fn on_batch_released(&mut self) -> paraseq::Result<()> {
        self.compress_pending()
    }

    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.complete_thread()
    }

    fn requires_ordering(&self) -> bool {
        self.ordered
    }
}

impl<Rf: Record> MultiParallelProcessor<Rf> for Encoder<'_> {
    fn process_multi_record(&mut self, records: &[Rf]) -> paraseq::Result<()> {
        with_record(records, |record| self.push(&record))
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.flush_batch()
    }

    fn on_batch_released(&mut self) -> paraseq::Result<()> {
        self.compress_pending()
    }

    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.complete_thread()
    }

    fn requires_ordering(&self) -> bool {
        self.ordered
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::write::Format;
    use std::io::Cursor;

    const FASTQ_R1_PATH: &str = "./data/subset_R1.fastq.gz";
    const FASTQ_R2_PATH: &str = "./data/subset_R2.fastq.gz";

    #[test]
    fn test_encoder_builder_construction() {
        let builder = BinseqWriterBuilder::new(Format::Cbq);
        let handle = Box::new(Cursor::new(Vec::new()));
        let encoder_builder = FastxEncoderBuilder::new(builder, handle);

        assert!(encoder_builder.input.is_empty());
        assert_eq!(encoder_builder.threads, 0);
        assert!(!encoder_builder.ordered);
    }

    #[test]
    fn test_encoder_builder_ordered_setter() {
        let builder = BinseqWriterBuilder::new(Format::Cbq);
        let handle = Box::new(Cursor::new(Vec::new()));
        let encoder_builder = FastxEncoderBuilder::new(builder, handle).ordered(false);

        assert!(!encoder_builder.ordered);
    }

    #[test]
    fn test_encoder_builder_input_methods() {
        let builder = BinseqWriterBuilder::new(Format::Cbq);
        let handle = Box::new(Cursor::new(Vec::new()));
        let encoder_builder = FastxEncoderBuilder::new(builder, handle)
            .input("test.fastq")
            .threads(4);

        assert!(
            matches!(encoder_builder.input.as_slice(), [g] if matches!(g.as_slice(), [Source::Path(_)]))
        );
        assert_eq!(encoder_builder.threads, 4);
    }

    #[test]
    fn test_encoder_builder_stdin() {
        let builder = BinseqWriterBuilder::new(Format::Cbq);
        let handle = Box::new(Cursor::new(Vec::new()));
        let encoder_builder = FastxEncoderBuilder::new(builder, handle).input_stdin();

        assert!(
            matches!(encoder_builder.input.as_slice(), [g] if matches!(g.as_slice(), [Source::Stdin]))
        );
    }

    #[test]
    fn test_encoder_builder_single() {
        let builder = BinseqWriterBuilder::new(Format::Cbq);
        let handle = Box::new(Cursor::new(Vec::new()));
        let encoder_builder = FastxEncoderBuilder::new(builder, handle).input(FASTQ_R1_PATH);

        assert!(
            matches!(encoder_builder.input.as_slice(), [g] if matches!(g.as_slice(), [Source::Path(_)]))
        );

        // Run the encoder builder and assert that it is successful
        assert!(encoder_builder.run().is_ok());
    }

    #[test]
    fn test_encoder_builder_paired() {
        let builder = BinseqWriterBuilder::new(Format::Cbq);
        let handle = Box::new(Cursor::new(Vec::new()));
        let encoder_builder =
            FastxEncoderBuilder::new(builder, handle).input_paired(FASTQ_R1_PATH, FASTQ_R2_PATH);

        assert!(matches!(encoder_builder.input.as_slice(), [g] if g.len() == 2));
        assert_eq!(encoder_builder.builder.segments, 2);

        // Run the encoder builder and assert that it is successful
        assert!(encoder_builder.run().is_ok());
    }

    /// The output writer only needs to outlive the `run` call, not be `'static`.
    #[test]
    fn test_encode_fastx_into_borrowed_writer() {
        let mut out = Vec::new();
        BinseqWriterBuilder::new(Format::Cbq)
            .encode_fastx(&mut out)
            .input(FASTQ_R1_PATH)
            .run()
            .unwrap();
        assert!(out.starts_with(crate::cbq::FILE_MAGIC));
    }

    #[derive(Clone, Default)]
    struct HeaderCollector {
        headers: Arc<parking_lot::Mutex<Vec<(u64, String)>>>,
    }
    impl crate::ParallelProcessor for HeaderCollector {
        fn process_record<R: crate::BinseqRecord>(&mut self, record: R) -> crate::Result<()> {
            let header = String::from_utf8_lossy(record.seg_header(0)).into_owned();
            self.headers.lock().push((record.index(), header));
            Ok(())
        }
    }

    type Segments = Vec<(Vec<u8>, Vec<u8>, Vec<u8>)>;
    /// Collects each record's index and every segment's header, sequence and quality.
    #[derive(Clone, Default)]
    struct SegmentCollector(Arc<parking_lot::Mutex<Vec<(u64, Segments)>>>);
    impl crate::ParallelProcessor for SegmentCollector {
        fn process_record<R: crate::BinseqRecord>(&mut self, r: R) -> crate::Result<()> {
            let segments = r
                .segments()
                .map(|s| (s.header().to_vec(), s.seq().to_vec(), s.qual().to_vec()))
                .collect();
            self.0.lock().push((r.index(), segments));
            Ok(())
        }
    }

    /// Encodes a synthetic multi-threaded FASTQ input with `ordered(true)` and confirms
    /// the written BINSEQ records come back out in the same order as the input, even
    /// though multiple threads raced to produce them.
    #[test]
    fn test_encoder_builder_ordered_preserves_record_order() {
        use crate::{BinseqReader, ParallelReader as DecodeReader};
        use std::fmt::Write as _;
        use std::sync::Arc;

        const N_RECORDS: usize = 4_000;
        const SEQ_LEN: usize = 32;

        let mut fastq = String::new();
        for i in 0..N_RECORDS {
            let base = b"ACGT"[i % 4] as char;
            let seq: String = std::iter::repeat_n(base, SEQ_LEN).collect();
            let qual: String = std::iter::repeat_n('F', SEQ_LEN).collect();
            let _ = writeln!(fastq, "@read_{i:06}\n{seq}\n+\n{qual}");
        }
        let temp_dir = tempfile::tempdir().unwrap();

        let input_path = temp_dir.path().join("input.fastq");
        let output_path = temp_dir.path().join("output.cbq");
        std::fs::write(&input_path, &fastq).unwrap();

        let builder = BinseqWriterBuilder::new(Format::Cbq).headers(true);
        let handle = Box::new(std::fs::File::create(&output_path).unwrap());
        let result = FastxEncoderBuilder::new(builder, handle)
            .input(&input_path)
            .threads(4)
            .ordered(true)
            .run();
        assert!(result.is_ok());

        let reader = BinseqReader::new(&output_path).unwrap();
        let processor = HeaderCollector::default();
        let headers = processor.headers.clone();
        reader.process_parallel(processor, 4).unwrap();

        let mut results = Arc::try_unwrap(headers).unwrap().into_inner();
        results.sort_by_key(|(idx, _)| *idx);

        assert_eq!(results.len(), N_RECORDS);
        for (i, (idx, header)) in results.iter().enumerate() {
            assert_eq!(*idx, i as u64);
            assert_eq!(header, &format!("read_{i:06}"));
        }
    }

    /// A FASTQ whose qualities alternate every 1024 records (a paraseq batch) between a
    /// binned regime, where `Auto` picks phrase, and a uniform one, where it picks zstd:
    /// per-thread `Auto` trials would make the codec mix depend on scheduling.
    fn alternating_fastq(n_records: usize, seed: u64) -> String {
        use std::fmt::Write as _;
        let mut state = seed;
        let mut next = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            state >> 33
        };
        let mut out = String::new();
        for i in 0..n_records {
            let seq: String = (0..100)
                .map(|_| b"ACGT"[next() as usize % 4] as char)
                .collect();
            let qual: String = (0..100)
                .map(|_| match ((i / 1024) % 2, next() % 100) {
                    (0, 0..=84) => 'F',
                    (0, 85..=94) => ':',
                    (0, _) => '#',
                    (_, q) => (b'!' + (q % 40) as u8) as char,
                })
                .collect();
            let _ = writeln!(out, "@read_{i:06}:{seed}\n{seq}\n+\n{qual}");
        }
        out
    }

    /// Ordered output (CBQ single and paired, VBQ) is byte-identical for 1, 2 and 8 threads, keeps
    /// input order across many small blocks, and codes quality as decided up front.
    #[test]
    fn test_ordered_output_is_thread_count_independent() {
        use crate::cbq::{Attribute, Codec, Reader};
        use crate::{BinseqReader, ParallelReader as DecodeReader};

        const N_RECORDS: usize = 20_000;
        let dir = tempfile::tempdir().unwrap();
        let (r1, r2) = (dir.path().join("r1.fq"), dir.path().join("r2.fq"));
        std::fs::write(&r1, alternating_fastq(N_RECORDS, 1)).unwrap();
        std::fs::write(&r2, alternating_fastq(N_RECORDS, 2)).unwrap();

        let encode = |format: Format, paired: bool, threads: usize| {
            let mut out = Vec::new();
            let encoder = BinseqWriterBuilder::new(format)
                .quality(true)
                .headers(true)
                .block_size(32 * 1024)
                .encode_fastx(&mut out);
            if paired {
                encoder.input_paired(&r1, &r2)
            } else {
                encoder.input(&r1)
            }
            .threads(threads)
            .ordered(true)
            .run()
            .unwrap();
            out
        };

        for (format, paired) in [
            (Format::Cbq, false),
            (Format::Cbq, true),
            (Format::Vbq, false),
        ] {
            let reference = encode(format, paired, 1);
            for threads in [2, 8] {
                assert!(
                    encode(format, paired, threads) == reference,
                    "{format:?} paired={paired} threads={threads}"
                );
            }

            if format == Format::Cbq {
                // the first batch is binned, so every block (uniform ones too) is phrase-coded
                let mut reader = Reader::new(Cursor::new(&reference)).unwrap();
                let mut n_blocks = 0;
                while let Some(block) = reader.next_block().unwrap() {
                    let codec = block
                        .header()
                        .get(Attribute::Quality)
                        .unwrap()
                        .codec()
                        .unwrap();
                    assert_eq!(codec, Codec::Phrase);
                    n_blocks += 1;
                }
                assert!(n_blocks > 50, "{n_blocks} blocks");
            }

            let path = dir.path().join(format!("out{}", format.extension()));
            std::fs::write(&path, &reference).unwrap();
            let processor = HeaderCollector::default();
            let headers = processor.headers.clone();
            BinseqReader::new(&path)
                .unwrap()
                .process_parallel(processor, 1)
                .unwrap();
            let mut results = headers.lock().clone();
            results.sort();
            assert_eq!(results.len(), N_RECORDS);
            for (i, (idx, header)) in results.iter().enumerate() {
                assert_eq!(*idx, i as u64);
                assert_eq!(header, &format!("read_{i:06}:1"));
            }
        }
    }

    /// Paired groups encode in group order, byte-identically for any thread count, and
    /// read back as the groups' records one after another.
    #[test]
    fn test_input_groups_concatenate_in_order() {
        use crate::{BinseqReader, ParallelReader as DecodeReader};

        const N_RECORDS: usize = 3_000;
        let dir = tempfile::tempdir().unwrap();
        let groups: Vec<[std::path::PathBuf; 2]> = (0..3)
            .map(|g| {
                [1, 2].map(|mate| {
                    let path = dir.path().join(format!("g{g}_R{mate}.fq"));
                    std::fs::write(&path, alternating_fastq(N_RECORDS, g * 10 + mate)).unwrap();
                    path
                })
            })
            .collect();
        let encode = |threads| {
            let mut out = Vec::new();
            BinseqWriterBuilder::new(Format::Cbq)
                .quality(true)
                .headers(true)
                .encode_fastx(&mut out)
                .input_groups(&groups)
                .threads(threads)
                .ordered(true)
                .run()
                .unwrap();
            out
        };
        let reference = encode(1);
        assert!(encode(8) == reference);

        let path = dir.path().join("out.cbq");
        std::fs::write(&path, &reference).unwrap();
        let processor = SegmentCollector::default();
        let records = processor.0.clone();
        BinseqReader::new(&path)
            .unwrap()
            .process_parallel(processor, 4)
            .unwrap();
        let mut records = records.lock().clone();
        records.sort_by_key(|(idx, _)| *idx);
        assert_eq!(records.len(), 3 * N_RECORDS);
        for (i, (idx, segments)) in records.iter().enumerate() {
            assert_eq!(*idx, i as u64);
            let (g, r) = (i / N_RECORDS, i % N_RECORDS);
            for (mate, (header, ..)) in segments.iter().enumerate() {
                let seed = g * 10 + mate + 1;
                assert_eq!(header, format!("read_{r:06}:{seed}").as_bytes());
            }
        }
    }

    /// FASTA turns quality off; mixing formats or group sizes is refused.
    #[test]
    fn test_input_groups_formats_and_sizes() {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("a.fa");
        let fq = dir.path().join("a.fq");
        std::fs::write(&fa, ">a\nACGT\n>b\nGGCC\n").unwrap();
        std::fs::write(&fq, "@a\nACGT\n+\nFFFF\n").unwrap();
        let encode = |groups: &[&[&std::path::PathBuf]]| {
            BinseqWriterBuilder::new(Format::Cbq)
                .quality(true)
                .encode_fastx(Vec::new())
                .input_groups(groups.iter().copied())
                .run()
        };
        encode(&[&[&fa], &[&fa]]).unwrap();
        assert!(matches!(
            encode(&[&[&fa], &[&fq]]),
            Err(crate::Error::WriteError(WriteError::MixedFastxFormats))
        ));
        // group 0's files don't exist: the size check must fire before anything opens
        let missing = dir.path().join("missing.fq");
        assert!(matches!(
            encode(&[&[&missing, &missing], &[&fq]]),
            Err(crate::Error::WriteError(WriteError::InputGroupSize {
                group: 1,
                expected: 2,
                found: 1
            }))
        ));
    }

    /// `run` counts written and skipped records, across groups and with tiny batches.
    #[test]
    fn test_run_counts() {
        let dir = tempfile::tempdir().unwrap();
        let fq = dir.path().join("a.fq");
        // the N record is skipped by BQ's IgnoreSequence policy
        std::fs::write(
            &fq,
            "@a\nACGT\n+\nFFFF\n@b\nACNT\n+\nFFFF\n@c\nGGCC\n+\nFFFF\n",
        )
        .unwrap();
        let counts = BinseqWriterBuilder::new(Format::Bq)
            .policy(crate::Policy::IgnoreSequence)
            .encode_fastx(Vec::new())
            .input_groups([[&fq], [&fq]])
            .batch_size(1)
            .threads(2)
            .run()
            .unwrap();
        assert_eq!(
            counts,
            EncodeCounts {
                written: 4,
                skipped: 2
            }
        );
    }

    /// Three FASTQ files and one file with the three interleaved encode the same records
    /// (block boundaries follow paraseq's batches, so the bytes differ), and every segment
    /// reads back in order. BQ and VBQ refuse three segments.
    #[test]
    fn test_three_inputs_match_interleaved() {
        use crate::{BinseqReader, ParallelReader as DecodeReader};

        const N_RECORDS: usize = 3_000;
        let dir = tempfile::tempdir().unwrap();
        let fastqs: Vec<String> = (1..=3)
            .map(|seed| alternating_fastq(N_RECORDS, seed))
            .collect();
        let paths: Vec<_> = (0..3)
            .map(|i| dir.path().join(format!("r{i}.fq")))
            .collect();
        for (path, fastq) in paths.iter().zip(&fastqs) {
            std::fs::write(path, fastq).unwrap();
        }
        let mut interleaved = String::new();
        let lines: Vec<Vec<&str>> = fastqs.iter().map(|f| f.lines().collect()).collect();
        for i in 0..N_RECORDS {
            for file in &lines {
                for line in &file[i * 4..i * 4 + 4] {
                    interleaved.push_str(line);
                    interleaved.push('\n');
                }
            }
        }
        let interleaved_path = dir.path().join("interleaved.fq");
        std::fs::write(&interleaved_path, interleaved).unwrap();

        let builder = || {
            BinseqWriterBuilder::new(Format::Cbq)
                .quality(true)
                .headers(true)
                .block_size(32 * 1024)
                .metadata("segment.0", "R1")
                .metadata("segment.1", "R2")
                .metadata("segment.2", "I1")
        };
        let encode_multi = |threads| {
            let mut out = Vec::new();
            builder()
                .encode_fastx(&mut out)
                .inputs(&paths)
                .threads(threads)
                .ordered(true)
                .run()
                .unwrap();
            out
        };
        let multi = encode_multi(4);
        assert!(
            multi == encode_multi(1),
            "ordered output depends on threads"
        );
        let mut single = Vec::new();
        builder()
            .segments(3)
            .encode_fastx(&mut single)
            .input(&interleaved_path)
            .threads(4)
            .ordered(true)
            .run()
            .unwrap();
        let decode = |bytes: &[u8]| {
            let out = dir.path().join("out.cbq");
            std::fs::write(&out, bytes).unwrap();
            let reader = BinseqReader::new(&out).unwrap();
            assert_eq!(reader.num_segments(), 3);
            let names: Vec<_> = reader.metadata().unwrap().iter().map(|(_, v)| v).collect();
            assert_eq!(names, ["R1", "R2", "I1"]);
            let collect = SegmentCollector::default();
            reader.process_parallel(collect.clone(), 4).unwrap();
            let mut got = collect.0.lock().clone();
            got.sort();
            got
        };
        let got = decode(&multi);
        assert!(
            got == decode(&single),
            "multi-file and interleaved records differ"
        );
        assert_eq!(got.len(), N_RECORDS);
        for (i, (idx, segments)) in got.iter().enumerate() {
            assert_eq!(*idx, i as u64);
            for (seed, (header, seq, qual)) in (1..=3).zip(segments) {
                let rec = &lines[seed - 1][i * 4..i * 4 + 4];
                assert_eq!(header, format!("read_{i:06}:{seed}").as_bytes());
                assert_eq!(seq, rec[1].as_bytes());
                assert_eq!(qual, rec[3].as_bytes());
            }
        }

        for format in [Format::Bq, Format::Vbq] {
            let err = BinseqWriterBuilder::new(format)
                .encode_fastx(Vec::new())
                .inputs(&paths)
                .run()
                .unwrap_err();
            assert!(
                err.to_string().contains("at most 2 segments"),
                "{format:?}: {err}"
            );
        }
    }

    /// Only CBQ stores metadata, and a repeated key fails at build.
    #[test]
    fn test_metadata_builder_errors() {
        for format in [Format::Bq, Format::Vbq] {
            let err = BinseqWriterBuilder::new(format)
                .slen(4)
                .metadata("a", "b")
                .build(Vec::new())
                .err()
                .unwrap();
            assert!(
                err.to_string().contains("cannot store metadata"),
                "{format:?}: {err}"
            );
        }
        let duplicate = BinseqWriterBuilder::new(Format::Cbq)
            .metadata("a", "1")
            .metadata("a", "2")
            .build(Vec::new());
        assert!(duplicate.is_err());
    }
}
