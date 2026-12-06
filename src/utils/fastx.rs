//! Parallel encoding of FASTX (FASTA/FASTQ) files into BINSEQ formats via `paraseq`.

use std::{
    io::{Read, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

use paraseq::{
    ReaderBuilder, Record, fastx,
    prelude::{IntoParaseqError, PairedParallelProcessor, ParallelProcessor, ParallelReader},
};
use parking_lot::Mutex;

use crate::{
    BinseqWriter, BinseqWriterBuilder, IntoBinseqError, Result, SequencingRecord,
    SequencingSegment, error::WriteError,
};

type BoxedRead = Box<dyn Read + Send>;
type BoxedWrite<'a> = Box<dyn Write + Send + 'a>;

/// Input source for FASTX encoding
#[derive(Debug, Clone)]
enum FastxInput {
    /// Read from stdin
    Stdin,
    /// Read from a single file
    Single(PathBuf),
    /// Read from paired files (R1, R2)
    Paired(PathBuf, PathBuf),
}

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
    input: Option<FastxInput>,
    ordered: bool,
    threads: usize,
}

impl<'a> FastxEncoderBuilder<'a> {
    /// Create a new encoder builder
    pub(crate) fn new(builder: BinseqWriterBuilder, output: BoxedWrite<'a>) -> Self {
        Self {
            builder,
            output,
            input: None,
            threads: 0,     // 0 means use all available cores
            ordered: false, // default to unordered for speed
        }
    }

    /// Read from a single FASTX file
    #[must_use]
    pub fn input<P: AsRef<Path>>(mut self, path: P) -> Self {
        self.input = Some(FastxInput::Single(path.as_ref().to_path_buf()));
        self
    }

    /// Read from stdin
    #[must_use]
    pub fn input_stdin(mut self) -> Self {
        self.input = Some(FastxInput::Stdin);
        self
    }

    /// Read from paired FASTX files (R1, R2); sets the writer to paired mode
    #[must_use]
    pub fn input_paired<P: AsRef<Path>>(mut self, r1: P, r2: P) -> Self {
        self.input = Some(FastxInput::Paired(
            r1.as_ref().to_path_buf(),
            r2.as_ref().to_path_buf(),
        ));
        // Automatically set paired mode
        self.builder = self.builder.paired(true);
        self
    }

    /// Set the number of threads for parallel processing (0: all available cores)
    #[must_use]
    pub fn threads(mut self, n: usize) -> Self {
        self.threads = n;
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
    pub fn run(mut self) -> Result<()> {
        let build =
            |builder: ReaderBuilder| builder.build().map_err(IntoBinseqError::into_binseq_error);
        let (mut r1, mut r2) = match self.input {
            Some(FastxInput::Single(path)) => (build(ReaderBuilder::path(path))?, None),
            Some(FastxInput::Stdin) => (build(ReaderBuilder::stdin())?, None),
            Some(FastxInput::Paired(path1, path2)) => (
                build(ReaderBuilder::path(path1))?,
                Some(build(ReaderBuilder::path(path2))?),
            ),
            None => return Err(WriteError::MissingInput.into()),
        };

        // Read ahead the first batch of records, for lengths and codec decisions.
        let mut s1 = peek(&mut r1)?;
        let mut s2 = r2.as_mut().map(peek).transpose()?;
        let (slen, xlen) = match &s2 {
            Some(s2) => (seq_len(&s1, 0)?, seq_len(s2, 0)?),
            // Only probe for an extended length when the writer is configured
            // as paired (i.e. the single input is interleaved); otherwise a
            // second read's length would mark fixed-length formats as paired.
            None if self.builder.paired => (seq_len(&s1, 0)?, seq_len(&s1, 1)?),
            None => (seq_len(&s1, 0)?, 0),
        };
        self.builder = self.builder.slen(slen as u32).xlen(xlen as u32);

        let mut writer = self.builder.build(self.output)?;
        let paired = writer.is_paired();
        if let BinseqWriter::Cbq(w) = &mut writer {
            let mut it1 = s1.iter();
            let mut it2 = s2.as_ref().map(|s2| s2.iter());
            while let Some(rec1) = it1.next() {
                let rec1 = rec1.map_err(IntoBinseqError::into_binseq_error)?;
                let rec2 = match &mut it2 {
                    Some(it2) => it2.next(),
                    None if paired => it1.next(),
                    None => None,
                }
                .transpose()
                .map_err(IntoBinseqError::into_binseq_error)?;
                if paired && rec2.is_none() {
                    break;
                }
                let (sseq, xseq) = (rec1.seq(), rec2.as_ref().map(Record::seq));
                let s = SequencingSegment {
                    seq: &sseq,
                    qual: rec1.qual(),
                    header: Some(rec1.id()),
                };
                let x = (xseq.as_deref().zip(rec2.as_ref())).map(|(seq, r)| SequencingSegment {
                    seq,
                    qual: r.qual(),
                    header: Some(r.id()),
                });
                let segments = [s, x.unwrap_or_default()];
                let record = SequencingRecord::new(&segments[..=usize::from(x.is_some())], None);
                if !w.push_sample(record)? {
                    break;
                }
            }
            w.settle_codec_policies()?;
        }
        r1.reload(&mut s1)
            .map_err(IntoBinseqError::into_binseq_error)?;
        if let (Some(r2), Some(s2)) = (r2.as_mut(), s2.as_mut()) {
            r2.reload(s2).map_err(IntoBinseqError::into_binseq_error)?;
        }

        let mut encoder = Encoder::new(writer, self.ordered)?;
        match (paired, r2) {
            (true, Some(r2)) => r1.process_parallel_paired(r2, &mut encoder, self.threads),
            (true, None) => r1.process_parallel_interleaved(&mut encoder, self.threads),
            (false, _) => r1.process_parallel(&mut encoder, self.threads),
        }
        .map_err(IntoBinseqError::into_binseq_error)?;
        encoder.finish()?;

        Ok(())
    }
}

/// Fills a record set with the reader's first batch; give it back with `reload`.
fn peek(reader: &mut fastx::Reader<BoxedRead>) -> Result<fastx::RecordSet> {
    let mut rset = reader.new_record_set();
    rset.fill(reader)
        .map_err(IntoBinseqError::into_binseq_error)?;
    Ok(rset)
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
#[derive(Clone)]
struct Encoder<'a> {
    /// Global writer (shared across threads)
    writer: Arc<Mutex<BinseqWriter<BoxedWrite<'a>>>>,
    /// Thread-local writer buffer
    thread_writer: BinseqWriter<Vec<u8>>,
    /// Whether the output should follow same order as input
    ordered: bool,
}

impl<'a> Encoder<'a> {
    /// Create a new encoder with a global writer
    pub fn new(writer: BinseqWriter<BoxedWrite<'a>>, ordered: bool) -> Result<Self> {
        let thread_writer = writer.new_headless_buffer()?;
        Ok(Self {
            writer: Arc::new(Mutex::new(writer)),
            thread_writer,
            ordered,
        })
    }
    /// Finish the stream on the global writer
    pub fn finish(&mut self) -> Result<()> {
        self.writer.lock().finish()?;
        Ok(())
    }
    fn flush_batch(&mut self) -> paraseq::Result<()> {
        let mut writer = self.writer.lock();
        if self.ordered {
            // can't take full advantage of parallelism if we have to order the output
            writer.ingest(&mut self.thread_writer)
        } else {
            writer.ingest_completed(&mut self.thread_writer)
        }
        .map_err(IntoParaseqError::into_paraseq_error)
    }
}

impl<Rf: Record> ParallelProcessor<Rf> for Encoder<'_> {
    fn process_record(&mut self, record: Rf) -> paraseq::Result<()> {
        let seq = record.seq();
        let segments = [SequencingSegment {
            seq: &seq,
            qual: record.qual(),
            header: Some(record.id()),
        }];
        let seq_record = SequencingRecord::new(&segments, None);
        self.thread_writer
            .push(seq_record)
            .map_err(IntoParaseqError::into_paraseq_error)?;
        Ok(())
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.flush_batch()
    }

    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.writer
            .lock()
            .ingest(&mut self.thread_writer)
            .map_err(IntoParaseqError::into_paraseq_error)?;
        Ok(())
    }

    fn requires_ordering(&self) -> bool {
        self.ordered
    }
}

impl<Rf: Record> PairedParallelProcessor<Rf> for Encoder<'_> {
    fn process_record_pair(&mut self, record1: Rf, record2: Rf) -> paraseq::Result<()> {
        let sseq = record1.seq();
        let xseq = record2.seq();
        let segments = [
            SequencingSegment {
                seq: &sseq,
                qual: record1.qual(),
                header: Some(record1.id()),
            },
            SequencingSegment {
                seq: &xseq,
                qual: record2.qual(),
                header: Some(record2.id()),
            },
        ];
        let seq_record = SequencingRecord::new(&segments, None);

        self.thread_writer
            .push(seq_record)
            .map_err(IntoParaseqError::into_paraseq_error)?;
        Ok(())
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.flush_batch()
    }

    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.writer
            .lock()
            .ingest(&mut self.thread_writer)
            .map_err(IntoParaseqError::into_paraseq_error)?;
        Ok(())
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

        assert!(encoder_builder.input.is_none());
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

        assert!(matches!(encoder_builder.input, Some(FastxInput::Single(_))));
        assert_eq!(encoder_builder.threads, 4);
    }

    #[test]
    fn test_encoder_builder_stdin() {
        let builder = BinseqWriterBuilder::new(Format::Cbq);
        let handle = Box::new(Cursor::new(Vec::new()));
        let encoder_builder = FastxEncoderBuilder::new(builder, handle).input_stdin();

        assert!(matches!(encoder_builder.input, Some(FastxInput::Stdin)));
    }

    #[test]
    fn test_encoder_builder_single() {
        let builder = BinseqWriterBuilder::new(Format::Cbq);
        let handle = Box::new(Cursor::new(Vec::new()));
        let encoder_builder = FastxEncoderBuilder::new(builder, handle).input(FASTQ_R1_PATH);

        assert!(matches!(encoder_builder.input, Some(FastxInput::Single(_))));

        // Run the encoder builder and assert that it is successful
        assert!(encoder_builder.run().is_ok());
    }

    #[test]
    fn test_encoder_builder_paired() {
        let builder = BinseqWriterBuilder::new(Format::Cbq);
        let handle = Box::new(Cursor::new(Vec::new()));
        let encoder_builder =
            FastxEncoderBuilder::new(builder, handle).input_paired(FASTQ_R1_PATH, FASTQ_R2_PATH);

        assert!(matches!(
            encoder_builder.input,
            Some(FastxInput::Paired(_, _))
        ));
        // Should automatically set paired mode
        assert!(encoder_builder.builder.paired);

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
}
