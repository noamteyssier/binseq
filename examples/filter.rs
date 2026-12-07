//! Filter a BINSEQ file in parallel into a new CBQ file: keep the records whose first
//! segment contains a sequence (an adapter, a barcode...).
//!
//! Each thread decodes, filters and compresses its own records into a private
//! in-memory writer; the shared output only appends finished blocks, so the work
//! scales with threads instead of waiting on one lock. Records are not kept in input
//! order.
//!
//! ```sh
//! cargo run --example filter                        # ACGTACGT in data/subset.cbq
//! cargo run --example filter -- data/subset.vbq GATTACA
//! ```

use std::fs::File;
use std::io::BufWriter;
use std::sync::{Arc, Mutex};

use binseq::prelude::*;
use binseq::write::{BinseqWriterBuilder, Format};
use binseq::{BinseqWriter, Result};

/// Cloned once per thread: `pattern`, `local` and `kept` are the thread's own,
/// `output` is shared.
#[derive(Clone)]
struct Filter {
    pattern: Vec<u8>,
    local: BinseqWriter<Vec<u8>>,
    kept: usize,
    output: Arc<Mutex<(BinseqWriter<BufWriter<File>>, usize)>>,
}

impl ParallelProcessor for Filter {
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> Result<()> {
        let r1 = record.seg_seq(0);
        if !r1.windows(self.pattern.len()).any(|w| w == self.pattern) {
            return Ok(());
        }
        // copy every segment of the record, not just the one we matched on
        let segments: Vec<_> = record
            .segments()
            .map(|s| {
                SequencingSegment::new(s.seq())
                    .qual(s.qual())
                    .header(s.header())
            })
            .collect();
        self.local
            .push(SequencingRecord::from_segments(&segments, record.flag()))?;
        self.kept += 1;
        Ok(())
    }

    /// Runs after each batch of records: hand this thread's output to the shared writer.
    fn on_batch_complete(&mut self) -> Result<()> {
        let mut output = self.output.lock().unwrap();
        output.0.ingest(&mut self.local)?;
        output.1 += self.kept;
        self.kept = 0;
        Ok(())
    }
}

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let input = args.next().unwrap_or_else(|| "data/subset.cbq".into());
    let pattern = args.next().unwrap_or_else(|| "ACGTACGT".into());
    let path = std::env::temp_dir().join("binseq-filtered.cbq");

    let reader = BinseqReader::new(&input)?;
    // inputs without qualities or headers (BQ) get default scores and the record index
    let writer = BinseqWriterBuilder::new(Format::Cbq)
        .segments(u8::try_from(reader.num_segments()).expect("at most 255 segments"))
        .quality(true)
        .headers(true)
        .build(BufWriter::new(File::create(&path)?))?;

    let filter = Filter {
        pattern: pattern.into_bytes(),
        local: writer.new_headless_buffer()?, // same settings, no file header
        kept: 0,
        output: Arc::new(Mutex::new((writer, 0))),
    };
    let start = std::time::Instant::now();
    reader.process_parallel(filter.clone(), 0)?; // 0 threads = all available

    let (writer, kept) = &mut *filter.output.lock().unwrap();
    writer.finish()?;
    println!(
        "kept {kept} of {:?} records from {input} in {:.1?} -> {}",
        BinseqReader::new(&input)?.num_records()?,
        start.elapsed(),
        path.display(),
    );
    Ok(())
}
