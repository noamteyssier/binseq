//! Read CBQ from a stream (a pipe here; stdin or a socket work the same way) while
//! another thread is still writing it.
//!
//! ```sh
//! cargo run --example stream
//! ```

use std::io::BufWriter;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use binseq::prelude::*;
use binseq::write::{BinseqWriterBuilder, Format};
use binseq::{Result, SequencingRecord, SequencingSegment};

#[derive(Clone, Default)]
struct Count(Arc<AtomicUsize>);

impl ParallelProcessor for Count {
    fn process_record<R: BinseqRecord>(&mut self, _record: R) -> Result<()> {
        self.0.fetch_add(1, Ordering::Relaxed);
        Ok(())
    }
}

fn main() -> Result<()> {
    let (pipe_out, pipe_in) = std::io::pipe()?;

    let producer = thread::spawn(move || -> Result<()> {
        let mut writer = BinseqWriterBuilder::new(Format::Cbq).build(BufWriter::new(pipe_in))?;
        for _ in 0..100_000 {
            writer
                .push(SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGT")))?;
        }
        writer.finish() // dropping the writer closes the pipe: the reader sees the end
    });

    // the format is detected from the stream's first bytes; only CBQ can be streamed
    let reader = BinseqReader::from_reader(pipe_out)?;
    println!("records known up front: {:?}", reader.num_records()?); // None for a stream
    let count = Count::default();
    reader.process_parallel(count.clone(), 0)?;
    producer.join().expect("writer thread panicked")?;

    println!("records read: {}", count.0.load(Ordering::Relaxed));
    Ok(())
}
