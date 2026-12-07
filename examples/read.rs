//! Read any BINSEQ file (CBQ, VBQ or BQ) in parallel: count records and bases per
//! segment, over the whole file and then over a range of records.
//!
//! ```sh
//! cargo run --example read                       # data/subset.cbq
//! cargo run --example read -- data/subset.vbq
//! ```

use std::sync::{Arc, Mutex};

use binseq::Result;
use binseq::prelude::*;

/// Each thread gets a clone: it counts into its own fields and adds them to the
/// shared total after every batch.
#[derive(Clone, Default)]
struct Counter {
    records: usize,
    bases: Vec<usize>, // one entry per segment
    total: Arc<Mutex<(usize, Vec<usize>)>>,
}

impl ParallelProcessor for Counter {
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> Result<()> {
        self.records += 1;
        self.bases.resize(record.num_segments(), 0);
        for segment in record.segments() {
            self.bases[segment.index()] += segment.len();
        }
        Ok(())
    }

    fn on_batch_complete(&mut self) -> Result<()> {
        let mut total = self.total.lock().unwrap();
        total.0 += self.records;
        total.1.resize(self.bases.len(), 0);
        for (sum, n) in total.1.iter_mut().zip(&self.bases) {
            *sum += n;
        }
        self.records = 0;
        self.bases.fill(0);
        Ok(())
    }
}

fn main() -> Result<()> {
    let path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "data/subset.cbq".into());

    let reader = BinseqReader::new(&path)?;
    println!("{path}: {} segments per record", reader.num_segments());
    // only CBQ stores metadata
    if let Some(metadata) = reader.metadata() {
        for (key, value) in metadata.iter() {
            println!("metadata: {key} = {value}");
        }
    }

    // every record, on all cores (0 threads = all available)
    let counter = Counter::default();
    reader.process_parallel(counter.clone(), 0)?;
    let (records, bases) = &*counter.total.lock().unwrap();
    println!("all records:   {records} records, bases per segment {bases:?}");

    // the second half only; a reader is consumed by processing, so open it again
    let reader = BinseqReader::new(&path)?;
    let n = reader
        .num_records()?
        .expect("a file knows its record count");
    let counter = Counter::default();
    reader.process_parallel_range(counter.clone(), 0, n / 2..n)?;
    let (records, bases) = &*counter.total.lock().unwrap();
    println!(
        "records {}..{n}: {records} records, bases per segment {bases:?}",
        n / 2
    );
    Ok(())
}
