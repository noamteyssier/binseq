//! Encode FASTQ to CBQ, one input file per segment (R1, R2, index reads...).
//! FASTA and gzip-compressed inputs work too.
//!
//! ```sh
//! cargo run --example encode_fastx -F paraseq        # data/subset_R{1,2}.fastq.gz
//! cargo run --example encode_fastx -F paraseq -- reads.fastq
//! ```

use std::fs::File;

use binseq::write::{BinseqWriterBuilder, Format};
use binseq::{BinseqReader, Result};

fn main() -> Result<()> {
    let mut inputs: Vec<String> = std::env::args().skip(1).collect();
    if inputs.is_empty() {
        inputs = vec![
            "data/subset_R1.fastq.gz".into(),
            "data/subset_R2.fastq.gz".into(),
        ];
    }
    let path = std::env::temp_dir().join("binseq-encoded.cbq");

    BinseqWriterBuilder::new(Format::Cbq)
        .quality(true)
        .headers(true)
        .encode_fastx(File::create(&path)?)
        .inputs(&inputs) // sets the segment count to the number of files
        .threads(0) // all available cores
        .run()?;

    let reader = BinseqReader::new(&path)?;
    println!(
        "{} -> {} ({:?} records, {} segments, {} bytes)",
        inputs.join(" + "),
        path.display(),
        reader.num_records()?,
        reader.num_segments(),
        std::fs::metadata(&path)?.len(),
    );
    Ok(())
}
