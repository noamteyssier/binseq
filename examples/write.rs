//! Write a CBQ file with three segments per record (R1, R2 and an index read) and a
//! metadata section, then open it again to check what was stored.
//!
//! ```sh
//! cargo run --example write
//! ```

use std::fs::File;
use std::io::BufWriter;

use binseq::write::{BinseqWriterBuilder, Format};
use binseq::{BinseqReader, Result, SequencingRecord, SequencingSegment};

fn main() -> Result<()> {
    let path = std::env::temp_dir().join("binseq-example.cbq");

    let mut writer = BinseqWriterBuilder::new(Format::Cbq)
        .segments(3)
        .quality(true)
        .headers(true)
        // free-form key-value strings; the library gives no key a special meaning
        .metadata("segments", "R1,R2,I1")
        .metadata("sample", "demo")
        .build(BufWriter::new(File::create(&path)?))?;

    let r1 = b"ACGTNACGTACGTACGTACGTACGTACGTACG"; // N is stored losslessly
    let r2 = b"TTGCAACGTTGCAACGTTGCAACG";
    let i1 = b"ACGTACGT";
    for i in 0..1000 {
        let name = format!("read.{i}");
        let record = SequencingRecord::new()
            .segment(
                SequencingSegment::new(r1)
                    .qual(&[b'I'; 32])
                    .header(name.as_bytes()),
            )
            .segment(
                SequencingSegment::new(r2)
                    .qual(&[b'I'; 24])
                    .header(name.as_bytes()),
            )
            .segment(
                SequencingSegment::new(i1)
                    .qual(&[b'I'; 8])
                    .header(name.as_bytes()),
            );
        writer.push(record)?;
    }
    writer.finish()?; // writes the last block and the index

    let reader = BinseqReader::new(&path)?;
    println!("wrote {}", path.display());
    println!("records:  {:?}", reader.num_records()?);
    println!("segments: {}", reader.num_segments());
    if let Some(metadata) = reader.metadata() {
        for (key, value) in metadata.iter() {
            println!("metadata: {key} = {value}");
        }
    }
    Ok(())
}
