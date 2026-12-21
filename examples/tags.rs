//! Write paired CBQ records carrying SAM-style tags (a cell barcode, a UMI, an edit
//! distance, ...), then read them back in parallel: look tags up by key, walk every tag
//! of a record, copy some of them, and check each record's tags came back byte for byte.
//!
//! BAM stores tags in the same encoding, so a BAM record's tags need no conversion. With
//! `noodles`, for example, pass `bam_record.data().as_bytes()` to `SequencingRecord::tags`.
//!
//! ```sh
//! cargo run --example tags
//! ```

use std::fs::File;
use std::io::BufWriter;
use std::sync::{Arc, Mutex};

use binseq::prelude::*;
use binseq::write::{BinseqWriterBuilder, Format};
use binseq::{Result, SequencingRecord, SequencingSegment, TagBuf, TagValue, Tags};

const BARCODES: [&[u8]; 3] = [
    b"AAACCCAAGAAACACT",
    b"AAACCCAAGAAACCAT",
    b"TTTGTTGTCTTTGCAT",
];

/// The tags of record `i`, as the writer stores them and the reader expects them.
fn tags_for(i: u64, tags: &mut TagBuf) {
    tags.clear();
    tags.push_str(b"CB", BARCODES[i as usize % BARCODES.len()])
        .push_str(b"UB", format!("UMI{:06}", i % 500).as_bytes())
        .push_int(b"NM", (i % 4).cast_signed()); // stored as the smallest type that fits (here `C`)
    if i.is_multiple_of(10) {
        // a record may carry tags the others do not
        tags.push_char(b"XT", b'U')
            .push_float(b"XS", 0.5)
            .push_array(b"ZP", &[1u16, 2, 3]);
    }
}

/// Each thread gets a clone: counts reads per barcode into the shared total.
#[derive(Clone, Default)]
struct Barcodes {
    expected: TagBuf,
    counts: Arc<Mutex<[usize; BARCODES.len()]>>,
}

impl ParallelProcessor for Barcodes {
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> Result<()> {
        let tags = record.tags();

        // tags come back exactly as they were written
        tags_for(record.index(), &mut self.expected);
        assert_eq!(tags.as_bytes(), self.expected.as_bytes());

        // look one tag up by key
        let Some(TagValue::String(cb)) = tags.get(b"CB") else {
            panic!("record {} has no CB", record.index());
        };
        let i = BARCODES
            .iter()
            .position(|b| b == &cb)
            .expect("a known barcode");
        self.counts.lock().unwrap()[i] += 1;

        // or walk all of them
        if record.index() == 0 {
            for tag in &tags {
                let value = match tag.value {
                    TagValue::Char(c) => (c as char).to_string(),
                    TagValue::Int(n) => n.to_string(),
                    TagValue::Float(x) => x.to_string(),
                    TagValue::String(s) | TagValue::Hex(s) => String::from_utf8_lossy(s).into(),
                    TagValue::Array(a) => format!("{:?}", a.iter().collect::<Vec<_>>()),
                };
                println!("record 0: {} = {value}", String::from_utf8_lossy(&tag.key));
            }

            // or copy them exactly as stored, here all but the UMI
            let mut kept = Vec::new();
            for tag in &tags {
                if tag.key != *b"UB" {
                    kept.extend_from_slice(tag.as_bytes());
                }
            }
            let kept = Tags::parse(&kept)?; // ready for `SequencingRecord::tags`
            assert_eq!(kept.get(b"UB"), None);
            assert_eq!(kept.iter().count(), tags.iter().count() - 1);
        }
        Ok(())
    }
}

fn main() -> Result<()> {
    let path = std::env::temp_dir().join("binseq-tags-example.cbq");

    // nothing to enable: a block gets a tags column when any of its records has tags
    let mut writer = BinseqWriterBuilder::new(Format::Cbq)
        .segments(2)
        .quality(true)
        .build(BufWriter::new(File::create(&path)?))?;

    let (r1, r2) = (
        b"ACGTACGTACGTACGTACGTACGTACGTACGT",
        b"TTGCAACGTTGCAACGTTGCAACG",
    );
    let mut tags = TagBuf::new(); // reused for every record
    for i in 0..10_000 {
        tags_for(i, &mut tags);
        let record = SequencingRecord::new()
            .segment(SequencingSegment::new(r1).qual(&[b'I'; 32]))
            .segment(SequencingSegment::new(r2).qual(&[b'I'; 24]))
            .tags(tags.as_bytes()); // or a BAM record's aux bytes, as they are
        writer.push(record)?;
    }
    writer.finish()?;

    let barcodes = Barcodes::default();
    BinseqReader::new(&path)?.process_parallel(barcodes.clone(), 0)?;
    let counts = *barcodes.counts.lock().unwrap();
    for (cb, n) in BARCODES.iter().zip(counts) {
        println!("CB {}: {n} reads", String::from_utf8_lossy(cb));
    }
    Ok(())
}
