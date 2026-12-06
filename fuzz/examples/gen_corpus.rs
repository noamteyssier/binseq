//! Writes the seed corpus: `cargo run --example gen_corpus` from `fuzz/`.

use std::fs;

use binseq::{
    SequencingRecord, SequencingSegment,
    cbq::{Attribute, BlockHeader, Codec, CodecPolicy, ColumnarBlockWriter, Metadata, Reader},
};
use binseq_fuzz::file_header;

const FILE_HEADER_LEN: usize = 64;

/// A small file of 2 blocks with every attribute, `policy` applied to `attrs`.
fn write(paired: bool, attrs: &[Attribute], policy: CodecPolicy) -> Vec<u8> {
    write_with(paired, attrs, policy, &Metadata::new())
}

/// [`write`], with a metadata section after the file header.
fn write_with(
    paired: bool,
    attrs: &[Attribute],
    policy: CodecPolicy,
    metadata: &Metadata,
) -> Vec<u8> {
    let mut header = file_header(1 + u8::from(paired));
    header.block_size = 4096;
    let mut w = ColumnarBlockWriter::with_metadata(Vec::new(), header, metadata).unwrap();
    for &a in attrs {
        w.set_codec_policy(a, policy).unwrap();
    }
    for i in 0..60usize {
        let seq: Vec<u8> = (0..40 + i % 7)
            .map(|j| {
                if (i + j) % 23 == 0 {
                    b'N'
                } else {
                    b"ACGT"[(i * j + j) % 4]
                }
            })
            .collect();
        let qual: Vec<u8> = seq
            .iter()
            .enumerate()
            .map(|(j, _)| b"#,:FFF"[(i + j) % 6])
            .collect();
        let name = format!(
            "A00123:8:H3:{}:{}:{} 1:N:0",
            i % 4 + 1,
            1000 + i * 13,
            2000 + i * 7
        );
        let segment = SequencingSegment::new(&seq)
            .qual(&qual)
            .header(name.as_bytes());
        let mut record = SequencingRecord::new().segment(segment).flag(i as u64);
        if paired {
            record = record.segment(segment);
        }
        w.push(record).unwrap();
    }
    w.finish().unwrap();
    w.inner_data().to_vec()
}

fn main() {
    let all = Attribute::ALL;
    let files = [
        ("zstd", write(false, &all, CodecPolicy::Fixed(Codec::Zstd))),
        (
            "stored",
            write(false, &all, CodecPolicy::Fixed(Codec::Stored)),
        ),
        (
            "phrase",
            write(
                false,
                &[Attribute::Quality],
                CodecPolicy::Fixed(Codec::Phrase),
            ),
        ),
        (
            "nametok",
            write(
                false,
                &[Attribute::Headers],
                CodecPolicy::Fixed(Codec::NameTok),
            ),
        ),
        (
            "paired-nametok",
            write(
                true,
                &[Attribute::Headers],
                CodecPolicy::Fixed(Codec::NameTok),
            ),
        ),
    ];
    for dir in ["block_header", "block_decode", "stream_reader", "name_tok"] {
        fs::create_dir_all(format!("corpus/{dir}")).unwrap();
    }
    for (name, bytes) in &files {
        let paired = name.starts_with("paired");
        fs::write(format!("corpus/stream_reader/seed-{name}"), bytes).unwrap();
        let mut decode = vec![u8::from(paired)];
        decode.extend_from_slice(&bytes[FILE_HEADER_LEN..]);
        fs::write(format!("corpus/block_decode/seed-{name}"), decode).unwrap();

        let block = &bytes[FILE_HEADER_LEN..];
        let header = BlockHeader::from_bytes(block).unwrap();
        fs::write(
            format!("corpus/block_header/seed-{name}"),
            &block[..header.encoded_len()],
        )
        .unwrap();

        // the NameTok payload: its column's bytes, after the columns stored before it
        let cols = &block[header.encoded_len()..];
        let mut offset = 0;
        for (attribute, col) in header.columns() {
            let end = offset + col.z_len as usize;
            if attribute == Attribute::Headers && col.codec() == Ok(Codec::NameTok) {
                let mut seed = (header.num_sequences as u16).to_le_bytes().to_vec();
                seed.extend_from_slice(&cols[offset..end]);
                fs::write(format!("corpus/name_tok/seed-{name}"), seed).unwrap();
            }
            offset = end;
        }
    }

    // metadata only shifts the blocks, so only the stream reader gets a seed with it
    let mut metadata = Metadata::new();
    metadata.insert("segment.0", "R1").unwrap();
    metadata.insert("segment.1", "R2").unwrap();
    let with_metadata = write_with(true, &all, CodecPolicy::Fixed(Codec::Zstd), &metadata);
    fs::write("corpus/stream_reader/seed-metadata", with_metadata).unwrap();

    // v1 fixture: the file header and first block only (the whole file is ~800KB)
    let v1 = fs::read("../data/subset.cbq").unwrap();
    let mut reader = Reader::new(&v1[..]).unwrap();
    let header = *reader.next_block().unwrap().unwrap().header();
    let end = FILE_HEADER_LEN + header.encoded_len() + header.block_len();
    fs::write(
        "corpus/block_header/seed-v1",
        &v1[FILE_HEADER_LEN..FILE_HEADER_LEN + header.encoded_len()],
    )
    .unwrap();
    println!("v1 first block ends at {end} bytes");
    if end <= 100_000 {
        fs::write("corpus/stream_reader/seed-v1", &v1[..end]).unwrap();
    }
}
