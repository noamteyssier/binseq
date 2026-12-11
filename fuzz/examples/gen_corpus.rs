//! Writes the seed corpus: `cargo run --example gen_corpus` from `fuzz/`.

use std::fs;

use binseq::{
    SequencingRecord, SequencingSegment, TagBuf,
    cbq::{Attribute, BlockHeader, Codec, CodecPolicy, ColumnarBlockWriter, Metadata, Reader},
};
use binseq_fuzz::file_header;

const FILE_HEADER_LEN: usize = 64;

/// A record's tags in a seed: none, or shaped like a real corpus's.
type TagsFn = fn(usize) -> Vec<u8>;

fn no_tags(_: usize) -> Vec<u8> {
    Vec::new()
}

/// 10x Genomics (Illumina): barcodes, UMIs and their qualities, features, a read group.
fn tags_10x(i: usize) -> Vec<u8> {
    let bc = |n: usize, len: usize| -> String {
        (0..len)
            .map(|j| b"ACGT"[(n >> (2 * (j % 16))) & 3] as char)
            .collect()
    };
    let mut b = TagBuf::new();
    let cb = bc(i * 2_654_435_761 % 5000, 16);
    b.push_str(b"CR", cb.as_bytes())
        .push_str(b"CY", b"FFFFFFF:FFFFFFFF")
        .push_str(b"CB", format!("{cb}-1").as_bytes())
        .push_str(b"UR", bc(i * 40503, 12).as_bytes())
        .push_str(b"UY", b"FFFFFFFFFFFF")
        .push_str(b"UB", bc(i * 40503, 12).as_bytes())
        .push_int(b"xf", [25, 17, 0][i % 3])
        .push_str(b"RG", b"pbmc:0:1:HMKLJDSXY:1");
    if i % 3 != 2 {
        b.push_char(b"RE", b"EIN"[i % 3])
            .push_str(
                b"TX",
                format!("ENST{:011},+{},90M", 300_000 + i % 40, i % 900).as_bytes(),
            )
            .push_str(b"GN", [&b"CD3E"[..], b"LYZ", b"MALAT1"][i % 3]);
    }
    b.as_bytes().to_vec()
}

/// PacBio (HiFi / Kinnex): hole number, quality, passes, movie names, a UMI, kinetics.
fn tags_pacbio(i: usize) -> Vec<u8> {
    let mut b = TagBuf::new();
    b.push_int(b"zm", 1_000_000 + (i * 37) as i64)
        .push_float(b"rq", 0.99 + (i % 10) as f32 * 0.001)
        .push_int(b"np", (5 + i % 30) as i64)
        .push_float(b"ec", 5.5 + (i % 7) as f32)
        .push_str(
            b"im",
            format!("m84014_240128_083549_s3/{}/ccs", 1_000_000 + i * 37).as_bytes(),
        )
        .push_str(
            b"XM",
            format!("{:08X}", i.wrapping_mul(0x9e37_79b9) & 0xffff_ffff).as_bytes(),
        )
        .push_array(b"fi", &[(i % 60) as u8, 12, 40, (i * 7 % 256) as u8])
        .push_array(b"fp", &[(i % 50) as u16 * 3, 700, 9]);
    if i % 4 == 0 {
        b.push_int(b"is", (i % 3) as i64)
            .push_str(b"it", format!("{i:x}").as_bytes());
    }
    b.as_bytes().to_vec()
}

/// Every type and array subtype, with untagged records between.
fn tags_every_type(i: usize) -> Vec<u8> {
    let mut b = TagBuf::new();
    if i % 5 == 4 {
        return Vec::new();
    }
    b.push_char(b"XA", b'!' + (i % 90) as u8)
        .push_int(b"c0", -(i as i64 % 100))
        .push_int(b"s0", -300 - i as i64)
        .push_int(b"I0", 3_000_000_000 + i as i64)
        .push_float(b"f0", i as f32 / 3.0)
        .push_str(b"Z0", if i % 2 == 0 { b"" } else { b"z" })
        .push_array(b"Bc", &[-1i8, i as i8])
        .push_array(b"Bs", &[-2i16, 3])
        .push_array(b"BI", &[i as u32])
        .push_array(b"Bf", &[0.5f32; 3])
        .push_array::<u8>(b"B0", &[]);
    let mut bytes = b.as_bytes().to_vec();
    bytes.extend_from_slice(format!("H0H{:02X}\0", i % 256).as_bytes());
    bytes
}

/// A small file of 2 blocks with every attribute, `policy` applied to `attrs`.
fn write(paired: bool, attrs: &[Attribute], policy: CodecPolicy) -> Vec<u8> {
    write_with(paired, attrs, policy, &Metadata::new(), no_tags)
}

/// [`write`], with a metadata section after the file header and tags on every record.
fn write_with(
    paired: bool,
    attrs: &[Attribute],
    policy: CodecPolicy,
    metadata: &Metadata,
    tags: TagsFn,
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
        let t = tags(i);
        let mut record = SequencingRecord::new()
            .segment(segment)
            .flag(i as u64)
            .tags(&t);
        if paired {
            record = record.segment(segment);
        }
        w.push(record).unwrap();
    }
    w.finish().unwrap();
    w.inner_data().to_vec()
}

/// A single-end file with `tags`, the tags column written with `codec`.
fn write_tags(tags: TagsFn, codec: Codec) -> Vec<u8> {
    write_with(
        false,
        &[Attribute::Tags],
        CodecPolicy::Fixed(codec),
        &Metadata::new(),
        tags,
    )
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
        ("tags-10x", write_tags(tags_10x, Codec::TagCols)),
        ("tags-pacbio", write_tags(tags_pacbio, Codec::TagCols)),
        (
            "tags-every-type",
            write_tags(tags_every_type, Codec::TagCols),
        ),
        ("tags-zstd", write_tags(tags_10x, Codec::Zstd)),
    ];
    for dir in [
        "block_header",
        "block_decode",
        "stream_reader",
        "name_tok",
        "tag_cols",
    ] {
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
            // the TagCols payload behind `n u16 | tags_len u16`
            if attribute == Attribute::Tags && col.codec() == Ok(Codec::TagCols) {
                let n = header.num_records as u64;
                let mut seed = (n as u16).to_le_bytes().to_vec();
                seed.extend_from_slice(&((col.raw_len - 8 * n) as u16).to_le_bytes());
                seed.extend_from_slice(&cols[offset..end]);
                fs::write(format!("corpus/tag_cols/seed-{name}"), seed).unwrap();
            }
            offset = end;
        }
    }

    // metadata only shifts the blocks, so only the stream reader gets a seed with it
    let mut metadata = Metadata::new();
    metadata.insert("segment.0", "R1").unwrap();
    metadata.insert("segment.1", "R2").unwrap();
    let with_metadata = write_with(
        true,
        &all,
        CodecPolicy::Fixed(Codec::Zstd),
        &metadata,
        no_tags,
    );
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
