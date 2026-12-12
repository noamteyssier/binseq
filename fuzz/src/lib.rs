//! Shared helpers for the fuzz targets and the seed generator.

use binseq::{
    BinseqRecord,
    cbq::{FileHeader, FileHeaderBuilder, Index, Reader},
};

/// Reader limit: bounds legitimate-but-huge declared sizes so they are not reported as OOM.
pub const MAX_BLOCK_SIZE: u64 = 1 << 24;

/// The file header `block_decode` puts in front of its input (seeds use the same one).
pub fn file_header(segments: u8) -> FileHeader {
    FileHeaderBuilder::new()
        .segments(segments)
        .qualities(true)
        .headers(true)
        .flags(true)
        .block_size(1 << 16)
        .build()
}

/// Reads every block of a CBQ stream, decodes its columns and records, then the index.
pub fn drive(bytes: &[u8]) {
    let Ok(mut reader) = Reader::with_max_block_size(bytes, MAX_BLOCK_SIZE) else {
        return;
    };
    while let Ok(Some(block)) = reader.next_block() {
        for rec in block.records() {
            let _ = rec.flag();
            // tags were validated on decode: reading them must never panic
            for tag in rec.tags().iter() {
                let _ = tag.value;
            }
            for segment in rec.segments() {
                let _ = (segment.seq(), segment.qual(), segment.header());
            }
        }
    }
}

/// The `MmapReader` open path without a file: file header, then the trailing index.
pub fn load_index(bytes: &[u8]) {
    if let Ok(header) = FileHeader::from_bytes(bytes) {
        let _ = Index::load(bytes, &header);
    }
}
