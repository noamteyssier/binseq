//! Shared helpers for the fuzz targets and the seed generator.

use binseq::{
    BinseqRecord,
    cbq::{BlockRange, FileHeader, FileHeaderBuilder, Index, Reader},
};

/// Reader limit: bounds legitimate-but-huge declared sizes so they are not reported as OOM.
pub const MAX_BLOCK_SIZE: u64 = 1 << 24;

/// The file header `block_decode` puts in front of its input (seeds use the same one).
pub fn file_header(paired: bool) -> FileHeader {
    FileHeaderBuilder::new()
        .paired(paired)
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
    let mut cumulative = 0u64;
    let mut buf = Vec::new();
    while let Ok(Some(header)) = reader.read_block() {
        if reader.block.decompress_columns().is_err() {
            return;
        }
        cumulative = cumulative.saturating_add(header.num_records);
        for rec in reader.block.iter_records(BlockRange::new(0, cumulative)) {
            let _ = (
                rec.sheader(),
                rec.xheader(),
                rec.squal(),
                rec.xqual(),
                rec.flag(),
            );
            let _ = rec.decode_s(&mut buf);
            let _ = rec.decode_x(&mut buf);
        }
    }
    let _ = reader.read_index();
}

/// The `MmapReader` open path without a file: file header, then the trailing index.
pub fn load_index(bytes: &[u8]) {
    if let Ok(header) = FileHeader::from_bytes(bytes) {
        let _ = Index::load(bytes, header.version);
    }
}
