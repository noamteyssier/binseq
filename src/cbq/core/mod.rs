mod block;
mod block_header;
mod codec;
mod header;
mod header_codec;
mod index;
mod metadata;
mod npos;
mod tag_codec;
pub(crate) mod utils;

pub use block::{ColumnarBlock, RefRecord, RefRecordIter};
pub use block_header::{BlockHeader, Column};
pub use codec::{AUTO_MIN_ZSTD_SAVING, Attribute, AttributeSet, Codec, CodecPolicy, PhraseMethod};
pub use header::{FileHeader, FileHeaderBuilder};
pub use index::{BlockRange, Index, IndexFooter, IndexHeader};
pub(crate) use metadata::MIN_METADATA_LEN;
pub use metadata::{MAX_METADATA_LEN, Metadata};

use super::{
    BLOCK_MAGIC, BLOCK_VERSION, DEFAULT_BLOCK_SIZE, DEFAULT_COMPRESSION_LEVEL,
    DEFAULT_MAX_BLOCK_SIZE, FILE_MAGIC, FILE_VERSION, INDEX_MAGIC,
};

/// Fuzzing entry point for the header tokenizer's decoder (cargo-fuzz builds only).
#[cfg(fuzzing)]
#[doc(hidden)]
pub fn fuzz_name_tok_decode(payload: &[u8], n: usize, max_bytes: usize) -> crate::Result<()> {
    let (mut headers, mut lens) = (Vec::new(), Vec::new());
    let mut dctx = zstd::zstd_safe::DCtx::create();
    header_codec::decode(payload, n, max_bytes, &mut dctx, &mut headers, &mut lens)
}

/// Fuzzing entry point for the [`Codec::TagCols`] decoder (cargo-fuzz builds only).
#[cfg(fuzzing)]
#[doc(hidden)]
pub fn fuzz_tag_cols_decode(payload: &[u8], n: usize, tags_len: usize) -> crate::Result<()> {
    let (mut tags, mut lens) = (Vec::new(), Vec::new());
    let mut dctx = zstd::zstd_safe::DCtx::create();
    tag_codec::decode(
        payload, n, tags_len, &mut dctx, &mut None, &mut tags, &mut lens,
    )?;
    // every decoded record is well-formed
    let mut rest = tags.as_slice();
    for len in lens {
        let (rec, tail) = rest.split_at(len as usize);
        crate::Tags::parse(rec).expect("TagCols decoded malformed tags");
        rest = tail;
    }
    Ok(())
}
