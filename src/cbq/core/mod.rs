mod block;
mod block_header;
mod codec;
mod header;
mod header_codec;
mod index;
pub(crate) mod utils;

pub use block::{ColumnarBlock, RefRecord, RefRecordIter};
pub use block_header::{BlockHeader, Column};
pub use codec::{Attribute, Codec, CodecPolicy, PhraseMethod};
pub use header::{FileHeader, FileHeaderBuilder};
pub use index::{BlockRange, Index, IndexFooter, IndexHeader};

use super::{
    BLOCK_MAGIC, BLOCK_VERSION, DEFAULT_BLOCK_SIZE, DEFAULT_COMPRESSION_LEVEL,
    DEFAULT_MAX_BLOCK_SIZE, FILE_MAGIC, FILE_VERSION, INDEX_MAGIC,
};
