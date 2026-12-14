mod binseq_record;
mod sequencing_record;
mod tags;

pub(crate) use binseq_record::segment_out_of_range;
pub use binseq_record::{BinseqRecord, Segment};
pub use sequencing_record::{MAX_INLINE_SEGMENTS, SequencingRecord, SequencingSegment};
pub use tags::{Tag, TagArray, TagBuf, TagElement, TagIter, TagValue, Tags};
pub(crate) use tags::{fixed_size as tag_fixed_size, split_entry as split_tag};
