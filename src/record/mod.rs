mod binseq_record;
mod sequencing_record;

pub(crate) use binseq_record::segment_out_of_range;
pub use binseq_record::{BinseqRecord, Segment};
pub use sequencing_record::{MAX_INLINE_SEGMENTS, SequencingRecord, SequencingSegment};
