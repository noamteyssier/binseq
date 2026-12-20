use std::collections::BTreeMap;
use std::io;

use zstd::zstd_safe;

use crate::{
    Result, SequencingRecord,
    cbq::core::{
        Attribute, BlockHeader, CodecPolicy, ColumnarBlock, FileHeader, Index, IndexFooter,
        IndexHeader, Metadata,
    },
    error::WriteError,
};

/// Writer for CBQ files operating on generic writers (streaming).
pub struct ColumnarBlockWriter<W: io::Write> {
    /// Internal writer for the block
    inner: W,

    /// A reusable block for this writer
    block: ColumnarBlock,

    /// All block headers written by this writer
    headers: Vec<BlockHeader>,

    /// Compression context for the thread
    cctx: zstd_safe::CCtx<'static>,

    /// Whether the block holds a codec sample (see [`push_sample`](Self::push_sample))
    sampling: bool,

    /// Blocks compressed off-lock, waiting for their turn (see [`ingest_deferred`](Self::ingest_deferred))
    reorder: Reorder,

    /// The turn of another writer's block this writer holds for compression, until it is
    /// handed back with [`submit`](Self::submit)
    held: Option<usize>,
}

/// A block's place in the output, handed out by
/// [`ColumnarBlockWriter::ingest_deferred`] and consumed by [`ColumnarBlockWriter::submit`].
///
/// Opaque and not `Clone`: only `ingest_deferred` makes one, and it can be submitted once.
#[must_use = "a deferred block must be flushed and submitted, or `finish` fails"]
#[derive(Debug, PartialEq, Eq)]
pub struct DeferredTurn(usize);

/// Turn bookkeeping for blocks compressed by other threads in an ordered encode.
#[derive(Clone, Default)]
struct Reorder {
    /// The next turn to hand out
    next: usize,
    /// The next turn to write
    written: usize,
    /// Compressed blocks (bytes and headers) that came back before their turn.
    /// Each thread holds at most one open turn, so this holds at most the blocks other
    /// threads finished while one compresses: a few blocks, unless a thread stalls.
    ready: BTreeMap<usize, (Vec<u8>, Vec<BlockHeader>)>,
}
impl Reorder {
    fn take_turn(&mut self) -> usize {
        self.next += 1;
        self.next - 1
    }
}
impl<W: io::Write + Clone> Clone for ColumnarBlockWriter<W> {
    fn clone(&self) -> Self {
        let mut writer = Self {
            inner: self.inner.clone(),
            block: self.block.clone(),
            headers: self.headers.clone(),
            cctx: zstd_safe::CCtx::create(),
            sampling: self.sampling,
            reorder: self.reorder.clone(),
            held: self.held,
        };
        writer
            .init_compressor()
            .expect("Failed to set compression level in writer clone");
        writer
    }
}
impl<W: io::Write> ColumnarBlockWriter<W> {
    /// Creates a new writer with the header written to the inner writer
    pub fn new(inner: W, header: FileHeader) -> Result<Self> {
        Self::with_metadata(inner, header, &Metadata::default())
    }

    /// Creates a new writer, writing the header and then `metadata` to the inner writer.
    ///
    /// The header's metadata length is set from `metadata`, whatever `header` held.
    pub fn with_metadata(inner: W, mut header: FileHeader, metadata: &Metadata) -> Result<Self> {
        let section = metadata.encode();
        // `Metadata::insert` keeps the section within `MAX_METADATA_LEN`
        header.set_metadata_len(section.len() as u32);
        let mut writer = Self::new_headless(inner, header)?;
        writer.inner.write_all(header.as_bytes())?;
        writer.inner.write_all(&section)?;
        Ok(writer)
    }

    /// Creates a new writer without writing the header to the inner writer
    pub fn new_headless(inner: W, header: FileHeader) -> Result<Self> {
        let mut writer = Self {
            inner,
            block: ColumnarBlock::new(header),
            headers: Vec::default(),
            cctx: zstd_safe::CCtx::create(),
            sampling: false,
            reorder: Reorder::default(),
            held: None,
        };

        // Set the compression level for this writer
        writer.init_compressor()?;

        Ok(writer)
    }

    /// Initializes the zstd context (compression level + long-distance matching).
    fn init_compressor(&mut self) -> Result<()> {
        // Initialize the compressor with the compression level
        self.cctx
            .set_parameter(zstd_safe::CParameter::CompressionLevel(self.block.level))
            .map_err(|e| io::Error::other(zstd_safe::get_error_name(e)))?;

        // Set long distance matching
        self.cctx
            .set_parameter(zstd_safe::CParameter::EnableLongDistanceMatching(true))
            .map_err(|e| io::Error::other(zstd_safe::get_error_name(e)))?;
        Ok(())
    }

    pub fn header(&self) -> FileHeader {
        self.block.header
    }

    /// Sets the zstd level (negative values select zstd's fast modes) for blocks written
    /// from now on. Each zstd column records it in its
    /// [`codec_param`](crate::cbq::Column::codec_param).
    pub fn set_compression_level(&mut self, level: i32) -> Result<()> {
        self.block.level = level;
        self.init_compressor()
    }

    /// The zstd level used for blocks written from now on.
    pub fn compression_level(&self) -> i32 {
        self.block.level
    }

    /// Sets how the codec of `attribute`'s column is chosen for blocks written from now on.
    ///
    /// The default is [`CodecPolicy::Auto`] for every attribute. Fails if a fixed codec is
    /// not valid for the attribute (see [`Codec::is_valid_for`](crate::cbq::Codec::is_valid_for)).
    pub fn set_codec_policy(&mut self, attribute: Attribute, policy: CodecPolicy) -> Result<()> {
        self.block.set_codec_policy(attribute, policy)
    }

    /// The codec policy of `attribute`.
    pub fn codec_policy(&self, attribute: Attribute) -> CodecPolicy {
        self.block.policies[attribute as usize]
    }

    /// A headless writer into a new buffer that codes as this one does (zstd level, codec
    /// policies and settled tag codings), for a worker thread of a parallel write.
    pub(crate) fn new_headless_buffer(&self) -> Result<ColumnarBlockWriter<Vec<u8>>> {
        let mut writer = ColumnarBlockWriter::new_headless(Vec::new(), self.header())?;
        writer.set_compression_level(self.compression_level())?;
        writer.block.copy_policies(&self.block);
        Ok(writer)
    }

    /// Push a record to the writer.
    ///
    /// Always returns `Ok(true)` on success: CBQ encodes N's explicitly, so records are never skipped.
    pub fn push(&mut self, record: SequencingRecord) -> Result<bool> {
        self.ensure_not_sampling("push to")?;
        self.ensure_not_held()?;
        if !self.block.can_fit(&record) {
            self.flush_block()?;
        }
        self.block.push(record)?;
        Ok(true)
    }

    /// Pushes a record to the sample for [`settle_codec_policies`](Self::settle_codec_policies);
    /// `Ok(false)` once the sample fills a block.
    ///
    /// Sampling must come before any record is pushed or ingested, and must end with
    /// `settle_codec_policies` before the writer is used otherwise: until then `push`,
    /// `flush`, `finish` and the `ingest` methods fail rather than write the sample as data.
    pub fn push_sample(&mut self, record: SequencingRecord) -> Result<bool> {
        if !self.sampling && self.has_records() {
            return Err(WriteError::CodecSampleAfterRecords.into());
        }
        self.sampling = true;
        if !self.block.can_fit(&record) {
            return Ok(false);
        }
        self.block.push(record)?;
        Ok(true)
    }

    /// Decides the codecs that would be trialled on this writer's first block from the
    /// pushed sample, fixes them as its policies and discards the sample, so writers made
    /// from it (e.g. per-thread writers) all code alike.
    ///
    /// Use it on a parallel writer before making per-thread writers from it: otherwise
    /// each writer trials its own first block and they may choose different codecs.
    /// Fails if the writer holds records that were not pushed with
    /// [`push_sample`](Self::push_sample).
    pub fn settle_codec_policies(&mut self) -> Result<()> {
        if !self.sampling && self.has_records() {
            return Err(WriteError::CodecSampleAfterRecords.into());
        }
        self.block.settle_policies(&mut self.cctx)?;
        self.sampling = false;
        Ok(())
    }

    fn has_records(&self) -> bool {
        !self.block.is_empty() || !self.headers.is_empty()
    }

    /// A writer holding another writer's block may only `flush` it, then go to `submit`.
    fn ensure_not_held(&self) -> Result<()> {
        if self.held.is_some() {
            return Err(WriteError::DeferredMisuse(
                "this writer holds a block from ingest_deferred; flush it and submit it first",
            )
            .into());
        }
        Ok(())
    }

    /// Writing straight to a writer with turns out would put records ahead of earlier ones.
    fn ensure_no_open_turns(&self) -> Result<()> {
        if self.reorder.next != self.reorder.written {
            return Err(WriteError::DeferredMisuse(
                "blocks from ingest_deferred are not all submitted yet",
            )
            .into());
        }
        Ok(())
    }

    fn ensure_not_sampling(&self, action: &'static str) -> Result<()> {
        if self.sampling {
            return Err(WriteError::CodecSamplePending(action).into());
        }
        Ok(())
    }

    /// Writes the records pushed so far as a block, even if it is not full, and flushes
    /// the inner writer, so a reader on the other end of a stream sees them now.
    ///
    /// Each early block costs some compression ratio; flush on a timer or at natural
    /// boundaries, not after every record.
    pub fn flush(&mut self) -> Result<()> {
        self.flush_block()?;
        self.inner.flush()?;
        Ok(())
    }

    /// Writes the current block, if it holds any records.
    pub(crate) fn flush_block(&mut self) -> Result<()> {
        self.ensure_not_sampling("flush")?;
        if !self.block.is_empty() {
            self.ensure_no_open_turns()?;
        }
        if let Some(header) = self.block.flush_to(&mut self.inner, &mut self.cctx)? {
            self.headers.push(header);
        }
        Ok(())
    }

    /// Writes the last block and the index, then flushes the inner writer.
    ///
    /// Call once after the last write. A stream without its index reads as truncated.
    /// Use [`flush`](Self::flush) to make records visible while continuing to write.
    pub fn finish(&mut self) -> Result<()> {
        let missing = self.reorder.next.saturating_sub(self.reorder.written);
        if missing > 0 {
            return Err(WriteError::DeferredBlocksPending(missing).into());
        }
        self.flush_block()?;
        self.write_index()?;
        self.inner.flush()?;
        Ok(())
    }

    fn write_index(&mut self) -> Result<()> {
        let index = Index::from_block_headers(&self.headers, self.block.header.data_start());
        let z_index = index.encoded()?;
        let header = IndexHeader::new(index.size(), &z_index);
        let footer = IndexFooter::new(z_index.len() as u64);

        // Write the index to the inner writer
        {
            self.inner
                .write_all(header.to_bytes(self.block.header.version))?;
            self.inner.write_all(&z_index)?;
            self.inner.write_all(footer.as_bytes())?;
        }
        Ok(())
    }

    /// Ingest only the *completed* (already-compressed) blocks from `other`.
    ///
    /// Unlike [`ingest`](Self::ingest), this never touches either writer's
    /// incomplete block and performs no zstd compression — under a global lock
    /// it only writes pre-compressed bytes and copies headers.
    ///
    /// `other` keeps building its incomplete block across calls; only its
    /// completed-block buffer and headers are drained.
    pub fn ingest_completed(&mut self, other: &mut ColumnarBlockWriter<Vec<u8>>) -> Result<()> {
        self.ensure_not_sampling("ingest into")?;
        other.ensure_not_sampling("ingest from")?;
        other.ensure_not_held()?;
        if other.headers.is_empty() {
            return Ok(()); // short-circuit
        }
        self.ensure_no_open_turns()?;

        // Write all completed blocks from the other
        self.inner.write_all(other.inner_data())?;

        // Take all headers from the other
        self.headers.extend_from_slice(&other.headers);

        // Clear only the drained completed-block state, leaving the incomplete
        // block intact so the worker thread can keep accumulating into it.
        other.clear_completed_data();

        Ok(())
    }

    /// Ingests the *incomplete* (uncompressed) block from `other`.
    ///
    /// Only called via [`ingest`](Self::ingest), after [`ingest_completed`](Self::ingest_completed).
    fn ingest_incompleted(&mut self, other: &mut ColumnarBlockWriter<Vec<u8>>) -> Result<()> {
        self.ensure_not_sampling("ingest into")?;
        other.ensure_not_sampling("ingest from")?;
        if other.block.num_records == 0 {
            return Ok(()); // short-circuit
        }

        // Attempt to ingest the incomplete block from the other
        if !self.block.can_ingest(&other.block) {
            // Make space by flushing the current block
            // Then ingest the incomplete block from the other
            self.flush_block()?;
        }
        self.block.take_incomplete(&other.block)?;

        // clear the drained incomplete-block state
        other.clear_incomplete_data();

        Ok(())
    }

    /// Ingests all of `other`, completed blocks and incomplete block, after the records
    /// already in this writer, so record order is kept.
    pub fn ingest(&mut self, other: &mut ColumnarBlockWriter<Vec<u8>>) -> Result<()> {
        if !other.headers.is_empty() {
            // our incomplete block holds earlier records than `other`'s completed blocks
            self.flush_block()?;
        }
        self.ingest_completed(other)?;
        self.ingest_incompleted(other)?;
        Ok(())
    }
}

impl<W: io::Write> ColumnarBlockWriter<W> {
    /// Ingests all of `other` after the records already here, like [`ingest`](Self::ingest),
    /// but leaves the block encoding to the caller, so it can run outside a shared lock.
    ///
    /// When this writer's open block must be written first, it is swapped into `other`'s
    /// block and its turn is returned. Blocks are written in turn order, so the output is
    /// byte-identical to `ingest`.
    ///
    /// # Protocol
    /// - `self` is the shared writer (behind the lock); `other` is a worker's headless buffer
    ///   made with the same header, compression level and codec policies (e.g. from
    ///   [`BinseqWriter::new_headless_buffer`](crate::BinseqWriter::new_headless_buffer)).
    ///   Policies should be settled ([`settle_codec_policies`](Self::settle_codec_policies)),
    ///   as blocks change hands and `Auto` trial state would follow them.
    /// - `Ok(None)`: nothing to compress; `other` is empty and ready for the next batch.
    /// - `Ok(Some(turn))`: `other` now holds an earlier block. Call [`flush`](Self::flush) on
    ///   `other` (outside the lock), then [`submit`](Self::submit) it with that `turn`. Until
    ///   then `other` refuses `push` and further ingests.
    /// - While turns are out, `self` refuses `push`, `flush`, `ingest` and `ingest_completed`
    ///   (they would write ahead of earlier records), and `finish` reports the missing blocks.
    ///
    /// # Errors
    /// If either writer holds a codec sample, `other` still holds an unsubmitted block, the
    /// writers' header, level or codec policies differ, or writing a block whose turn came fails.
    pub fn ingest_deferred(
        &mut self,
        other: &mut ColumnarBlockWriter<Vec<u8>>,
    ) -> Result<Option<DeferredTurn>> {
        self.ensure_not_sampling("ingest into")?;
        other.ensure_not_sampling("ingest from")?;
        self.ensure_not_held()?;
        other.ensure_not_held()?;
        if self.block.header != other.block.header
            || self.block.level != other.block.level
            || self.block.policies != other.block.policies
        {
            return Err(WriteError::DeferredMisuse(
                "the writers' header, compression level or codec policies differ",
            )
            .into());
        }
        let completed = !other.headers.is_empty();
        // the same block boundaries `ingest` makes
        let flush = !self.block.is_empty() && (completed || !self.block.can_ingest(&other.block));
        let turn = flush.then(|| self.reorder.take_turn());
        if completed {
            let t = self.reorder.take_turn();
            self.write_turn(t, other)?;
        }
        if flush || self.block.is_empty() {
            // no copy: `other`'s records become the open block
            std::mem::swap(&mut self.block, &mut other.block);
        } else {
            self.block.take_incomplete(&other.block)?;
            other.clear_incomplete_data();
        }
        other.held = turn;
        Ok(turn.map(DeferredTurn))
    }

    /// Hands back the block `other` held for `turn` (from [`ingest_deferred`](Self::ingest_deferred)),
    /// after `other` was flushed, and writes every block whose turn has come.
    ///
    /// # Errors
    /// If `other` holds no block, holds a different turn or was not flushed, if `turn` is
    /// not one this writer has out, or if writing a block whose turn came fails.
    #[allow(clippy::needless_pass_by_value)] // taken by value so each turn is submitted once
    pub fn submit(
        &mut self,
        turn: DeferredTurn,
        other: &mut ColumnarBlockWriter<Vec<u8>>,
    ) -> Result<()> {
        let DeferredTurn(turn) = turn;
        if other.held != Some(turn) {
            return Err(WriteError::DeferredMisuse(
                "submit: this turn is not the one the writer holds from ingest_deferred",
            )
            .into());
        }
        if !other.block.is_empty() {
            return Err(WriteError::DeferredMisuse(
                "submit: flush the held block before submitting it",
            )
            .into());
        }
        if turn < self.reorder.written
            || turn >= self.reorder.next
            || self.reorder.ready.contains_key(&turn)
        {
            return Err(WriteError::DeferredMisuse(
                "submit: this turn was not handed out by this writer, or was already submitted",
            )
            .into());
        }
        other.held = None;
        self.write_turn(turn, other)
    }

    /// Takes `other`'s completed blocks as `turn` and writes every block whose turn has come.
    fn write_turn(&mut self, turn: usize, other: &mut ColumnarBlockWriter<Vec<u8>>) -> Result<()> {
        let done = (
            std::mem::take(&mut other.inner),
            std::mem::take(&mut other.headers),
        );
        self.reorder.ready.insert(turn, done);
        while let Some((bytes, headers)) = self.reorder.ready.remove(&self.reorder.written) {
            self.inner.write_all(&bytes)?;
            self.headers.extend_from_slice(&headers);
            self.reorder.written += 1;
        }
        Ok(())
    }
}

/// Methods specific to `Vec<u8>`-backed writers.
impl ColumnarBlockWriter<Vec<u8>> {
    #[must_use]
    pub fn inner_data(&self) -> &[u8] {
        &self.inner
    }

    /// Clears the completed-block state (compressed bytes + headers), leaving the incomplete block intact.
    pub fn clear_completed_data(&mut self) {
        self.inner.clear();
        self.headers.clear();
    }

    /// Clears the incomplete-block state
    pub fn clear_incomplete_data(&mut self) {
        self.block.clear();
    }
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;
    use crate::{
        BinseqRecord, SequencingRecord, SequencingSegment,
        cbq::{AttributeSet, Reader, core::FileHeaderBuilder},
    };

    /// Build a `FileHeader` for sequence-only records with the given block size.
    fn header(block_size: usize) -> FileHeader {
        FileHeaderBuilder::new()
            .paired(false)
            .headers(false)
            .qualities(false)
            .flags(false)
            .block_size(block_size)
            .build()
    }

    /// Build a sequence-only record from a sequence slice.
    macro_rules! record {
        ($seq:expr) => {
            SequencingRecord::new().segment(SequencingSegment::new($seq))
        };
    }

    /// Read every sequence back from a finished CBQ byte buffer.
    fn read_all_sequences(bytes: Vec<u8>) -> Vec<Vec<u8>> {
        let mut reader = Reader::new(Cursor::new(bytes)).expect("failed to open reader");
        let mut out = Vec::new();
        while let Some(block) = reader.next_block().expect("failed to read block") {
            for rec in block.records() {
                out.push(rec.seg_seq(0).to_vec());
            }
        }
        out
    }

    /// `flush` makes pushed records readable before `finish`; until then the stream
    /// reads as truncated.
    #[test]
    fn test_flush_makes_records_visible() -> crate::Result<()> {
        let mut w = ColumnarBlockWriter::new(Vec::new(), header(1 << 20))?;
        for seq in &sample_sequences()[..3] {
            w.push(record!(seq))?;
        }
        w.flush()?;

        let mut reader = Reader::new(w.inner_data())?;
        assert!(reader.next_block()?.is_some());
        assert!(reader.next_block().is_err(), "no index yet: truncated");
        let mut reader = Reader::new(w.inner_data())?;
        reader.allow_truncated(true);
        let mut n = 0;
        while let Some(block) = reader.next_block()? {
            n += block.num_records();
        }
        assert_eq!(n, 3);

        w.push(record!(&sample_sequences()[3]))?;
        w.finish()?;
        assert_eq!(read_all_sequences(w.inner_data().to_vec()).len(), 4);
        Ok(())
    }

    /// 64 distinct fixed-length sequences (each unique by index).
    fn sample_sequences() -> Vec<Vec<u8>> {
        const BASES: [u8; 4] = *b"ACGT";
        (0..64u32)
            .map(|i| {
                (0..40)
                    .map(|j| BASES[(i as usize + j) % 4])
                    .collect::<Vec<u8>>()
            })
            .collect()
    }

    /// A settled sample is discarded: only records pushed afterwards are written.
    #[test]
    fn test_sample_is_not_written() -> Result<()> {
        let seqs = sample_sequences();
        let mut w = ColumnarBlockWriter::new(Vec::new(), header(1024))?;
        for seq in &seqs[..8] {
            assert!(w.push_sample(record!(seq))?);
        }
        w.settle_codec_policies()?;
        for seq in &seqs[8..] {
            w.push(record!(seq))?;
        }
        w.finish()?;
        assert_eq!(read_all_sequences(w.inner), seqs[8..].to_vec());
        Ok(())
    }

    /// Sampling cannot be mixed with real records in either order.
    #[test]
    fn test_sample_misuse_is_an_error() -> Result<()> {
        let seq = b"ACGTACGT";

        let mut w = ColumnarBlockWriter::new(Vec::new(), header(1024))?;
        w.push(record!(seq))?;
        assert!(w.push_sample(record!(seq)).is_err());
        assert!(
            w.settle_codec_policies().is_err(),
            "would discard a pushed record"
        );

        let mut w = ColumnarBlockWriter::new(Vec::new(), header(1024))?;
        w.push_sample(record!(seq))?;
        assert!(w.push(record!(seq)).is_err());
        assert!(w.flush().is_err());
        assert!(w.finish().is_err());
        let mut local = ColumnarBlockWriter::new_headless(Vec::new(), header(1024))?;
        local.push(record!(seq))?;
        assert!(w.ingest(&mut local).is_err());
        assert!(local.ingest(&mut w).is_err());
        w.settle_codec_policies()?;
        w.push(record!(seq))?;
        Ok(())
    }

    /// Settling a quality sample replaces `Auto` with a concrete policy.
    #[test]
    fn test_settle_fixes_quality_policy() -> Result<()> {
        let header = FileHeaderBuilder::new()
            .headers(false)
            .qualities(true)
            .block_size(1 << 16)
            .build();
        let mut w = ColumnarBlockWriter::new(Vec::new(), header)?;
        let seqs = sample_sequences();
        let qual: Vec<u8> = (0..40)
            .map(|i| if i % 7 == 0 { b'#' } else { b'F' })
            .collect();
        for seq in &seqs {
            let rec = SequencingRecord::new().segment(SequencingSegment::new(seq).qual(&qual));
            w.push_sample(rec)?;
        }
        w.settle_codec_policies()?;
        assert_ne!(w.codec_policy(Attribute::Quality), CodecPolicy::Auto);
        Ok(())
    }

    /// `ingest_completed` must leave the source's incomplete block untouched
    /// while draining its completed blocks and headers.
    #[test]
    fn test_ingest_completed_preserves_incomplete_block() -> Result<()> {
        // Small block size so a handful of records fills multiple blocks.
        let block_size = 64;
        let mut global = ColumnarBlockWriter::new(Vec::new(), header(block_size))?;
        let mut local = ColumnarBlockWriter::new_headless(Vec::new(), header(block_size))?;

        // Push enough records to flush several completed blocks plus a partial tail.
        let seqs = sample_sequences();
        for seq in &seqs {
            local.push(record!(seq))?;
        }

        // There must be both completed blocks (compressed bytes) and an
        // in-progress incomplete block at this point.
        assert!(
            !local.inner_data().is_empty(),
            "expected completed blocks before ingest_completed"
        );
        assert!(
            local.block.num_records > 0,
            "expected a non-empty incomplete block before ingest_completed"
        );

        let incomplete_records_before = local.block.num_records;
        let completed_headers = local.headers.len();

        global.ingest_completed(&mut local)?;

        // The completed-block buffer and headers are drained from the source...
        assert!(
            local.inner_data().is_empty(),
            "completed bytes should be drained"
        );
        assert!(local.headers.is_empty(), "headers should be drained");

        // ...but the incomplete block is left intact for further accumulation.
        assert_eq!(
            local.block.num_records, incomplete_records_before,
            "incomplete block must be preserved across ingest_completed"
        );

        // The global writer received exactly the completed headers (no flush of
        // its own empty incomplete block).
        assert_eq!(global.headers.len(), completed_headers);
        assert_eq!(
            global.block.num_records, 0,
            "ingest_completed must not touch the global incomplete block"
        );

        Ok(())
    }

    /// The parallel pattern (`ingest_completed` per batch, then a final full
    /// `ingest`) must round-trip every record in order.
    #[test]
    fn test_batched_ingest_completed_then_finish_roundtrips() -> Result<()> {
        let block_size = 64;
        let mut global = ColumnarBlockWriter::new(Vec::new(), header(block_size))?;
        let mut local = ColumnarBlockWriter::new_headless(Vec::new(), header(block_size))?;

        let seqs = sample_sequences();

        // Simulate batches: push a chunk, drain completed blocks, repeat.
        for chunk in seqs.chunks(7) {
            for seq in chunk {
                local.push(record!(seq))?;
            }
            global.ingest_completed(&mut local)?;
        }

        // Final thread completion: drain the residual incomplete block.
        global.ingest(&mut local)?;
        global.finish()?;

        // The source has been fully drained.
        assert!(local.inner_data().is_empty());
        assert_eq!(local.block.num_records, 0);

        let read_back = read_all_sequences(global.inner);
        assert_eq!(read_back, seqs, "round-trip mismatch after batched ingest");

        Ok(())
    }

    /// A single full `ingest` (no prior `ingest_completed`) must round-trip.
    #[test]
    fn test_full_ingest_roundtrips() -> Result<()> {
        let block_size = 64;
        let mut global = ColumnarBlockWriter::new(Vec::new(), header(block_size))?;
        let mut local = ColumnarBlockWriter::new_headless(Vec::new(), header(block_size))?;

        let seqs = sample_sequences();
        for seq in &seqs {
            local.push(record!(seq))?;
        }

        global.ingest(&mut local)?;
        global.finish()?;

        let read_back = read_all_sequences(global.inner);
        assert_eq!(read_back, seqs);

        Ok(())
    }

    /// Multiple local writers draining into one global writer in turn (as ordered
    /// threads would) must keep every record in order, even when the global writer holds
    /// an incomplete block as a local brings completed ones.
    #[test]
    fn test_multiple_locals_ingest_into_global() -> Result<()> {
        let block_size = 64;
        let mut global = ColumnarBlockWriter::new(Vec::new(), header(block_size))?;

        let seqs = sample_sequences();
        let mut expected = Vec::new();

        // Three "threads", each owning a third of the records.
        for group in seqs.chunks(seqs.len().div_ceil(3)) {
            let mut local = ColumnarBlockWriter::new_headless(Vec::new(), header(block_size))?;
            for seq in group {
                local.push(record!(seq))?;
                expected.push(seq.clone());
            }
            global.ingest(&mut local)?;
        }

        global.finish()?;

        let read_back = read_all_sequences(global.inner);
        assert_eq!(
            read_back, expected,
            "records lost, duplicated or reordered on merge"
        );

        Ok(())
    }

    /// `ingest_deferred` + `flush_block` + `submit` (the ordered encode's path) writes the
    /// same bytes as `ingest`, for batches smaller and larger than a block.
    #[test]
    fn test_ingest_deferred_matches_ingest() -> Result<()> {
        let seqs = sample_sequences();
        for (block_size, batch) in [(64, 3), (64, 40), (4096, 7)] {
            let mut plain = ColumnarBlockWriter::new(Vec::new(), header(block_size))?;
            let mut deferred = ColumnarBlockWriter::new(Vec::new(), header(block_size))?;
            for group in seqs.chunks(batch) {
                let mut a = ColumnarBlockWriter::new_headless(Vec::new(), header(block_size))?;
                let mut b = ColumnarBlockWriter::new_headless(Vec::new(), header(block_size))?;
                for seq in group {
                    a.push(record!(seq))?;
                    b.push(record!(seq))?;
                }
                plain.ingest(&mut a)?;
                if let Some(turn) = deferred.ingest_deferred(&mut b)? {
                    b.flush_block()?;
                    deferred.submit(turn, &mut b)?;
                }
            }
            plain.finish()?;
            deferred.finish()?;
            assert!(
                plain.inner == deferred.inner,
                "block size {block_size}, batch {batch}: deferred output differs from ingest"
            );
        }
        Ok(())
    }

    /// Every out-of-protocol use of `ingest_deferred` / `submit` is an error, not a silent
    /// loss or reorder of records.
    #[test]
    fn test_ingest_deferred_misuse_is_an_error() -> Result<()> {
        let misuse = |r: Result<()>| {
            assert!(
                matches!(
                    r,
                    Err(crate::Error::WriteError(WriteError::DeferredMisuse(_)))
                ),
                "expected DeferredMisuse, got {r:?}"
            );
        };
        let seqs = sample_sequences();
        let worker = |range: std::ops::Range<usize>| -> Result<ColumnarBlockWriter<Vec<u8>>> {
            let mut w = ColumnarBlockWriter::new_headless(Vec::new(), header(64))?;
            for seq in &seqs[range] {
                w.push(record!(seq))?;
            }
            Ok(w)
        };

        // a turn never handed out
        let mut g = ColumnarBlockWriter::new(Vec::new(), header(64))?;
        let mut w = ColumnarBlockWriter::new_headless(Vec::new(), header(64))?;
        misuse(g.submit(DeferredTurn(0), &mut w));

        // fill the open block, then a batch that must start a new one hands out a turn
        assert!(g.ingest_deferred(&mut worker(0..3)?)?.is_none());
        let mut w = worker(3..40)?;
        let turn = g
            .ingest_deferred(&mut w)?
            .expect("open block must be handed out");

        misuse(g.ingest_deferred(&mut w).map(drop)); // held worker: no further ingest
        misuse(w.push(record!(&seqs[40])).map(drop)); // held worker: no push
        let n = turn.0; // forged copies below stand in for stale or reused turns
        misuse(g.submit(DeferredTurn(n), &mut w)); // not flushed yet
        misuse(g.flush()); // turns out: writing straight to g would reorder records
        assert!(matches!(
            g.finish(),
            Err(crate::Error::WriteError(WriteError::DeferredBlocksPending(
                _
            )))
        ));
        misuse(g.submit(DeferredTurn(n + 1), &mut w)); // a turn w does not hold

        w.flush_block()?;
        g.submit(turn, &mut w)?;
        misuse(g.submit(DeferredTurn(n), &mut w)); // twice

        // a worker built with another header
        let mut other = ColumnarBlockWriter::new_headless(Vec::new(), header(128))?;
        other.push(record!(&seqs[40]))?;
        misuse(g.ingest_deferred(&mut other).map(drop));

        // the protocol followed through still round-trips
        g.finish()?;
        assert_eq!(read_all_sequences(g.inner), seqs[..40].to_vec());
        Ok(())
    }

    /// Sequences containing `N`s, which drive the Elias-Fano `npos` column.
    /// Blocks with no `N`s at all never populate `z_npos`, so a suite built
    /// only from `sample_sequences` (all ACGT) never exercises this path.
    fn sample_sequences_with_n(n_seq: usize, seq_len: usize) -> Vec<Vec<u8>> {
        const BASES: [u8; 4] = *b"ACGT";
        (0..n_seq)
            .map(|i| {
                (0..seq_len)
                    .map(|j| if i % 5 == 0 { b'N' } else { BASES[(i + j) % 4] })
                    .collect::<Vec<u8>>()
            })
            .collect()
    }

    /// Round-trips sequences containing `N`s through a `ColumnarBlockWriter`
    /// and back through a `Reader`, exercising the Elias-Fano `npos`
    /// decompression path in [`ColumnarBlock::decompress_columns`].
    #[test]
    fn test_roundtrip_sequences_with_n() -> Result<()> {
        // Small block size so N-bearing sequences span multiple blocks.
        let block_size = 256;
        let mut writer = ColumnarBlockWriter::new(Vec::new(), header(block_size))?;

        let seqs = sample_sequences_with_n(1024, 100);
        assert!(
            seqs.iter().any(|s| s.contains(&b'N')),
            "test fixture must actually contain N's to exercise npos"
        );
        for seq in &seqs {
            writer.push(record!(seq))?;
        }
        writer.finish()?;

        let read_back = read_all_sequences(writer.inner);
        assert_eq!(
            read_back, seqs,
            "round-trip mismatch for N-bearing sequences"
        );

        Ok(())
    }

    /// Non-`ACGT` bytes (IUPAC codes, `n`, `.`, `-`) survive a round trip through the
    /// `NChar` column, which is only written when some exception isn't `N`.
    #[test]
    fn test_roundtrip_non_n_exceptions() -> Result<()> {
        let mut writer = ColumnarBlockWriter::new(Vec::new(), header(256))?;
        let seqs: Vec<Vec<u8>> = (0..64)
            .map(|i| match i % 4 {
                0 => b"ACGTRYSWKMBDHVNn.-".to_vec(),
                1 => b"ACGTNNACGT".to_vec(),
                _ => b"ACGTACGTAC".to_vec(),
            })
            .collect();
        for seq in &seqs {
            writer.push(record!(seq))?;
        }
        writer.finish()?;
        assert_eq!(read_all_sequences(writer.inner), seqs);
        Ok(())
    }

    /// Case survives a round trip through the `Mask` column: runs that start or end a
    /// block or cross records, lowercase among non-`ACGT` bytes, and decoding `Seq` alone.
    /// A block without lowercase has no `Mask` column.
    #[test]
    fn test_roundtrip_soft_mask() -> Result<()> {
        let masked: [&[u8]; 6] = [
            b"acgtACGTacgt",
            b"tttt",
            b"GGnnNNrrRR..aa--",
            b"ACGTacgtNNNNacgTAC",
            b"aCgTaCgT",
            b"cccc",
        ];
        let mut writer = ColumnarBlockWriter::new(Vec::new(), header(256))?;
        let mut seqs: Vec<Vec<u8>> = (0..40).map(|i| masked[i % 6].to_vec()).collect();
        seqs.extend((0..40).map(|_| b"ACGTNACGT".to_vec())); // fills blocks of its own
        for seq in &seqs {
            writer.push(record!(seq))?;
        }
        writer.finish()?;
        let bytes = writer.inner;
        assert_eq!(read_all_sequences(bytes.clone()), seqs);

        let mut reader = Reader::new(Cursor::new(bytes))?;
        reader.set_decode(AttributeSet::new(&[Attribute::Seq]));
        let (mut i, mut unmasked_blocks) = (0, 0);
        while let Some(block) = reader.next_block()? {
            let lower = block
                .records()
                .any(|r| r.seg_seq(0).iter().any(u8::is_ascii_lowercase));
            assert_eq!(block.header().get(Attribute::Mask).is_some(), lower);
            unmasked_blocks += usize::from(!lower);
            for rec in block.records() {
                assert_eq!(rec.seg_seq(0), seqs[i], "record {i}");
                i += 1;
            }
        }
        assert_eq!(i, seqs.len());
        assert!(unmasked_blocks > 0);
        Ok(())
    }

    /// A block with an `NChar` column plus flags, headers and qualities: every column
    /// is located by directory (attribute id) order, so `NChar` must be written last.
    /// Lowercase rides in the `Mask` column, the last of all.
    #[test]
    fn test_roundtrip_non_n_exceptions_with_all_columns() -> Result<()> {
        // (as written, as read back)
        const SEQS: [(&[u8], &[u8]); 3] = [
            (b"ACGTRYSWKMNacgtn", b"ACGTRYSWKMNacgtn"),
            (b"ACGTNNACGTACGTAC", b"ACGTNNACGTACGTAC"),
            (b"ACGTACGTACGTACGT", b"ACGTACGTACGTACGT"),
        ];
        let qual = |i: usize, s: usize| vec![b'!' + ((i + s) % 40) as u8; 16];
        let name = |i: usize, s: usize| format!("read{i}/{s}").into_bytes();
        for segments in 1..=2usize {
            let header = FileHeaderBuilder::new()
                .segments(segments as u8)
                .headers(true)
                .qualities(true)
                .flags(true)
                .block_size(256)
                .build();
            let mut writer = ColumnarBlockWriter::new(Vec::new(), header)?;
            for i in 0..64 {
                let (quals, names): (Vec<_>, Vec<_>) =
                    (0..segments).map(|s| (qual(i, s), name(i, s))).unzip();
                let segs: Vec<_> = (0..segments)
                    .map(|s| {
                        SequencingSegment::new(SEQS[(i + s) % 3].0)
                            .qual(&quals[s])
                            .header(&names[s])
                    })
                    .collect();
                writer.push(SequencingRecord::from_segments(&segs, Some(i as u64)))?;
            }
            writer.finish()?;

            let mut reader = Reader::new(Cursor::new(writer.inner))?;
            let mut i = 0;
            while let Some(block) = reader.next_block()? {
                for rec in block.records() {
                    assert_eq!(rec.flag(), Some(i as u64), "{segments} seg, record {i}");
                    for s in 0..segments {
                        let ctx = format!("{segments} seg, record {i}, segment {s}");
                        assert_eq!(rec.seg_seq(s), SEQS[(i + s) % 3].1, "{ctx}");
                        assert_eq!(rec.seg_qual(s), qual(i, s), "{ctx}");
                        assert_eq!(rec.seg_header(s), name(i, s), "{ctx}");
                    }
                    i += 1;
                }
            }
            assert_eq!(i, 64);
        }
        Ok(())
    }

    /// Tags round-trip under every tags codec, through a merged local writer, with
    /// blocks that hold no tags at all, and when only tags are decoded.
    #[test]
    fn test_tags_roundtrip() -> Result<()> {
        use crate::cbq::{AttributeSet, Codec, CodecPolicy};
        use crate::{TagBuf, TagValue};
        let tags = |i: usize| {
            let mut b = TagBuf::new();
            // records 100..200 have none, so some blocks carry no tags column
            if !(100..200).contains(&i) {
                b.push_str(b"CB", format!("AAAC{}", i % 13).as_bytes())
                    .push_int(b"NM", i64::try_from(i).unwrap() * 7);
                if i.is_multiple_of(4) {
                    b.push_array(b"ML", &[i as u8; 5]);
                }
            }
            b
        };
        let policies = [
            CodecPolicy::Auto,
            CodecPolicy::Fixed(Codec::TagCols),
            CodecPolicy::Fixed(Codec::Zstd),
            CodecPolicy::Fixed(Codec::Stored),
        ];
        for policy in policies {
            let mut writer = ColumnarBlockWriter::new(Vec::new(), header(1024))?;
            writer.set_codec_policy(Attribute::Tags, policy)?;
            let mut local = ColumnarBlockWriter::new_headless(Vec::new(), header(1024))?;
            for i in 0..300 {
                let t = tags(i);
                let seq = b"ACGTACGT";
                let rec = record!(seq).tags(t.as_bytes());
                if i < 150 {
                    writer.push(rec)?
                } else {
                    local.push(rec)?
                };
            }
            writer.ingest(&mut local)?;
            writer.finish()?;

            for only_tags in [false, true] {
                let mut reader = Reader::new(Cursor::new(writer.inner.clone()))?;
                if only_tags {
                    reader.set_decode(AttributeSet::new(&[Attribute::Tags]));
                }
                let mut i = 0;
                while let Some(block) = reader.next_block()? {
                    for rec in block.records() {
                        assert_eq!(rec.tags().as_bytes(), tags(i).as_bytes(), "{policy:?} {i}");
                        i += 1;
                    }
                }
                assert_eq!(i, 300);
            }
            let mut reader = Reader::new(Cursor::new(writer.inner))?;
            let block = reader.next_block()?.unwrap();
            let rec = block.records().nth(3).unwrap();
            assert_eq!(rec.tags().get(b"NM"), Some(TagValue::Int(21)));
        }

        // malformed tags are refused at push and leave the writer usable
        let mut writer = ColumnarBlockWriter::new(Vec::new(), header(1024))?;
        assert!(writer.push(record!(b"ACGT").tags(b"CBZno-nul")).is_err());
        writer.push(record!(b"ACGT"))?;
        writer.finish()?;
        Ok(())
    }

    /// `ingest_completed` on a source with no completed blocks is a no-op for
    /// the global writer and preserves the source's incomplete block.
    #[test]
    fn test_ingest_completed_no_completed_blocks() -> Result<()> {
        // Large block size so a few small records never fill a block.
        let block_size = 1 << 20;
        let mut global = ColumnarBlockWriter::new(Vec::new(), header(block_size))?;
        let mut local = ColumnarBlockWriter::new_headless(Vec::new(), header(block_size))?;

        local.push(record!(b"ACGTACGTACGT"))?;
        assert!(
            local.inner_data().is_empty(),
            "no block should have flushed"
        );

        let records_before = local.block.num_records;
        global.ingest_completed(&mut local)?;

        assert_eq!(local.block.num_records, records_before);
        assert!(global.headers.is_empty());
        assert_eq!(global.block.num_records, 0);

        Ok(())
    }

    /// Names made only of letters tokenize to one string column; the file reads back.
    #[test]
    fn test_letter_only_names_roundtrip() -> Result<()> {
        let header = FileHeaderBuilder::new()
            .headers(true)
            .qualities(false)
            .build();
        let mut writer = ColumnarBlockWriter::new(Vec::new(), header)?;
        let names: Vec<Vec<u8>> = (0..100u8)
            .map(|i| vec![b'a' + i % 26, b'q', b'a' + i / 26 % 26])
            .collect();
        for name in &names {
            writer.push(
                SequencingRecord::new().segment(SequencingSegment::new(b"ACGT").header(name)),
            )?;
        }
        writer.finish()?;
        let mut reader = Reader::new(Cursor::new(writer.inner))?;
        let mut read = Vec::new();
        while let Some(block) = reader.next_block()? {
            read.extend(block.records().map(|r| r.seg_header(0).to_vec()));
        }
        assert_eq!(read, names);
        Ok(())
    }
}
