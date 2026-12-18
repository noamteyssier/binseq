use std::io::Read as _;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Mutex, PoisonError};
use std::{fs, io, path::Path, sync::Arc, thread};

use memmap2::Mmap;
use zstd::zstd_safe;

use crate::{
    BinseqRecord, ParallelProcessor, ParallelReader, Result,
    cbq::core::{
        AttributeSet, BlockHeader, BlockRange, ColumnarBlock, FileHeader, Index, IndexFooter,
        IndexHeader, Metadata, RefRecord, RefRecordIter, utils::extension_read,
    },
    cbq::{DEFAULT_MAX_BLOCK_SIZE, INDEX_MAGIC},
    error::CbqError,
};

/// Rejects a file whose `block_size` exceeds the reader's `limit`, naming the `setting`
/// that raises it.
fn check_block_size(header: &FileHeader, limit: u64, setting: &'static str) -> Result<()> {
    if header.block_size > limit {
        return Err(CbqError::BlockSizeExceedsLimit {
            block_size: header.block_size,
            limit,
            setting,
        }
        .into());
    }
    Ok(())
}

/// Read buffer of a stream [`Reader`]: blocks are often a few tens of KiB compressed, so
/// reading each block's header and body straight from the source costs several system
/// calls per block.
const READ_BUFFER_SIZE: usize = 1 << 20;

/// Compressed bytes of blocks a thread claims per turn at a stream's lock in parallel
/// decoding. Claiming one block per turn left threads waiting on the lock's handoff
/// (about 3 us per block, as long as reading the block); 256 KiB matched mmap at 16 threads.
const CLAIM_BYTES: usize = 256 << 10;

/// A streaming reader for CBQ files over any [`io::Read`] (pipes, sockets, stdin).
///
/// The reader buffers its input, so there is no need to wrap it in a
/// [`BufReader`](std::io::BufReader); it may read past the end of the CBQ data.
///
/// Blocks are decoded one at a time, so memory stays bounded by the block size.
/// The index trailer is read and checked when the stream ends; a stream that
/// ends without one is an error ([`CbqError::Truncated`]) unless
/// [`allow_truncated`](Self::allow_truncated) is set.
///
/// ```no_run
/// # fn main() -> binseq::Result<()> {
/// use binseq::{BinseqRecord, cbq::Reader};
/// let mut reader = Reader::new(std::io::stdin().lock())?;
/// while let Some(block) = reader.next_block()? {
///     for record in block.records() {
///         println!("{}", record.index());
///     }
/// }
/// # Ok(())
/// # }
/// ```
pub struct Reader<R: io::Read> {
    inner: io::BufReader<R>,
    block: ColumnarBlock,
    zbuf: Vec<u8>,
    dctx: zstd_safe::DCtx<'static>,
    /// Header and record range of the decoded block
    current: Option<(BlockHeader, BlockRange)>,
    /// Next record of the current block for [`next_record`](Self::next_record)
    cursor: usize,
    // Never mutate buffers or the projection of a partially consumed block.
    pending_decode: Option<AttributeSet>,
    pending_quality: Option<u8>,
    /// Records read so far
    num_records: u64,
    index: Option<Index>,
    allow_truncated: bool,
    /// Bytes consumed through the last complete block
    pos: u64,
    metadata: Metadata,
}
impl<R: io::Read> Reader<R> {
    /// Opens a stream, rejecting files whose `block_size` exceeds
    /// [`DEFAULT_MAX_BLOCK_SIZE`](crate::cbq::DEFAULT_MAX_BLOCK_SIZE).
    pub fn new(inner: R) -> Result<Self> {
        Self::with_max_block_size(inner, DEFAULT_MAX_BLOCK_SIZE)
    }

    /// Opens a stream, rejecting files whose `block_size` exceeds `max_block_size` bytes
    /// (which bounds the memory a block may take to decode). `u64::MAX` means unlimited.
    pub fn with_max_block_size(inner: R, max_block_size: u64) -> Result<Self> {
        let mut inner = io::BufReader::with_capacity(READ_BUFFER_SIZE, inner);
        let mut header_buf = [0u8; size_of::<FileHeader>()];
        inner.read_exact(&mut header_buf)?;
        let header = FileHeader::from_bytes(&header_buf)?;
        check_block_size(&header, max_block_size, "Reader::with_max_block_size")?;
        // bounded by `MAX_METADATA_LEN`, checked when parsing the header
        let mut metadata_buf = vec![0; header.metadata_len() as usize];
        inner.read_exact(&mut metadata_buf)?;
        let metadata = Metadata::decode(&metadata_buf)?;
        let mut block = ColumnarBlock::new(header);
        block.max_block_size = max_block_size;

        Ok(Self {
            inner,
            block,
            zbuf: Vec::new(),
            dctx: zstd_safe::DCtx::create(),
            current: None,
            cursor: 0,
            pending_decode: None,
            pending_quality: None,
            num_records: 0,
            index: None,
            allow_truncated: false,
            pos: header.data_start(),
            metadata,
        })
    }

    /// The file header.
    #[must_use]
    pub fn header(&self) -> &FileHeader {
        &self.block.header
    }

    /// The file's metadata (empty if it has none).
    #[must_use]
    pub fn metadata(&self) -> &Metadata {
        &self.metadata
    }

    /// Set the fallback quality for files without qualities, starting with the next block.
    pub fn set_default_quality_score(&mut self, score: u8) {
        self.pending_quality = Some(score);
    }

    /// Decode only `attributes` (and their dependencies); see [`AttributeSet`].
    /// Changes take effect when the next block is decoded.
    pub fn set_decode(&mut self, attributes: AttributeSet) {
        self.pending_decode = Some(attributes);
    }

    fn apply_pending_settings(&mut self) {
        if let Some(attributes) = self.pending_decode.take() {
            self.block.set_decode(attributes);
        }
        if let Some(score) = self.pending_quality.take() {
            self.block.set_default_quality_score(score);
        }
    }

    /// End quietly at the last complete block when the stream ends without its index
    /// (for example, a file whose writer crashed) instead of returning
    /// [`CbqError::Truncated`].
    pub fn allow_truncated(&mut self, allow: bool) {
        self.allow_truncated = allow;
    }

    /// The file's index, once the stream has been read to its end.
    #[must_use]
    pub fn index(&self) -> Option<&Index> {
        self.index.as_ref()
    }

    /// Reads and decodes the next block; `None` at the end of the stream.
    pub fn next_block(&mut self) -> Result<Option<BlockRef<'_>>> {
        let Some((header, range)) = self.next_raw_block()? else {
            self.current = None;
            return Ok(None);
        };
        // a block that fails to decode leaves no current block, so `next_record` moves on
        // to the next one instead of reading a half-decoded block
        self.current = None;
        self.apply_pending_settings();
        self.block
            .decompress_from_bytes(&self.zbuf, header, &mut self.dctx)?;
        self.current = Some((header, range));
        self.cursor = 0;
        Ok(Some(BlockRef {
            block: &self.block,
            header,
            range,
        }))
    }

    /// Reads the next record, decoding a new block when the current one is used up;
    /// `None` at the end of the stream.
    ///
    /// For throughput, prefer [`next_block`](Self::next_block) and iterate its records.
    pub fn next_record(&mut self) -> Result<Option<RefRecord<'_>>> {
        loop {
            if let Some((_, range)) = self.current
                && self.cursor < self.block.num_records
            {
                self.cursor += 1;
                return Ok(self.block.iter_records(range).nth(self.cursor - 1));
            }
            if self.next_block()?.is_none() {
                return Ok(None);
            }
        }
    }

    /// Reads the next block's stored bytes into `zbuf` and counts its records.
    fn next_raw_block(&mut self) -> Result<Option<(BlockHeader, BlockRange)>> {
        let offset = self.pos;
        let Some(header) = self.read_raw_block()? else {
            return Ok(None);
        };
        // untrusted until the block decodes, which checks it against the block's size
        self.num_records = self
            .num_records
            .checked_add(header.num_records)
            .ok_or(CbqError::MalformedBlock("record count overflows"))?;
        Ok(Some((header, BlockRange::new(offset, self.num_records))))
    }

    /// Decodes blocks on `num_threads` threads, passing the records in `range` to
    /// `processor`. Threads take turns reading about [`CLAIM_BYTES`] of blocks from the
    /// stream and decode them outside the lock.
    ///
    /// Returns the stream's record count if it was read to its end.
    fn process_stream<P: ParallelProcessor>(
        mut self,
        processor: &P,
        num_threads: usize,
        range: Range<usize>,
    ) -> Result<Option<usize>>
    where
        R: Send,
    {
        struct Shared<R: io::Read> {
            reader: Reader<R>,
            /// No more blocks will be handed out (end of stream, end of range or an error)
            stop: bool,
            /// The stream was read to its end
            exhausted: bool,
        }

        let num_threads = crate::parallel::clamp_threads(num_threads);
        self.apply_pending_settings();
        let template = self.block.clone(); // carries the decode settings
        let shared = Mutex::new(Shared {
            reader: self,
            stop: false,
            exhausted: false,
        });
        let lock = || shared.lock().unwrap_or_else(PoisonError::into_inner);
        // Set with `stop` on an error; checked per block, as a claim may hold many.
        let failed = &AtomicBool::new(false);
        let range = &range;

        thread::scope(|s| -> Result<()> {
            let handles: Vec<_> = (0..num_threads)
                .map(|_| {
                    let mut block = template.clone();
                    let mut proc = processor.clone();
                    s.spawn(move || -> Result<()> {
                        let mut dctx = zstd_safe::DCtx::create();
                        // blocks claimed in one turn at the lock, and buffers to reuse for them
                        let mut batch: Vec<(BlockHeader, BlockRange, Vec<u8>)> = Vec::new();
                        let mut spare: Vec<Vec<u8>> = Vec::new();
                        let mut work = || -> Result<()> {
                            loop {
                                {
                                    let mut g = lock();
                                    let mut claimed = 0;
                                    while !g.stop && claimed < CLAIM_BYTES {
                                        let Some((header, b_range)) = g.reader.next_raw_block()?
                                        else {
                                            g.stop = true;
                                            g.exhausted = true;
                                            break;
                                        };
                                        let end = b_range.cumulative_records as usize;
                                        if end - header.num_records as usize >= range.end
                                            || (range.is_empty() && end >= range.end)
                                        {
                                            g.stop = true;
                                            break;
                                        }
                                        if end <= range.start {
                                            continue; // before the range: read, never decoded
                                        }
                                        let mut zbuf = spare.pop().unwrap_or_default();
                                        std::mem::swap(&mut g.reader.zbuf, &mut zbuf);
                                        claimed += zbuf.len();
                                        batch.push((header, b_range, zbuf));
                                    }
                                }
                                if batch.is_empty() {
                                    return Ok(());
                                }
                                for (header, b_range, zbuf) in batch.drain(..) {
                                    if failed.load(Ordering::Relaxed) {
                                        return Ok(());
                                    }
                                    block.decompress_from_bytes(&zbuf, header, &mut dctx)?;
                                    spare.push(zbuf);
                                    for record in block.iter_records(b_range) {
                                        if range.contains(&(record.index() as usize)) {
                                            proc.process_record(record)?;
                                        }
                                    }
                                    proc.on_batch_complete()?;
                                }
                            }
                        };
                        let res = work().and_then(|()| proc.on_thread_complete());
                        if let Err(e) = &res {
                            failed.store(true, Ordering::Relaxed); // the other threads stop at their next block
                            lock().stop = true;
                            proc.on_thread_error(e);
                        }
                        res
                    })
                })
                .collect();
            handles.into_iter().try_for_each(|h| h.join().unwrap())
        })?;

        let shared = shared.into_inner().unwrap_or_else(PoisonError::into_inner);
        Ok(shared
            .exhausted
            .then_some(shared.reader.num_records as usize))
    }

    /// Reads the next block's header and stored column bytes into `zbuf`, or the index
    /// at the end of the stream (returning `None`).
    fn read_raw_block(&mut self) -> Result<Option<BlockHeader>> {
        if self.index.is_some() {
            return Ok(None);
        }
        match self.try_read_raw_block() {
            Err(crate::Error::IoError(e)) if e.kind() == io::ErrorKind::UnexpectedEof => {
                if self.allow_truncated {
                    Ok(None)
                } else {
                    Err(CbqError::Truncated { offset: self.pos }.into())
                }
            }
            other => other,
        }
    }

    fn try_read_raw_block(&mut self) -> Result<Option<BlockHeader>> {
        let mut iheader_buf = [0u8; IndexHeader::V1_LEN];
        self.inner.read_exact(&mut iheader_buf)?;

        if iheader_buf.starts_with(INDEX_MAGIC) {
            self.index = Some(self.read_index(&iheader_buf)?);
            return Ok(None);
        }
        // read enough of the block header to learn its length, then the rest of it
        let mut header_buf = iheader_buf.to_vec();
        header_buf.resize(BlockHeader::PEEK_LEN, 0);
        self.inner
            .read_exact(&mut header_buf[iheader_buf.len()..])?;
        let header_len = BlockHeader::encoded_len_from(&header_buf)?;
        header_buf.resize(header_len, 0);
        self.inner
            .read_exact(&mut header_buf[BlockHeader::PEEK_LEN..])?;

        let header = BlockHeader::from_bytes(&header_buf)?;
        extension_read(&mut self.inner, &mut self.zbuf, header.block_len())?;
        self.pos += (header_len + header.block_len()) as u64;

        Ok(Some(header))
    }

    /// Reads the index trailer whose first bytes are `prefix`.
    fn read_index(&mut self, prefix: &[u8]) -> Result<Index> {
        let version = self.block.header.version;
        let mut buf = prefix.to_vec();
        buf.resize(IndexHeader::encoded_len(version), 0);
        self.inner.read_exact(&mut buf[prefix.len()..])?;
        let header = IndexHeader::from_bytes(&buf, version)?;

        // `z_bytes` is untrusted: grow with the bytes the stream actually holds
        let z_len = usize::try_from(header.z_bytes)
            .map_err(|_| CbqError::MalformedIndex("index size overflows usize"))?;
        extension_read(&mut self.inner, &mut buf, z_len)?;
        // block offsets (and so the index size) are bounded by the bytes before the index
        let index = header.decode(&buf, &self.block.header, self.pos)?;

        let mut footer_buf = [0u8; size_of::<IndexFooter>()];
        self.inner.read_exact(&mut footer_buf)?;
        IndexFooter::from_bytes(&footer_buf)?;

        Ok(index)
    }
}

/// Decodes a stream on several threads; see [`ParallelReader`].
///
/// Threads take turns reading a few blocks (about 256 KiB) from the stream; decoding runs in
/// parallel. Records before a range's start are read but not decoded, and reading
/// stops once the range is done. A range past the end of the stream is reported as
/// an error after the stream's records in it have been processed.
impl<R: io::Read + Send> ParallelReader for Reader<R> {
    fn process_parallel<P: ParallelProcessor>(
        self,
        processor: P,
        num_threads: usize,
    ) -> Result<()> {
        self.process_stream(&processor, num_threads, 0..usize::MAX)?;
        Ok(())
    }

    fn process_parallel_range<P: ParallelProcessor>(
        self,
        processor: P,
        num_threads: usize,
        range: Range<usize>,
    ) -> Result<()> {
        // the record count is unknown until the end, so only `start <= end` is checked up front
        crate::parallel::validate_range(usize::MAX, &range)?;
        if let Some(total) = self.process_stream(&processor, num_threads, range.clone())? {
            crate::parallel::validate_range(total, &range)?;
        }
        Ok(())
    }
}

/// A decoded block from a [`Reader`] or [`MmapReader`].
#[derive(Clone, Copy)]
pub struct BlockRef<'a> {
    block: &'a ColumnarBlock,
    header: BlockHeader,
    range: BlockRange,
}
impl<'a> BlockRef<'a> {
    /// The block's header (record count and column directory).
    #[must_use]
    pub fn header(&self) -> &BlockHeader {
        &self.header
    }

    /// Number of records in this block.
    #[must_use]
    pub fn num_records(&self) -> usize {
        self.block.num_records
    }

    /// The block's records; [`RefRecord::index`](crate::BinseqRecord::index) is the
    /// record's position in the whole stream.
    #[must_use]
    pub fn records(&self) -> RefRecordIter<'a> {
        self.block.iter_records(self.range)
    }
}

/// A memory-mapped reader for CBQ files.
pub struct MmapReader {
    inner: Arc<Mmap>,
    index: Arc<Index>,
    metadata: Arc<Metadata>,

    /// Reusable record block
    block: ColumnarBlock,

    /// Reusable decompression context
    dctx: zstd_safe::DCtx<'static>,
}
impl Clone for MmapReader {
    fn clone(&self) -> Self {
        Self {
            inner: self.inner.clone(),
            index: self.index.clone(),
            metadata: self.metadata.clone(),
            block: self.block.clone(),
            dctx: zstd_safe::DCtx::create(),
        }
    }
}
impl MmapReader {
    /// Opens a file, rejecting it if its `block_size` exceeds
    /// [`DEFAULT_MAX_BLOCK_SIZE`](crate::cbq::DEFAULT_MAX_BLOCK_SIZE).
    pub fn new<P: AsRef<Path>>(path: P) -> Result<Self> {
        Self::with_max_block_size(path, DEFAULT_MAX_BLOCK_SIZE)
    }

    /// Opens a file, rejecting it if its `block_size` exceeds `max_block_size` bytes
    /// (which bounds the memory a block may take to decode). `u64::MAX` means unlimited.
    pub fn with_max_block_size<P: AsRef<Path>>(path: P, max_block_size: u64) -> Result<Self> {
        let file = fs::File::open(path)?;

        // Load the mmap
        let inner = unsafe { Mmap::map(&file) }?;

        let header = FileHeader::from_bytes(&inner)?;
        check_block_size(&header, max_block_size, "MmapReader::with_max_block_size")?;
        let metadata_bytes = usize::try_from(header.data_start())
            .ok()
            .and_then(|end| inner.get(size_of::<FileHeader>()..end))
            .ok_or(CbqError::MalformedMetadata("truncated section"))?;
        let metadata = Metadata::decode(metadata_bytes)?;
        let index = Index::load(&inner, &header)?;
        let mut block = ColumnarBlock::new(header);
        block.max_block_size = max_block_size;

        Ok(Self {
            inner: Arc::new(inner),
            index: Arc::new(index),
            metadata: Arc::new(metadata),
            block,
            dctx: zstd_safe::DCtx::create(),
        })
    }

    /// Update the default quality score for this reader
    pub fn set_default_quality_score(&mut self, score: u8) {
        self.block.set_default_quality_score(score);
    }

    /// Decode only `attributes` (and their dependencies); see [`AttributeSet`].
    pub fn set_decode(&mut self, attributes: AttributeSet) {
        self.block.set_decode(attributes);
    }

    #[must_use]
    pub fn header(&self) -> FileHeader {
        self.block.header
    }

    #[must_use]
    pub fn num_segments(&self) -> usize {
        self.block.header.num_segments()
    }

    /// The file's metadata (empty if it has none).
    #[must_use]
    pub fn metadata(&self) -> &Metadata {
        &self.metadata
    }

    /// Returns true if records have more than one segment.
    #[deprecated(since = "0.12.0", note = "use `num_segments()`")]
    #[must_use]
    pub fn is_paired(&self) -> bool {
        self.num_segments() > 1
    }

    #[must_use]
    pub fn num_records(&self) -> usize {
        self.index.num_records()
    }

    #[must_use]
    pub fn num_blocks(&self) -> usize {
        self.index.num_blocks()
    }

    #[must_use]
    pub fn index(&self) -> &Index {
        &self.index
    }

    /// Decode zero-based block `i` using the current [`Self::set_decode`] projection.
    /// Records retain their absolute IDs. The returned block borrows the reader's
    /// buffers until the next mutable access. Reads may repeat or arrive in any order.
    /// Use [`Index::block_for_record`] to locate a record before decoding.
    ///
    /// # Errors
    /// As [`Self::block_header`] for an invalid block number or header, plus
    /// [`CbqError::MalformedIndex`] if the block and index record counts differ,
    /// or a failure decoding the requested columns.
    pub fn read_block(&mut self, i: usize) -> Result<BlockRef<'_>> {
        let header = self.block_header(i)?;
        let range = self.index.ranges[i];
        if self.index.record_range(i).map(|r| r.end - r.start) != Some(header.num_records) {
            return Err(CbqError::MalformedIndex("block and index record counts differ").into());
        }
        let truncated = || CbqError::MalformedBlock("truncated block");
        let header_end = range.offset as usize + header.encoded_len();
        let block_data_slice = header_end
            .checked_add(header.block_len())
            .and_then(|end| self.inner.get(header_end..end))
            .ok_or_else(truncated)?;
        self.block
            .decompress_from_bytes(block_data_slice, header, &mut self.dctx)?;
        Ok(BlockRef {
            block: &self.block,
            header,
            range,
        })
    }

    /// Parses the header of block `i` (in index order) without decoding the block.
    ///
    /// Takes `&self`, so threads can each read a share of the blocks from a clone.
    ///
    /// # Errors
    /// [`CbqError::MalformedBlock`] if `i` is out of range or the header is truncated.
    pub fn block_header(&self, i: usize) -> Result<BlockHeader> {
        let truncated = || CbqError::MalformedBlock("truncated block");
        let range = self
            .index
            .ranges
            .get(i)
            .ok_or(CbqError::MalformedBlock("block number out of range"))?;
        BlockHeader::from_bytes(
            self.inner
                .get(range.offset as usize..)
                .ok_or_else(truncated)?,
        )
    }

    /// Iterate over block headers in the CBQ file.
    ///
    /// Note: This requires reading slices from the file so it will be IO-bound.
    pub fn iter_block_headers(&self) -> impl Iterator<Item = Result<BlockHeader>> {
        (0..self.num_blocks()).map(|i| self.block_header(i))
    }

    /// Tells the OS the mapping will be read at random (`MADV_RANDOM`), turning off
    /// readahead. Speeds up scans of block headers alone on cold files, where readahead
    /// would otherwise pull in the block data between them; slows down decoding records.
    /// The mapping is shared, so this applies to every clone of the reader.
    /// Does nothing on non-unix platforms.
    pub fn advise_random(&self) -> Result<()> {
        #[cfg(unix)]
        self.inner.advise(memmap2::Advice::Random)?;
        Ok(())
    }
}
impl ParallelReader for MmapReader {
    fn process_parallel<P: ParallelProcessor>(
        self,
        processor: P,
        num_threads: usize,
    ) -> crate::Result<()> {
        let num_records = self.num_records();
        self.process_parallel_range(processor, num_threads, 0..num_records)
    }

    fn process_parallel_range<P: ParallelProcessor>(
        self,
        processor: P,
        num_threads: usize,
        range: std::ops::Range<usize>,
    ) -> crate::Result<()> {
        let num_threads = crate::parallel::clamp_threads(num_threads);

        // validate range
        let total_records = self.num_records();
        crate::parallel::validate_range(total_records, &range)?;

        if range.is_empty() {
            return Ok(());
        }
        // The range is nonempty and half-open. Locate both endpoints without
        // visiting or allocating entries for the rest of the index.
        let locate = |id: usize| {
            self.index
                .block_for_record(id as u64)
                .ok_or(CbqError::MalformedIndex("missing record range"))
        };
        let first = locate(range.start)?;
        let last = locate(range.end - 1)?;
        let num_blocks = last - first + 1;
        let range = &range;
        // Threads claim blocks one at a time, so a slow thread (e.g. sharing a core
        // under SMT) takes fewer blocks instead of finishing last.
        let next_block = AtomicUsize::new(0);
        let next_block = &next_block;
        thread::scope(|s| -> crate::Result<()> {
            let mut handles = Vec::new();
            for _ in 0..num_threads.min(num_blocks) {
                let mut t_reader = self.clone();
                let mut t_proc = processor.clone();

                let thread_handle = s.spawn(move || -> crate::Result<()> {
                    let res = (|| -> crate::Result<()> {
                        loop {
                            let offset = next_block.fetch_add(1, Ordering::Relaxed);
                            if offset >= num_blocks {
                                break;
                            }
                            for record in t_reader.read_block(first + offset)?.records() {
                                let global_record_idx = record.index() as usize;

                                // Only process records within our specified range
                                if global_record_idx >= range.start && global_record_idx < range.end
                                {
                                    t_proc.process_record(record)?;
                                }
                            }
                            t_proc.on_batch_complete()?;
                        }
                        t_proc.on_thread_complete()
                    })();
                    if let Err(e) = &res {
                        // the other threads stop at their next claim
                        next_block.store(num_blocks, Ordering::Relaxed);
                        t_proc.on_thread_error(e);
                    }
                    res
                });
                handles.push(thread_handle);
            }

            handles.into_iter().try_for_each(|h| h.join().unwrap())
        })
    }
}
#[cfg(test)]
mod tests {
    use std::io::Write;

    use tempfile::NamedTempFile;

    use super::*;
    use crate::BinseqRecord;

    const TEST_CBQ_FILE: &str = "./data/subset.cbq";

    fn two_blocks() -> Result<Vec<u8>> {
        use crate::{
            SequencingRecord, SequencingSegment, TagBuf,
            cbq::{ColumnarBlockWriter, FileHeaderBuilder},
        };

        let header = FileHeaderBuilder::new().qualities(false).build();
        let mut writer = ColumnarBlockWriter::new(Vec::new(), header)?;
        let mut tags = TagBuf::new();
        tags.push_str(b"CB", b"ACGT");
        for _ in 0..2 {
            for _ in 0..3 {
                writer.push(
                    SequencingRecord::new()
                        .segment(SequencingSegment::new(b"ACTNG!").header(b"read"))
                        .tags(tags.as_bytes()),
                )?;
            }
            writer.flush()?;
        }
        writer.finish()?;
        Ok(writer.inner_data().to_vec())
    }

    #[test]
    fn test_v2_projection_changes_at_block_boundary() -> Result<()> {
        let bytes = two_blocks()?;
        for initially_enabled in [false, true] {
            let mut reader = Reader::new(bytes.as_slice())?;
            let projection = |enabled| {
                if enabled {
                    AttributeSet::ALL
                } else {
                    AttributeSet::new(&[])
                }
            };
            reader.set_decode(projection(initially_enabled));
            for i in 0..6 {
                if i == 1 {
                    reader.set_decode(projection(!initially_enabled));
                }
                let r = reader.next_record()?.unwrap();
                let enabled = (i < 3) == initially_enabled;
                let expected: &[u8] = if enabled { b"read" } else { b"" };
                assert_eq!(r.seg_header(0), expected);
            }
        }
        Ok(())
    }

    #[test]
    fn test_v2_quality_changes_at_block_boundary() -> Result<()> {
        let bytes = two_blocks()?;
        let mut reader = Reader::new(bytes.as_slice())?;
        reader.set_default_quality_score(b'A');
        for i in 0..6 {
            if i == 1 {
                reader.set_default_quality_score(b'B');
            }
            let r = reader.next_record()?.unwrap();
            assert_eq!(r.seg_qual(0), &[if i < 3 { b'A' } else { b'B' }; 6]);
        }
        let bytes = make_small_cbq();
        let mut reader = Reader::new(bytes.as_slice())?;
        reader.next_record()?;
        reader.set_default_quality_score(b'B');
        while let Some(r) = reader.next_record()? {
            assert_eq!(r.seg_qual(0), &[b'I'; 30]);
        }
        Ok(())
    }

    #[derive(Clone, Default)]
    struct CheckV2 {
        ids: Arc<Mutex<Vec<u64>>>,
        batches: Arc<AtomicUsize>,
    }
    impl ParallelProcessor for CheckV2 {
        fn process_record<R: BinseqRecord>(&mut self, r: R) -> Result<()> {
            assert_eq!(r.seg_seq(0), b"ACTNG!");
            assert_eq!(r.seg_header(0), b"read");
            assert_eq!(r.tags().as_bytes(), b"CBZACGT\0");
            self.ids.lock().unwrap().push(r.index());
            Ok(())
        }
        fn on_batch_complete(&mut self) -> Result<()> {
            self.batches.fetch_add(1, Ordering::Relaxed);
            Ok(())
        }
    }

    #[test]
    fn test_v2_ranges() -> Result<()> {
        let bytes = two_blocks()?;
        let mapped = mmap(&bytes)?;
        assert_eq!(mapped.num_blocks(), 2);
        for (range, batches) in [
            (0..3, 1),
            (2..4, 2),
            (3..6, 1),
            (0..0, 0),
            (2..2, 0),
            (6..6, 0),
        ] {
            for stream in [false, true] {
                let check = CheckV2::default();
                if stream {
                    Reader::new(bytes.as_slice())?.process_parallel_range(
                        check.clone(),
                        2,
                        range.clone(),
                    )?;
                } else {
                    mapped
                        .clone()
                        .process_parallel_range(check.clone(), 2, range.clone())?;
                }
                let mut ids = check.ids.lock().unwrap();
                ids.sort_unstable();
                assert!(ids.iter().copied().eq(range.clone().map(|i| i as u64)));
                assert_eq!(
                    check.batches.load(Ordering::Relaxed),
                    batches,
                    "{range:?}, stream={stream}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn indexed_projection_and_order() -> Result<()> {
        use crate::cbq::{Attribute, AttributeSet, ColumnarBlockWriter, FileHeaderBuilder};
        let mut empty = ColumnarBlockWriter::new(Vec::new(), FileHeaderBuilder::new().build())?;
        empty.finish()?;
        assert!(mmap(empty.inner_data())?.read_block(0).is_err());
        let bytes = two_blocks()?;
        for mut reader in [mmap(&bytes)?, MmapReader::new(TEST_CBQ_FILE)?] {
            let last = reader.num_blocks() - 1;
            for i in [last, 0, last, last, 0] {
                let range = reader.index().record_range(i).unwrap();
                reader.set_decode(AttributeSet::new(&[Attribute::SeqLen]));
                let block = reader.read_block(i)?;
                assert!(block.records().map(|r| r.index()).eq(range.clone()));
                assert!(block.records().all(|r| r.seg_seq(0).is_empty()));
                reader.set_decode(AttributeSet::new(&[Attribute::Seq]));
                let block = reader.read_block(i)?;
                assert!(block.records().map(|r| r.index()).eq(range.clone()));
                assert!(
                    block
                        .records()
                        .all(|r| r.seg_seq(0).len() == r.seg_len(0) && !r.seg_seq(0).is_empty())
                );
                assert_eq!(reader.index().block_for_record(range.start), Some(i));
                assert_eq!(reader.index().block_for_record(range.end - 1), Some(i));
            }
            assert!(reader.read_block(last + 1).is_err());
            assert!(reader.read_block(usize::MAX).is_err());
        }
        let mut damaged = bytes;
        let reader = mmap(&damaged)?;
        let offset = reader.index().iter_blocks().nth(1).unwrap().offset() as usize;
        damaged[offset + reader.block_header(1)?.encoded_len()] ^= 1;
        let mut reader = mmap(&damaged)?;
        assert!(reader.read_block(1).is_err());
        assert_eq!(reader.read_block(0)?.num_records(), 3);
        let mut inconsistent = MmapReader::new(TEST_CBQ_FILE)?;
        Arc::make_mut(&mut inconsistent.index).ranges[0].cumulative_records += 1;
        assert!(inconsistent.read_block(0).is_err());
        assert!(inconsistent.read_block(1).is_err());
        Ok(())
    }

    // ==================== Version 1 compatibility ====================

    /// The fixture is a version 1 file: pin its decoded contents so the legacy read
    /// path stays byte-exact (digest recorded from binseq 0.11.0, which wrote it).
    #[test]
    fn test_v1_fixture_decodes_identically() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        assert_eq!(reader.header().version, 1);
        assert!(
            reader
                .iter_block_headers()
                .all(|h| h.unwrap().version() == 1)
        );

        let mut file = std::fs::File::open(TEST_CBQ_FILE).unwrap();
        let mut stream = Reader::new(&mut file).unwrap();
        let mut hasher = xxhash_rust::xxh3::Xxh3::new();
        let mut cumulative = 0;
        while let Some(block) = stream.next_block().unwrap() {
            cumulative += block.num_records() as u64;
            for rec in block.records() {
                for part in [
                    rec.seg_header(0),
                    rec.seg_seq(0),
                    rec.seg_qual(0),
                    rec.seg_header(1),
                    rec.seg_seq(1),
                    rec.seg_qual(1),
                ] {
                    hasher.update(&(part.len() as u64).to_le_bytes());
                    hasher.update(part);
                }
            }
        }
        assert_eq!(cumulative, reader.num_records() as u64);
        assert_eq!(hasher.digest(), V1_FIXTURE_DIGEST);
    }

    const V1_FIXTURE_DIGEST: u64 = 16_703_204_984_403_897_397;

    #[test]
    fn test_v1_fixture_decodes_sequences_only() {
        let mut full = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let mut seq = full.clone();
        seq.set_decode(AttributeSet::new(&[crate::cbq::Attribute::Seq]));
        for i in 0..full.num_blocks() {
            let pairs = full
                .read_block(i)
                .unwrap()
                .records()
                .zip(seq.read_block(i).unwrap().records());
            for (f, s) in pairs {
                assert_eq!((f.seg_seq(0), f.seg_seq(1)), (s.seg_seq(0), s.seg_seq(1)));
                assert!(s.seg_qual(0).is_empty() && s.seg_header(0).is_empty());
            }
        }
    }

    // ==================== MmapReader Basic Tests ====================

    #[test]
    fn test_mmap_reader_new() {
        let reader = MmapReader::new(TEST_CBQ_FILE);
        assert!(reader.is_ok(), "Failed to create CBQ reader");
    }

    #[test]
    fn test_mmap_reader_num_records() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let num_records = reader.num_records();
        assert!(num_records > 0, "Expected non-zero records");
    }

    #[test]
    fn test_mmap_reader_num_segments() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        // The fixture file contains paired records
        assert_eq!(reader.num_segments(), 2);
    }

    #[test]
    fn test_mmap_reader_header_access() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let header = reader.header();
        assert!(header.block_size > 0, "Expected non-zero block size");
    }

    #[test]
    fn test_mmap_reader_index_access() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let index = reader.index();
        assert!(index.num_records() > 0, "Index should have records");
    }

    #[test]
    fn test_mmap_reader_num_blocks() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let num_blocks = reader.num_blocks();
        assert!(num_blocks > 0, "Should have at least one block");
    }

    #[test]
    fn test_block_header_by_index() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        reader.advise_random().unwrap();
        for (i, (h, range)) in reader
            .iter_block_headers()
            .zip(reader.index().iter_blocks())
            .enumerate()
        {
            let h = h.unwrap();
            assert_eq!(h.num_records, reader.block_header(i).unwrap().num_records);
            assert!(range.offset() > 0);
        }
        assert!(reader.block_header(reader.num_blocks()).is_err());
    }

    // ==================== Empty File Tests ====================

    fn make_empty_cbq() -> Vec<u8> {
        use crate::cbq::{ColumnarBlockWriter, core::FileHeaderBuilder};
        let header = FileHeaderBuilder::new()
            .paired(false)
            .headers(false)
            .qualities(false)
            .flags(false)
            .block_size(64)
            .build();
        let mut writer = ColumnarBlockWriter::new(Vec::new(), header).unwrap();
        writer.finish().unwrap();
        writer.inner_data().to_vec()
    }

    /// A CBQ file containing zero records (e.g. produced when an upstream
    /// filter discards every read) has an empty index. Reading the index
    /// back must not fail.
    #[test]
    fn test_read_index_empty_file() {
        use std::io::Cursor;

        let empty_cbq = make_empty_cbq();
        let mut reader = Reader::new(Cursor::new(empty_cbq)).unwrap();
        assert!(reader.next_block().unwrap().is_none());
        let index = reader.index().expect("index should exist");
        assert_eq!(index.num_records(), 0);
        assert_eq!(index.num_blocks(), 0);
    }

    #[test]
    fn test_read_index_empty_file_mmap() {
        let empty_cbq = make_empty_cbq();

        let ntf = NamedTempFile::new().unwrap();
        let (mut tmpfile, tmppath) = ntf.into_parts();
        tmpfile.write_all(&empty_cbq).unwrap();

        let reader = MmapReader::new(tmppath).unwrap();
        let index = reader.index();
        assert_eq!(index.num_records(), 0);
        assert_eq!(index.num_blocks(), 0);
    }

    // ==================== Corrupt / Truncated File Tests ====================

    /// A small v2 file with several blocks, written at zstd level 5.
    fn make_small_cbq() -> Vec<u8> {
        make_cbq(&Metadata::new())
    }

    /// 20 records in several blocks, after `metadata`.
    fn make_cbq(metadata: &Metadata) -> Vec<u8> {
        use crate::{
            SequencingRecord, SequencingSegment, cbq::ColumnarBlockWriter, cbq::FileHeaderBuilder,
        };
        let header = FileHeaderBuilder::new().block_size(256).build();
        let mut writer = ColumnarBlockWriter::with_metadata(Vec::new(), header, metadata).unwrap();
        writer.set_compression_level(5).unwrap();
        for i in 0..20u8 {
            let seq = [b"ACGT"[i as usize % 4]; 30];
            let record = SequencingRecord::new().segment(
                SequencingSegment::new(&seq)
                    .qual(&[b'I'; 30])
                    .header(b"read"),
            );
            writer.push(record).unwrap();
        }
        writer.finish().unwrap();
        writer.inner_data().to_vec()
    }

    /// Reads every block and the index from a stream, as a streaming consumer would.
    fn stream_all(bytes: &[u8]) -> Result<Index> {
        let mut reader = Reader::new(bytes)?;
        while reader.next_block()?.is_some() {}
        Ok(reader
            .index()
            .expect("a complete stream has an index")
            .clone())
    }

    #[test]
    fn test_small_file_roundtrip_and_levels() {
        let bytes = make_small_cbq();
        let header = FileHeader::from_bytes(&bytes).unwrap();
        let index = Index::load(&bytes, &header).unwrap();
        assert!(index.num_blocks() > 1);
        assert_eq!(index.num_records(), 20);
        assert_eq!(stream_all(&bytes).unwrap().num_records(), 20);

        let mut reader = Reader::new(bytes.as_slice()).unwrap();
        let block = reader.next_block().unwrap().unwrap();
        for (_, column) in block.header().columns() {
            let expected = if column.codec() == Ok(crate::cbq::Codec::Zstd) {
                5
            } else {
                0
            };
            assert_eq!(column.codec_param(), expected);
        }
    }

    #[test]
    fn test_index_corruption_detected() {
        let bytes = make_small_cbq();
        let footer = IndexFooter::from_bytes(&bytes[bytes.len() - 16..]).unwrap();
        let z_start = bytes.len() - 16 - footer.bytes as usize;
        for i in z_start..bytes.len() - 16 {
            let mut bad = bytes.clone();
            bad[i] ^= 0x01;
            assert!(
                Index::load(&bad, &FileHeader::from_bytes(&bytes).unwrap()).is_err(),
                "byte {i}"
            );
            assert!(stream_all(&bad).is_err(), "byte {i}");
        }
        // an oversized footer length errors instead of underflowing
        let mut bad = bytes.clone();
        let n = bad.len();
        bad[n - 16..n - 8].copy_from_slice(&u64::MAX.to_le_bytes());
        assert!(Index::load(&bad, &FileHeader::from_bytes(&bytes).unwrap()).is_err());
    }

    #[test]
    fn test_block_size_limit() {
        // the v1 fixture, claiming a 6 GiB block_size (version 1 headers have no checksum)
        let mut bytes = std::fs::read(TEST_CBQ_FILE).unwrap();
        bytes[24..32].copy_from_slice(&(6u64 << 30).to_le_bytes());
        let mut file = NamedTempFile::new().unwrap();
        file.write_all(&bytes).unwrap();

        let err = MmapReader::new(file.path()).err().unwrap().to_string();
        assert!(err.contains("MmapReader::with_max_block_size"), "{err}");
        let err = Reader::new(bytes.as_slice()).err().unwrap().to_string();
        assert!(err.contains("Reader::with_max_block_size"), "{err}");

        let reader = MmapReader::with_max_block_size(file.path(), u64::MAX).unwrap();
        let expected = MmapReader::new(TEST_CBQ_FILE).unwrap().num_records();
        assert_eq!(reader.num_records(), expected);
        let mut reader = Reader::with_max_block_size(bytes.as_slice(), 6 << 30).unwrap();
        while reader.next_block().unwrap().is_some() {}
        assert!(reader.index().is_some());
    }

    #[test]
    fn test_stream_index_size_bounded() {
        // an index claiming more bytes than precede it errors before decompressing
        let mut bytes = make_small_cbq();
        let footer = IndexFooter::from_bytes(&bytes[bytes.len() - 16..]).unwrap();
        let header_start = bytes.len() - 16 - footer.bytes as usize - 32;
        bytes[header_start + 8..header_start + 16].copy_from_slice(&(1u64 << 40).to_le_bytes());
        let err = stream_all(&bytes).err().unwrap().to_string();
        assert!(err.contains("invalid uncompressed size"), "{err}");
    }

    /// With `allow_truncated`, any cut after the file header reads the complete blocks
    /// before it and stops quietly.
    #[test]
    fn test_allow_truncated_recovers_complete_blocks() {
        let bytes = make_small_cbq();
        let header = FileHeader::from_bytes(&bytes).unwrap();
        let index = Index::load(&bytes, &header).unwrap();
        let blocks: Vec<_> = index.iter_blocks().collect();
        let footer = IndexFooter::from_bytes(&bytes[bytes.len() - 16..]).unwrap();
        let index_start = bytes.len()
            - size_of::<IndexFooter>()
            - footer.bytes as usize
            - IndexHeader::encoded_len(header.version);
        for len in size_of::<FileHeader>()..bytes.len() {
            let mut reader = Reader::new(&bytes[..len]).unwrap();
            reader.allow_truncated(true);
            let mut n = 0;
            while let Some(block) = reader.next_block().unwrap() {
                n += block.num_records() as u64;
            }
            // the complete blocks are those whose end lies within the cut
            let ends = blocks.iter().skip(1).map(|b| b.offset as usize);
            let complete = ends
                .chain([index_start])
                .zip(&blocks)
                .filter(|(end, _)| *end <= len);
            let expected = complete.last().map_or(0, |(_, b)| b.cumulative_records);
            if reader.index().is_none() {
                assert_eq!(n, expected, "len {len}");
            }
        }
    }

    /// `next_record` yields the same records, with the same global indices, as `next_block`.
    #[test]
    fn test_next_record_matches_next_block() {
        let bytes = make_small_cbq();
        let mut by_block = Vec::new();
        let mut reader = Reader::new(bytes.as_slice()).unwrap();
        while let Some(block) = reader.next_block().unwrap() {
            by_block.extend(block.records().map(|r| (r.index(), r.seg_seq(0).to_vec())));
        }
        let mut by_record = Vec::new();
        let mut reader = Reader::new(bytes.as_slice()).unwrap();
        while let Some(r) = reader.next_record().unwrap() {
            by_record.push((r.index(), r.seg_seq(0).to_vec()));
        }
        assert_eq!(by_block.len(), 20);
        assert_eq!(by_block, by_record);
        assert_eq!(reader.index().unwrap().num_records(), 20);
    }

    fn sample_metadata() -> Metadata {
        let mut metadata = Metadata::new();
        metadata.insert("segment.0", "R1").unwrap();
        metadata.insert("sample", "pbmc_1k").unwrap();
        metadata
    }

    /// Opens `bytes` with the mmap reader, through a temporary file.
    fn mmap(bytes: &[u8]) -> Result<MmapReader> {
        let mut file = NamedTempFile::new().unwrap();
        file.write_all(bytes).unwrap();
        MmapReader::new(file.path())
    }

    /// Both readers return the metadata and skip it to find the blocks.
    #[test]
    fn test_metadata_roundtrip() {
        let metadata = sample_metadata();
        let bytes = make_cbq(&metadata);
        let header = FileHeader::from_bytes(&bytes).unwrap();
        assert_eq!(header.metadata_len() as usize, metadata.encode().len());
        assert_eq!(header.data_start(), 64 + u64::from(header.metadata_len()));
        let index = Index::load(&bytes, &header).unwrap();
        assert_eq!(
            index.iter_blocks().next().unwrap().offset,
            header.data_start()
        );
        assert_eq!(index.num_records(), 20);

        let reader = mmap(&bytes).unwrap();
        assert_eq!(reader.metadata(), &metadata);
        assert_eq!(reader.num_records(), 20);
        let mut stream = Reader::new(bytes.as_slice()).unwrap();
        assert_eq!(stream.metadata(), &metadata);
        let mut n = 0;
        while let Some(block) = stream.next_block().unwrap() {
            n += block.num_records();
        }
        assert_eq!(n, 20);
        let shared = crate::BinseqReader::from_reader(io::Cursor::new(bytes.clone())).unwrap();
        assert_eq!(shared.metadata(), Some(&metadata));

        // a file without metadata has an empty section and starts its blocks at 64
        let plain = make_small_cbq();
        let header = FileHeader::from_bytes(&plain).unwrap();
        assert_eq!((header.metadata_len(), header.data_start()), (0, 64));
        assert!(mmap(&plain).unwrap().metadata().is_empty());
    }

    /// Any change to the section or its length, and any cut through it, is an error.
    #[test]
    fn test_metadata_corruption_detected() {
        let bytes = make_cbq(&sample_metadata());
        let data_start = FileHeader::from_bytes(&bytes).unwrap().data_start() as usize;
        // header bytes 17..24: reserved, then the metadata length
        for i in (17..24).chain(64..data_start) {
            let mut bad = bytes.clone();
            bad[i] ^= 0x01;
            assert!(mmap(&bad).is_err(), "byte {i}");
            assert!(Reader::new(bad.as_slice()).is_err(), "byte {i}");
        }
        // a cut at the end of the section is a valid prefix; reading it reports `Truncated`
        for len in 64..data_start {
            assert!(mmap(&bytes[..len]).is_err(), "len {len}");
            assert!(Reader::new(&bytes[..len]).is_err(), "len {len}");
        }
    }

    #[test]
    fn test_truncated_files_error() {
        let bytes = make_small_cbq();
        for len in 0..bytes.len() {
            let cut = &bytes[..len];
            let mmap_path = FileHeader::from_bytes(cut).and_then(|h| Index::load(cut, &h));
            assert!(mmap_path.is_err(), "len {len}");
            // every cut is an error, including one at a block boundary
            assert!(stream_all(cut).is_err(), "len {len}");
        }
        // a cut at a block boundary is reported as truncation, not an I/O error
        let header = FileHeader::from_bytes(&bytes).unwrap();
        let index = Index::load(&bytes, &header).unwrap();
        let boundary = index.iter_blocks().nth(1).unwrap().offset as usize;
        let err = stream_all(&bytes[..boundary]).err().unwrap();
        assert!(
            matches!(err, crate::Error::CbqError(CbqError::Truncated { offset }) if offset == boundary as u64),
            "{err}"
        );
        for len in [0, 10, 63, 64, bytes.len() - 1] {
            let mut file = NamedTempFile::new().unwrap();
            file.write_all(&bytes[..len]).unwrap();
            assert!(MmapReader::new(file.path()).is_err(), "len {len}");
        }
    }

    // ==================== Default Quality Score Tests ====================

    #[test]
    fn test_set_default_quality_score() {
        let mut reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let custom_score = 42u8;

        reader.set_default_quality_score(custom_score);
        // Just verify it doesn't panic
    }

    // ==================== Parallel Processing Tests ====================

    #[derive(Clone)]
    struct CbqCountingProcessor {
        count: Arc<std::sync::Mutex<usize>>,
    }

    impl ParallelProcessor for CbqCountingProcessor {
        fn process_record<R: BinseqRecord>(&mut self, _record: R) -> Result<()> {
            let mut count = self.count.lock().unwrap();
            *count += 1;
            Ok(())
        }
    }

    #[test]
    fn test_parallel_processing() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let num_records = reader.num_records();

        let count = Arc::new(std::sync::Mutex::new(0));
        let processor = CbqCountingProcessor {
            count: count.clone(),
        };

        reader.process_parallel(processor, 2).unwrap();

        let final_count = *count.lock().unwrap();
        assert_eq!(final_count, num_records, "All records should be processed");
    }

    /// `(index, sseq, squal, xseq)` of a record.
    type Collected = (u64, Vec<u8>, Vec<u8>, Vec<u8>);

    /// Collects every record it is given.
    #[derive(Clone, Default)]
    struct Collect(Arc<std::sync::Mutex<Vec<Collected>>>);
    impl ParallelProcessor for Collect {
        fn process_record<R: BinseqRecord>(&mut self, r: R) -> Result<()> {
            let rec = (
                r.index(),
                r.seg_seq(0).to_vec(),
                r.seg_qual(0).to_vec(),
                r.seg_seq(1).to_vec(),
            );
            self.0.lock().unwrap().push(rec);
            Ok(())
        }
    }
    impl Collect {
        fn sorted(&self) -> Vec<Collected> {
            let mut v = self.0.lock().unwrap().clone();
            v.sort_unstable();
            v
        }
    }

    fn stream_reader() -> Reader<std::fs::File> {
        Reader::new(std::fs::File::open(TEST_CBQ_FILE).unwrap()).unwrap()
    }

    /// A stream decoded in parallel yields the same records as the mmap reader, for
    /// whole files and ranges.
    #[test]
    fn test_stream_parallel_matches_mmap() {
        let mmap = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let n = mmap.num_records();
        let expected = Collect::default();
        mmap.clone().process_parallel(expected.clone(), 4).unwrap();
        let expected = expected.sorted();
        assert_eq!(expected.len(), n);
        for threads in [1, 3, 8] {
            let got = Collect::default();
            stream_reader()
                .process_parallel(got.clone(), threads)
                .unwrap();
            assert!(got.sorted() == expected, "threads {threads}");
        }
        for range in [0..1, 5..n / 2, n / 3..n, n - 1..n, 7..7] {
            let got = Collect::default();
            stream_reader()
                .process_parallel_range(got.clone(), 3, range.clone())
                .unwrap();
            let want: Vec<_> = expected[range.clone()].to_vec();
            assert!(got.sorted() == want, "range {range:?}");
        }
    }

    #[derive(Clone)]
    struct Fail;
    impl ParallelProcessor for Fail {
        fn process_record<R: BinseqRecord>(&mut self, _: R) -> Result<()> {
            Err(std::io::Error::other("stop").into())
        }
    }

    #[test]
    fn test_stream_parallel_errors() {
        let n = MmapReader::new(TEST_CBQ_FILE).unwrap().num_records();
        let p = Collect::default();
        assert!(
            stream_reader()
                .process_parallel_range(p.clone(), 2, 0..n + 1)
                .is_err()
        );
        assert!(
            stream_reader()
                .process_parallel_range(p.clone(), 2, n..n + 1)
                .is_err()
        );
        #[allow(clippy::reversed_empty_ranges)]
        let backwards = 5..2;
        assert!(
            stream_reader()
                .process_parallel_range(p, 2, backwards)
                .is_err()
        );

        // a truncated stream errors unless allowed, which then reads its complete blocks
        let bytes = std::fs::read(TEST_CBQ_FILE).unwrap();
        let cut = &bytes[..bytes.len() * 2 / 3];
        assert!(
            Reader::new(cut)
                .unwrap()
                .process_parallel(Collect::default(), 4)
                .is_err()
        );
        let mut reader = Reader::new(cut).unwrap();
        reader.allow_truncated(true);
        let got = Collect::default();
        reader.process_parallel(got.clone(), 4).unwrap();
        let got = got.sorted();
        assert!(!got.is_empty() && got.len() < n);
        assert!(
            got.iter().map(|r| r.0).eq(0..got.len() as u64),
            "a prefix of the records"
        );

        // a processor error stops the run and is returned
        assert!(stream_reader().process_parallel(Fail, 4).is_err());
    }

    /// Decode settings on the reader apply to every worker.
    #[test]
    fn test_stream_parallel_respects_set_decode() {
        let mut reader = stream_reader();
        reader.set_decode(AttributeSet::new(&[crate::cbq::Attribute::Seq]));
        let got = Collect::default();
        reader.process_parallel(got.clone(), 3).unwrap();
        let got = got.sorted();
        assert!(!got.is_empty());
        assert!(got.iter().all(|r| !r.1.is_empty() && r.2.is_empty()));
    }

    /// Each record is processed exactly once, however blocks are handed out.
    #[test]
    fn test_parallel_processing_each_record_once() {
        #[derive(Clone)]
        struct Indices(Arc<std::sync::Mutex<Vec<u64>>>);
        impl ParallelProcessor for Indices {
            fn process_record<R: BinseqRecord>(&mut self, record: R) -> Result<()> {
                self.0.lock().unwrap().push(record.index());
                Ok(())
            }
        }

        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        assert!(reader.num_blocks() > 1, "fixture must span several blocks");
        let num_records = reader.num_records() as u64;
        for threads in [1, 3, 8] {
            let seen = Arc::new(std::sync::Mutex::new(Vec::new()));
            reader
                .clone()
                .process_parallel(Indices(seen.clone()), threads)
                .unwrap();
            let mut seen = seen.lock().unwrap().clone();
            seen.sort_unstable();
            assert!(seen.iter().copied().eq(0..num_records), "threads {threads}");
        }
    }

    #[test]
    fn test_parallel_processing_range() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let num_records = reader.num_records();

        if num_records >= 100 {
            let start = 10;
            let end = 50;
            let expected_count = end - start;

            let count = Arc::new(std::sync::Mutex::new(0));
            let processor = CbqCountingProcessor {
                count: count.clone(),
            };

            reader
                .process_parallel_range(processor, 2, start..end)
                .unwrap();

            let final_count = *count.lock().unwrap();
            assert_eq!(
                final_count, expected_count,
                "Should process exactly {expected_count} records"
            );
        }
    }

    #[test]
    fn test_parallel_processing_with_record_data() {
        #[derive(Clone)]
        struct RecordValidator {
            valid_count: Arc<std::sync::Mutex<usize>>,
        }

        impl ParallelProcessor for RecordValidator {
            fn process_record<R: BinseqRecord>(&mut self, record: R) -> Result<()> {
                // Validate record has non-zero length
                assert!(record.seg_len(0) > 0, "Record should have non-zero length");

                let mut count = self.valid_count.lock().unwrap();
                *count += 1;
                Ok(())
            }
        }

        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let num_records = reader.num_records();

        let count = Arc::new(std::sync::Mutex::new(0));
        let processor = RecordValidator {
            valid_count: count.clone(),
        };

        reader.process_parallel(processor, 2).unwrap();

        let final_count = *count.lock().unwrap();
        assert_eq!(final_count, num_records);
    }

    // ==================== Index Tests ====================

    #[test]
    fn test_index_num_records() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();

        let index_records = reader.index().num_records();
        let reader_records = reader.num_records();

        assert_eq!(
            index_records, reader_records,
            "Index and reader should report same number of records"
        );
    }

    #[test]
    fn test_index_num_blocks() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();

        let num_blocks = reader.index().num_blocks();
        assert!(num_blocks > 0, "Should have at least one block");
    }

    #[test]
    fn test_index_iter_blocks() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();

        let blocks: Vec<_> = reader.index().iter_blocks().collect();
        assert!(!blocks.is_empty(), "Should have at least one block");

        let num_blocks = reader.num_blocks();
        assert_eq!(blocks.len(), num_blocks, "Block count should match");
    }

    // ==================== Error Handling Tests ====================

    #[test]
    fn test_nonexistent_file() {
        let result = MmapReader::new("./data/nonexistent.cbq");
        assert!(result.is_err(), "Should fail on nonexistent file");
    }

    #[test]
    fn test_invalid_file_format() {
        // Try to open a non-CBQ file as CBQ
        let result = MmapReader::new("./Cargo.toml");
        // This should fail during header validation
        assert!(result.is_err(), "Should fail on invalid file format");
    }

    // ==================== Empty Range Tests ====================

    #[test]
    fn test_parallel_processing_empty_range() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();

        let count = Arc::new(std::sync::Mutex::new(0));
        let processor = CbqCountingProcessor {
            count: count.clone(),
        };

        // Process empty range
        reader.process_parallel_range(processor, 2, 0..0).unwrap();

        let final_count = *count.lock().unwrap();
        assert_eq!(final_count, 0, "Empty range should process no records");
    }

    #[test]
    fn test_parallel_processing_invalid_range() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let num_records = reader.num_records();

        let count = Arc::new(std::sync::Mutex::new(0));
        let processor = CbqCountingProcessor {
            count: count.clone(),
        };

        // Process out of bounds range (should error)
        let result =
            reader.process_parallel_range(processor, 2, num_records + 100..num_records + 200);

        assert!(result.is_err(), "Should handle out of bounds as error");
    }

    // ==================== Thread Count Tests ====================

    #[test]
    fn test_parallel_processing_single_thread() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let num_records = reader.num_records();

        let count = Arc::new(std::sync::Mutex::new(0));
        let processor = CbqCountingProcessor {
            count: count.clone(),
        };

        reader.process_parallel(processor, 1).unwrap();

        let final_count = *count.lock().unwrap();
        assert_eq!(final_count, num_records);
    }

    #[test]
    fn test_parallel_processing_many_threads() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        let num_records = reader.num_records();

        let count = Arc::new(std::sync::Mutex::new(0));
        let processor = CbqCountingProcessor {
            count: count.clone(),
        };

        reader.process_parallel(processor, 8).unwrap();

        let final_count = *count.lock().unwrap();
        assert_eq!(final_count, num_records);
    }
}
