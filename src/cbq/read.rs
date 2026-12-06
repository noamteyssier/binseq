use std::sync::atomic::{AtomicUsize, Ordering};
use std::{fs, io, path::Path, sync::Arc, thread};

use memmap2::Mmap;
use zstd::zstd_safe;

use crate::{
    BinseqRecord, ParallelProcessor, ParallelReader, Result,
    cbq::core::{
        AttributeSet, BlockHeader, BlockRange, ColumnarBlock, FileHeader, Index, IndexFooter,
        IndexHeader,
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

/// A reader for CBQ files operating on generic readers (streaming).
pub struct Reader<R: io::Read> {
    inner: R,
    pub block: ColumnarBlock,
    iheader: Option<IndexHeader>,
    /// Bytes consumed through the last complete block
    pos: u64,
}
impl<R: io::Read> Reader<R> {
    /// Opens a stream, rejecting files whose `block_size` exceeds
    /// [`DEFAULT_MAX_BLOCK_SIZE`](crate::cbq::DEFAULT_MAX_BLOCK_SIZE).
    pub fn new(inner: R) -> Result<Self> {
        Self::with_max_block_size(inner, DEFAULT_MAX_BLOCK_SIZE)
    }

    /// Opens a stream, rejecting files whose `block_size` exceeds `max_block_size` bytes
    /// (which bounds the memory a block may take to decode). `u64::MAX` means unlimited.
    pub fn with_max_block_size(mut inner: R, max_block_size: u64) -> Result<Self> {
        let mut header_buf = [0u8; size_of::<FileHeader>()];
        inner.read_exact(&mut header_buf)?;
        let header = FileHeader::from_bytes(&header_buf)?;
        check_block_size(&header, max_block_size, "Reader::with_max_block_size")?;
        let mut block = ColumnarBlock::new(header);
        block.max_block_size = max_block_size;

        Ok(Self {
            inner,
            block,
            iheader: None,
            pos: header_buf.len() as u64,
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

    pub fn read_block(&mut self) -> Result<Option<BlockHeader>> {
        let mut iheader_buf = [0u8; IndexHeader::V1_LEN];

        // Attempt to read the index header
        match self.inner.read_exact(&mut iheader_buf) {
            Ok(()) => {}
            Err(e) => {
                if e.kind() == io::ErrorKind::UnexpectedEof {
                    // no more bytes, the stream is exhausted
                    return Ok(None);
                }
                return Err(e.into());
            }
        }

        // The stream is exhausted, no more blocks to read
        if iheader_buf.starts_with(INDEX_MAGIC) {
            let version = self.block.header.version;
            let mut buf = iheader_buf.to_vec();
            buf.resize(IndexHeader::encoded_len(version), 0);
            self.inner.read_exact(&mut buf[IndexHeader::V1_LEN..])?;
            self.iheader = Some(IndexHeader::from_bytes(&buf, version)?);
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
        self.block.read_from(&mut self.inner, header)?;
        self.pos += (header_len + header.block_len()) as u64;

        Ok(Some(header))
    }

    pub fn read_index(&mut self) -> Result<Option<Index>> {
        let Some(header) = self.iheader else {
            return Ok(None);
        };
        let mut z_index_buf = Vec::new();
        let mut footer_buf = [0u8; size_of::<IndexFooter>()];

        // Read the compressed index (bounded by what the stream actually holds)
        io::Read::read_to_end(
            &mut io::Read::take(&mut self.inner, header.z_bytes),
            &mut z_index_buf,
        )?;
        // block offsets (and so the index size) are bounded by the bytes before the index
        let index = header.decode(&z_index_buf, self.block.header.version, self.pos)?;

        // Read the footer data from the reader
        self.inner.read_exact(&mut footer_buf)?;
        let _footer = IndexFooter::from_bytes(&footer_buf)?;

        Ok(Some(index))
    }
}

/// A memory-mapped reader for CBQ files.
pub struct MmapReader {
    inner: Arc<Mmap>,
    index: Arc<Index>,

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
        let index = Index::load(&inner, header.version)?;
        let mut block = ColumnarBlock::new(header);
        block.max_block_size = max_block_size;

        Ok(Self {
            inner: Arc::new(inner),
            index: Arc::new(index),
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
    pub fn is_paired(&self) -> bool {
        self.block.header.is_paired()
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

    fn load_block(&mut self, range: BlockRange) -> Result<()> {
        let header_start = range.offset as usize;
        let truncated = || CbqError::MalformedBlock("truncated block");
        let block_header =
            BlockHeader::from_bytes(self.inner.get(header_start..).ok_or_else(truncated)?)?;
        let header_end = header_start + block_header.encoded_len();
        let block_data_slice = header_end
            .checked_add(block_header.block_len())
            .and_then(|end| self.inner.get(header_end..end))
            .ok_or_else(truncated)?;
        self.block
            .decompress_from_bytes(block_data_slice, block_header, &mut self.dctx)?;
        Ok(())
    }

    /// Iterate over block headers in the CBQ file.
    ///
    /// Note: This requires reading slices from the file so it will be IO-bound.
    pub fn iter_block_headers(&self) -> impl Iterator<Item = Result<BlockHeader>> {
        self.index.iter_blocks().map(|range| {
            let bytes = self
                .inner
                .get(range.offset as usize..)
                .ok_or(CbqError::MalformedBlock("truncated block"))?;
            BlockHeader::from_bytes(bytes)
        })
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

        let mut iv_start = 0;
        let relevant_blocks = self
            .index
            .iter_blocks()
            .filter(|block| {
                let iv_end = block.cumulative_records as usize;
                let relevant = iv_start <= range.end && iv_end > range.start;
                iv_start = iv_end;
                relevant
            })
            .collect::<Vec<_>>();
        let num_blocks = relevant_blocks.len();

        if relevant_blocks.is_empty() {
            return Ok(()); // nothing to do
        }

        let range = &range;
        let relevant_blocks = &relevant_blocks;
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
                    while let Some(&b_range) =
                        relevant_blocks.get(next_block.fetch_add(1, Ordering::Relaxed))
                    {
                        t_reader.load_block(b_range)?;
                        for record in t_reader.block.iter_records(b_range) {
                            let global_record_idx = record.index() as usize;

                            // Only process records within our specified range
                            if global_record_idx >= range.start && global_record_idx < range.end {
                                t_proc.process_record(record)?;
                            }
                        }
                        t_proc.on_batch_complete()?;
                    }
                    t_proc.on_thread_complete()?;
                    Ok(())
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
        while let Some(bh) = stream.read_block().unwrap() {
            stream.block.decompress_columns().unwrap();
            cumulative += bh.num_records;
            for rec in stream.block.iter_records(BlockRange::new(0, cumulative)) {
                for part in [
                    rec.sheader(),
                    rec.sseq(),
                    rec.squal(),
                    rec.xheader(),
                    rec.xseq(),
                    rec.xqual(),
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
        let ranges: Vec<_> = full.index.iter_blocks().collect();
        for range in ranges {
            full.load_block(range).unwrap();
            seq.load_block(range).unwrap();
            let pairs = full
                .block
                .iter_records(range)
                .zip(seq.block.iter_records(range));
            for (f, s) in pairs {
                assert_eq!((f.sseq(), f.xseq()), (s.sseq(), s.xseq()));
                assert!(s.squal().is_empty() && s.sheader().is_empty());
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
    fn test_mmap_reader_is_paired() {
        let reader = MmapReader::new(TEST_CBQ_FILE).unwrap();
        // The fixture file contains paired records
        assert!(reader.is_paired());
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
        while reader.read_block().unwrap().is_some() {}
        let index = reader.read_index().unwrap().expect("index should exist");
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
        use crate::{SequencingRecordBuilder, cbq::ColumnarBlockWriter, cbq::FileHeaderBuilder};
        let header = FileHeaderBuilder::new().block_size(256).build();
        let mut writer = ColumnarBlockWriter::new(Vec::new(), header).unwrap();
        writer.set_compression_level(5).unwrap();
        for i in 0..20u8 {
            let seq = [b"ACGT"[i as usize % 4]; 30];
            let record = SequencingRecordBuilder::default()
                .s_seq(&seq)
                .s_qual(&[b'I'; 30])
                .s_header(b"read")
                .build()
                .unwrap();
            writer.push(record).unwrap();
        }
        writer.finish().unwrap();
        writer.inner_data().to_vec()
    }

    /// Reads every block and the index from a stream, as a streaming consumer would.
    fn stream_all(bytes: &[u8]) -> Result<Option<Index>> {
        let mut reader = Reader::new(bytes)?;
        while reader.read_block()?.is_some() {
            reader.block.decompress_columns()?;
        }
        reader.read_index()
    }

    #[test]
    fn test_small_file_roundtrip_and_levels() {
        let bytes = make_small_cbq();
        let header = FileHeader::from_bytes(&bytes).unwrap();
        let index = Index::load(&bytes, header.version).unwrap();
        assert!(index.num_blocks() > 1);
        assert_eq!(index.num_records(), 20);
        assert_eq!(stream_all(&bytes).unwrap().unwrap().num_records(), 20);

        let mut reader = Reader::new(bytes.as_slice()).unwrap();
        let block = reader.read_block().unwrap().unwrap();
        for (_, column) in block.columns() {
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
            assert!(Index::load(&bad, 2).is_err(), "byte {i}");
            assert!(stream_all(&bad).is_err(), "byte {i}");
        }
        // an oversized footer length errors instead of underflowing
        let mut bad = bytes.clone();
        let n = bad.len();
        bad[n - 16..n - 8].copy_from_slice(&u64::MAX.to_le_bytes());
        assert!(Index::load(&bad, 2).is_err());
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
        while reader.read_block().unwrap().is_some() {
            reader.block.decompress_columns().unwrap();
        }
        assert!(reader.read_index().unwrap().is_some());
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

    #[test]
    fn test_truncated_files_error() {
        let bytes = make_small_cbq();
        for len in 0..bytes.len() {
            let cut = &bytes[..len];
            let mmap_path = FileHeader::from_bytes(cut).and_then(|h| Index::load(cut, h.version));
            assert!(mmap_path.is_err(), "len {len}");
            // a stream cut at a block boundary just looks shorter, but never yields an index
            assert!(!matches!(stream_all(cut), Ok(Some(_))), "len {len}");
        }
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
                assert!(record.slen() > 0, "Record should have non-zero length");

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
