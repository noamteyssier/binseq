use std::{fs, io, path::Path, sync::Arc, thread};

use memmap2::Mmap;
use zstd::{stream::copy_decode, zstd_safe};

use crate::{
    BinseqRecord, ParallelProcessor, ParallelReader, Result,
    cbq::core::{
        BlockHeader, BlockRange, ColumnarBlock, FileHeader, Index, IndexFooter, IndexHeader,
    },
    error::CbqError,
};

/// A reader for CBQ files operating on generic readers (streaming).
pub struct Reader<R: io::Read> {
    inner: R,
    pub block: ColumnarBlock,
    iheader: Option<IndexHeader>,
}
impl<R: io::Read> Reader<R> {
    pub fn new(mut inner: R) -> Result<Self> {
        let mut header_buf = [0u8; size_of::<FileHeader>()];
        inner.read_exact(&mut header_buf)?;
        let header = FileHeader::from_bytes(&header_buf)?;

        Ok(Self {
            inner,
            block: ColumnarBlock::new(header),
            iheader: None,
        })
    }

    /// Update the default quality score for this reader
    pub fn set_default_quality_score(&mut self, score: u8) {
        self.block.set_default_quality_score(score);
    }

    pub fn read_block(&mut self) -> Result<Option<BlockHeader>> {
        let mut iheader_buf = [0u8; size_of::<IndexHeader>()];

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
        if let Ok(iheader) = IndexHeader::from_bytes(&iheader_buf) {
            self.iheader = Some(iheader);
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

        Ok(Some(header))
    }

    pub fn read_index(&mut self) -> Result<Option<Index>> {
        let Some(header) = self.iheader else {
            return Ok(None);
        };
        let mut z_index_buf = Vec::new();
        let mut index_buf = Vec::new();
        let mut footer_buf = [0u8; size_of::<IndexFooter>()];

        // Read the index data from the reader
        z_index_buf.resize(header.z_bytes as usize, 0);

        // Reads the compressed index data
        self.inner.read_exact(&mut z_index_buf)?;
        copy_decode(z_index_buf.as_slice(), &mut index_buf)?;
        let index = Index::from_bytes(&index_buf)?;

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
    pub fn new<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = fs::File::open(path)?;

        // Load the mmap
        let inner = unsafe { Mmap::map(&file) }?;

        // Build the header
        let header = FileHeader::from_bytes(&inner[..size_of::<FileHeader>()])?;

        // build the index
        let index = {
            // Load the index footer
            let footer_start = inner.len() - size_of::<IndexFooter>();
            let mut footer_buf = [0u8; size_of::<IndexFooter>()];
            footer_buf.copy_from_slice(&inner[footer_start..]);
            let index_footer = IndexFooter::from_bytes(&footer_buf)?;

            // Find the coordinates of the compressed index
            let z_index_start = footer_start - index_footer.bytes as usize;
            let z_index_slice = &inner[z_index_start..footer_start];

            // Decompress the index
            let mut index_buf = Vec::default();
            copy_decode(z_index_slice, &mut index_buf)?;

            // Load the index
            Index::from_bytes(&index_buf)
        }?;

        Ok(Self {
            inner: Arc::new(inner),
            index: Arc::new(index),
            block: ColumnarBlock::new(header),
            dctx: zstd_safe::DCtx::create(),
        })
    }

    /// Update the default quality score for this reader
    pub fn set_default_quality_score(&mut self, score: u8) {
        self.block.set_default_quality_score(score);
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
        thread::scope(|s| -> crate::Result<()> {
            // Distribute blocks evenly across threads
            let mut handles = Vec::new();
            for t_block_ranges in relevant_blocks.chunks(num_blocks.div_ceil(num_threads)) {
                let mut t_reader = self.clone();
                let mut t_proc = processor.clone();

                let thread_handle = s.spawn(move || -> crate::Result<()> {
                    for &b_range in t_block_ranges {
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
    /// back must not fail: `bytemuck::try_cast_slice` rejects the empty
    /// decompressed buffer because its dangling pointer is not aligned for
    /// `BlockRange`, so `Index::from_bytes` needs an explicit empty guard.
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
