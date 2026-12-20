use std::io;

use bytemuck::{cast_slice, cast_slice_mut};
use sucds::Serializable;
use sucds::mii_sequences::EliasFanoBuilder;
use xxhash_rust::xxh3::xxh3_64;
use zstd::zstd_safe;

use crate::error::{CbqError, WriteError};
use crate::record::segment_out_of_range;
use crate::{BinseqRecord, DEFAULT_QUALITY_SCORE, IntoBinseqError, Result, Tags};

use super::codec::{self, Attribute, AttributeSet, Codec, CodecPolicy};
use super::header_codec;
use super::npos;
use super::tag_codec;
use super::utils::{calculate_offsets, extension_read, resize_uninit, span};
use super::{
    BlockHeader, BlockRange, Column, DEFAULT_COMPRESSION_LEVEL, DEFAULT_MAX_BLOCK_SIZE, FileHeader,
};
use crate::SequencingRecord;

/// Bytes each record counts against `block_size` beyond its configured size.
const RECORD_OVERHEAD: usize = 8;

/// Sum of untrusted lengths, `None` on overflow.
fn checked_sum(values: &[u64]) -> Option<u64> {
    values.iter().try_fold(0u64, |acc, &v| acc.checked_add(v))
}

/// Serialize the Elias-Fano encoding of sorted, distinct `positions` below `universe` into
/// `out` (left empty when there are none).
fn serialize_ef(universe: usize, positions: &[u64], out: &mut Vec<u8>) -> Result<()> {
    if positions.is_empty() {
        return Ok(());
    }
    let mut builder = EliasFanoBuilder::new(universe as u64, positions.len())
        .map_err(IntoBinseqError::into_binseq_error)?;
    builder
        .extend(positions.iter().copied())
        .map_err(IntoBinseqError::into_binseq_error)?;
    builder
        .build()
        .serialize_into(out)
        .map_err(IntoBinseqError::into_binseq_error)?;
    Ok(())
}

/// A block of records where all data is stored in separate columns.
#[derive(Clone, Default)]
pub struct ColumnarBlock {
    /// Separate columns for each data type
    seq: Vec<u8>,
    flags: Vec<u64>,
    headers: Vec<u8>,
    qual: Vec<u8>,

    /// Length of sequences for each record
    pub(crate) l_seq: Vec<u64>,
    /// Length of headers for each record
    pub(crate) l_headers: Vec<u64>,
    /// Position of all N's in the sequence
    pub(crate) npos: Vec<u64>,
    /// Original byte at each `npos` entry; empty when every one is `N`
    nchar: Vec<u8>,
    /// Concatenated tag (aux) bytes of every record
    tags: Vec<u8>,
    /// Length of each record's tags (empty after decoding a block without tags)
    l_tags: Vec<u64>,
    l_tag_offsets: Vec<u64>,

    /// Reusable 2-bit encoding buffer, zero-padded to whole 8-byte words (legacy u64 on-disk layout)
    ebuf: Vec<u8>,

    /// Serialized Elias-Fano encoding of `npos` (empty when there are none)
    pub(crate) ef_bytes: Vec<u8>,
    /// Positions where the sequence switches case (the block starts uppercase): even
    /// entries start a lowercase run, odd entries end it
    mask: Vec<u64>,
    /// Serialized Elias-Fano encoding of `mask` (empty when there are none)
    mask_bytes: Vec<u8>,

    /// Stored column bytes of the block, in on-disk order
    zbuf: Vec<u8>,
    /// Header of the block loaded by `read_from`, awaiting `decompress_columns`
    loaded: Option<BlockHeader>,

    // reusable offset buffers
    l_seq_offsets: Vec<u64>,
    l_header_offsets: Vec<u64>,

    /// The reading side's absolute limit on decoded sizes (the reader's `max_block_size`)
    pub(crate) max_block_size: u64,
    /// Attributes to decode, dependencies included
    decode: AttributeSet,

    /// Number of records in the block (a pair counts as one record)
    pub(crate) num_records: usize,

    /// Number of sequences in the block (twice `num_records` when paired)
    pub(crate) num_sequences: usize,

    /// Total nucleotides in this block
    pub(crate) nuclen: usize,
    /// Current size of this block (virtual)
    current_size: usize,

    /// Reusable buffer for missing quality scores
    qbuf: Vec<u8>,
    default_quality_score: u8,

    /// Writer-only codec policy per attribute (indexed by attribute id)
    pub(crate) policies: [CodecPolicy; Attribute::COUNT],
    /// The quality codec settled on by this writer's first block under `Auto` / `Fixed(Phrase)`
    qual_choice: Option<QualChoice>,
    /// Each tag stream's codec, settled by the first block where it appears
    /// (boxed: inline, it slowed short-read decode by ~5-9% at low thread counts)
    tag_settled: Box<tag_codec::Settled>,
    /// Phrase decoder (~84 KiB), created on first use
    phrase: PhraseDecoder,

    /// Writer-only zstd level, recorded in each zstd column's `codec_param`
    pub(crate) level: i32,

    /// The file header used for block configuration (not the `BlockHeader`)
    pub(crate) header: FileHeader,
}
/// A quality codec settled on by a writer's first block.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum QualChoice {
    Zstd,
    /// Phrase codec with the method ([`phrase_codec::Mode::Phrase`] or `Trie`) it picked
    Phrase(phrase_codec::Mode),
}

/// Holds a [`phrase_codec::Decoder`] created on first use; clones start empty.
#[derive(Default)]
struct PhraseDecoder(Option<Box<phrase_codec::Decoder>>);
impl Clone for PhraseDecoder {
    fn clone(&self) -> Self {
        Self(None)
    }
}

impl ColumnarBlock {
    /// Create a new columnar block with the given block size
    #[must_use]
    pub fn new(header: FileHeader) -> Self {
        Self {
            header,
            default_quality_score: DEFAULT_QUALITY_SCORE,
            level: DEFAULT_COMPRESSION_LEVEL,
            max_block_size: DEFAULT_MAX_BLOCK_SIZE,
            decode: AttributeSet::ALL,
            ..Default::default()
        }
    }

    /// Set the codec policy of `attribute` for blocks written from now on.
    pub(crate) fn set_codec_policy(
        &mut self,
        attribute: Attribute,
        policy: CodecPolicy,
    ) -> Result<()> {
        if let Some(codec) = policy.fixed_codec()
            && !codec.is_valid_for(attribute)
        {
            return Err(CbqError::UnsupportedCodec {
                attribute,
                codec: codec as u8,
            }
            .into());
        }
        self.policies[attribute as usize] = policy;
        match attribute {
            Attribute::Quality => self.qual_choice = None,
            Attribute::Tags => *self.tag_settled = tag_codec::Settled::default(),
            _ => {}
        }
        Ok(())
    }

    /// Code as `other` does from now on: its codec policies and settled tag codings.
    pub(crate) fn copy_policies(&mut self, other: &Self) {
        self.policies = other.policies;
        self.tag_settled.clone_from(&other.tag_settled);
    }

    /// Decode only `attributes` (and their dependencies) from blocks read from now on;
    /// see [`AttributeSet`].
    pub fn set_decode(&mut self, attributes: AttributeSet) {
        self.decode = attributes.with_dependencies();
    }

    /// Update the default quality score for this block
    pub fn set_default_quality_score(&mut self, score: u8) {
        self.default_quality_score = score;
        self.qbuf.clear();
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.current_size == 0
    }

    /// Clears the internal data structures
    pub(crate) fn clear(&mut self) {
        // clear index counters
        {
            self.nuclen = 0;
            self.num_sequences = 0;
            self.num_records = 0;
            self.current_size = 0;
            self.loaded = None;
        }

        // clear spans
        {
            self.l_seq.clear();
            self.l_headers.clear();
            self.l_seq_offsets.clear();
            self.l_header_offsets.clear();
            self.l_tags.clear();
            self.l_tag_offsets.clear();
        }

        // clear vectors
        {
            self.seq.clear();
            self.flags.clear();
            self.headers.clear();
            self.qual.clear();
            self.npos.clear();
            self.nchar.clear();
            self.tags.clear();
            self.mask.clear();
        }

        // clear encodings
        {
            self.ebuf.clear();
            self.zbuf.clear();
            self.ef_bytes.clear();
            self.mask_bytes.clear();
        }
    }

    /// Appends a validated record's segments, flag, headers and qualities.
    fn add_record(&mut self, record: &SequencingRecord) {
        let has_headers = self.header.has_headers();
        let has_qualities = self.header.has_qualities();
        for segment in record.written(self.header.num_segments()) {
            self.l_seq.push(segment.seq.len() as u64);
            self.seq.extend_from_slice(segment.seq);
            self.num_sequences += 1;
            if has_headers {
                let header = segment.header.unwrap_or_default();
                self.l_headers.push(header.len() as u64);
                self.headers.extend_from_slice(header);
            }
            if has_qualities {
                self.qual
                    .extend_from_slice(segment.qual.unwrap_or_default());
            }
        }
        if self.header.has_flags() {
            self.flags.push(record.flag.unwrap_or_default());
        }
        self.l_tags.push(record.tags.len() as u64);
        self.tags.extend_from_slice(record.tags);
        // keep the sequence size up to date
        self.nuclen = self.seq.len();
    }

    /// Calculate the usage of the block as a percentage
    #[must_use]
    pub fn usage(&self) -> f64 {
        self.current_size as f64 / self.header.block_size as f64
    }

    /// Bytes a record counts against `block_size`: its configured size plus a `u64` of
    /// per-record overhead (its stored length), so a block's record count is bounded too.
    /// [`decompress_from_bytes`](Self::decompress_from_bytes) relies on this accounting.
    fn record_size(&self, record: &SequencingRecord<'_>) -> usize {
        record.configured_size_cbq(
            self.header.num_segments(),
            self.header.has_flags(),
            self.header.has_headers(),
            self.header.has_qualities(),
        ) + RECORD_OVERHEAD
    }

    pub(crate) fn can_fit(&self, record: &SequencingRecord<'_>) -> bool {
        self.current_size + self.record_size(record) <= self.header.block_size as usize
    }

    pub(crate) fn can_ingest(&self, other: &Self) -> bool {
        self.current_size + other.current_size <= self.header.block_size as usize
    }

    /// Ensure that the record can be pushed into the block
    fn validate_record(&self, record: &SequencingRecord) -> Result<()> {
        let configured_size = self.record_size(record);

        if !self.can_fit(record) {
            if configured_size > self.header.block_size as usize {
                return Err(WriteError::RecordSizeExceedsMaximumBlockSize(
                    configured_size,
                    self.header.block_size as usize,
                )
                .into());
            }
            return Err(CbqError::BlockFull {
                current_size: self.current_size,
                record_size: configured_size,
                block_size: self.header.block_size as usize,
            }
            .into());
        }

        record.validate(
            self.header.num_segments(),
            self.header.has_flags(),
            self.header.has_headers(),
            self.header.has_qualities(),
        )?;
        Tags::parse(record.tags)?;
        Ok(())
    }

    pub fn push(&mut self, record: SequencingRecord) -> Result<()> {
        self.validate_record(&record)?;
        let configured_size = self.record_size(&record);

        self.add_record(&record);
        self.current_size += configured_size;
        self.num_records += 1;

        Ok(())
    }

    /// Expected encoded sequence buffer length in bytes (32 bases per 8-byte word, padded to whole words).
    fn ebuf_len(&self) -> usize {
        self.nuclen.div_ceil(32) * 8
    }

    /// Encode the sequence into a compressed representation
    fn encode_sequence(&mut self) {
        bitnuc::encode_resize(&self.seq, &mut self.ebuf);
        self.ebuf.resize(self.ebuf_len(), 0); // zero-pad the trailing partial word to match the legacy u64 layout
    }

    /// Find all positions of 'N' in the sequence
    fn fill_npos(&mut self) -> Result<()> {
        bitnuc::ambiguous_bases(&self.seq, &mut self.npos);
        // only pay for the `NChar` column when something other than `N` was seen
        if self.npos.iter().any(|&i| self.seq[i as usize] != b'N') {
            self.nchar
                .extend(self.npos.iter().map(|&i| self.seq[i as usize]));
        }

        serialize_ef(self.seq.len(), &self.npos, &mut self.ef_bytes)
    }

    /// Find the positions where the sequence switches between upper and lowercase
    fn fill_mask(&mut self) -> Result<()> {
        let mut lower = false;
        for (i, b) in self.seq.iter().enumerate() {
            if b.is_ascii_lowercase() != lower {
                lower = !lower;
                self.mask.push(i as u64);
            }
        }
        serialize_ef(self.seq.len(), &self.mask, &mut self.mask_bytes)
    }

    /// Restore all non-`ACGT` bytes (as `N` when the block has no `NChar` column), then
    /// lowercase every run between a pair of `mask` positions (the last runs to the end)
    fn backfill_npos(&mut self) {
        for (k, &idx) in self.npos.iter().enumerate() {
            if let Some(base) = self.seq.get_mut(idx as usize) {
                *base = self.nchar.get(k).copied().unwrap_or(b'N');
            }
        }
        for run in self.mask.chunks(2) {
            let end = run.get(1).map_or(self.seq.len(), |&e| e as usize);
            if let Some(bases) = self.seq.get_mut(run[0] as usize..end) {
                bases.make_ascii_lowercase();
            }
        }
    }

    /// Encode all columns into `zbuf` and return the block header describing them.
    #[allow(clippy::too_many_lines)]
    fn compress_columns(&mut self, cctx: &mut zstd_safe::CCtx) -> Result<BlockHeader> {
        let mut columns = [None; Attribute::COUNT];
        let policies = self.policies;
        let level = self.level;
        // columns must be written in ascending attribute id order: the reader derives each
        // column's offset from the directory, which is sorted by id
        let put = |columns: &mut [Option<Column>; Attribute::COUNT],
                   zbuf: &mut Vec<u8>,
                   cctx: &mut zstd_safe::CCtx,
                   attribute: Attribute,
                   parts: &[&[u8]]|
         -> Result<()> {
            let offset = zbuf.len();
            let codec = if policies[attribute as usize] == CodecPolicy::Fixed(Codec::Stored) {
                for p in parts {
                    zbuf.extend_from_slice(p);
                }
                Codec::Stored
            } else {
                let min_saving = policies[attribute as usize].min_zstd_saving();
                codec::encode_into(zbuf, parts, cctx, min_saving)?
            };
            let raw_len = parts.iter().map(|p| p.len()).sum();
            columns[attribute as usize] = Some(BlockHeader::column(
                codec,
                level,
                offset,
                &zbuf[offset..],
                raw_len,
            ));
            Ok(())
        };

        put(
            &mut columns,
            &mut self.zbuf,
            cctx,
            Attribute::SeqLen,
            &[cast_slice(&self.l_seq)],
        )?;
        put(
            &mut columns,
            &mut self.zbuf,
            cctx,
            Attribute::Seq,
            &[&self.ebuf],
        )?;
        if !self.ef_bytes.is_empty() {
            put(
                &mut columns,
                &mut self.zbuf,
                cctx,
                Attribute::NPos,
                &[&self.ef_bytes],
            )?;
        }
        if self.header.has_flags() {
            put(
                &mut columns,
                &mut self.zbuf,
                cctx,
                Attribute::Flags,
                &[cast_slice(&self.flags)],
            )?;
        }
        if self.header.has_headers() {
            let offset = self.zbuf.len();
            let codec = self.encode_headers(cctx)?;
            columns[Attribute::Headers as usize] = Some(BlockHeader::column(
                codec,
                self.level,
                offset,
                &self.zbuf[offset..],
                self.l_headers.len() * 8 + self.headers.len(),
            ));
        }
        if self.header.has_qualities() {
            let offset = self.zbuf.len();
            let codec = self.encode_quality(cctx)?;
            columns[Attribute::Quality as usize] = Some(BlockHeader::column(
                codec,
                self.level,
                offset,
                &self.zbuf[offset..],
                self.qual.len(),
            ));
        }
        if !self.nchar.is_empty() {
            put(
                &mut columns,
                &mut self.zbuf,
                cctx,
                Attribute::NChar,
                &[&self.nchar],
            )?;
        }
        if !self.tags.is_empty() {
            let offset = self.zbuf.len();
            let codec = self.encode_tags(cctx)?;
            columns[Attribute::Tags as usize] = Some(BlockHeader::column(
                codec,
                self.level,
                offset,
                &self.zbuf[offset..],
                self.l_tags.len() * 8 + self.tags.len(),
            ));
        }
        if !self.mask_bytes.is_empty() {
            put(
                &mut columns,
                &mut self.zbuf,
                cctx,
                Attribute::Mask,
                &[&self.mask_bytes],
            )?;
        }

        Ok(BlockHeader::new(
            self.num_records as u64,
            self.num_sequences as u64,
            self.nuclen as u64,
            &columns,
        ))
    }

    /// Append the headers column to `zbuf` under the headers [`CodecPolicy`].
    ///
    /// `Auto` and `Fixed(NameTok)` tokenize. A block whose names do not tokenize, or that
    /// the tokenizer would not shrink, falls back to zstd (or stored, under `Auto`).
    fn encode_headers(&mut self, cctx: &mut zstd_safe::CCtx) -> Result<Codec> {
        let (zbuf, names) = (&mut self.zbuf, self.headers.as_slice());
        let parts = [cast_slice(&self.l_headers), names];
        let policy = self.policies[Attribute::Headers as usize];
        match policy {
            CodecPolicy::Fixed(Codec::Stored) => {
                zbuf.extend_from_slice(parts[0]);
                zbuf.extend_from_slice(names);
                Ok(Codec::Stored)
            }
            // an all-empty-name block has nothing to tokenize
            CodecPolicy::Fixed(Codec::NameTok) | CodecPolicy::Auto if !names.is_empty() => {
                let start = zbuf.len();
                // ponytail: the tokenizer's lanes cover 1 or 2 segments; more falls back to zstd
                let stride = self.header.num_segments();
                if stride <= 2
                    && header_codec::encode(names, &self.l_headers, stride, cctx, zbuf)?
                    && zbuf.len() - start < parts[0].len() + names.len()
                {
                    return Ok(Codec::NameTok);
                }
                zbuf.truncate(start);
                codec::encode_into(zbuf, &parts, cctx, policy.min_zstd_saving())
            }
            _ => codec::encode_into(zbuf, &parts, cctx, policy.min_zstd_saving()),
        }
    }

    /// Append the tags column to `zbuf` under the tags [`CodecPolicy`]: `Auto` and
    /// `Fixed(TagCols)` split tags into streams, falling back to zstd (or stored) in a
    /// block where that is not smaller than the raw column.
    // ponytail: Auto never trials zstd against TagCols (zstd won in no corpus measured);
    // trial both if a tag mix appears where whole-column zstd wins.
    fn encode_tags(&mut self, cctx: &mut zstd_safe::CCtx) -> Result<Codec> {
        let (zbuf, tags, settled) = (&mut self.zbuf, self.tags.as_slice(), &mut self.tag_settled);
        let parts = [cast_slice(&self.l_tags), tags];
        let policy = self.policies[Attribute::Tags as usize];
        let min_saving = policy.min_zstd_saving();
        match policy {
            CodecPolicy::Fixed(Codec::Stored) => {
                zbuf.extend_from_slice(parts[0]);
                zbuf.extend_from_slice(tags);
                Ok(Codec::Stored)
            }
            CodecPolicy::Fixed(Codec::TagCols) | CodecPolicy::Auto => {
                let start = zbuf.len();
                tag_codec::encode(tags, &self.l_tags, settled, cctx, min_saving, zbuf)?;
                if zbuf.len() - start < parts[0].len() + tags.len() {
                    return Ok(Codec::TagCols);
                }
                zbuf.truncate(start);
                codec::encode_into(zbuf, &parts, cctx, min_saving)
            }
            _ => codec::encode_into(zbuf, &parts, cctx, min_saving),
        }
    }

    /// Append the quality column to `zbuf` under the quality [`CodecPolicy`].
    ///
    /// `Auto` codes the writer's first block with zstd and with the phrase codec (which
    /// itself tries its phrase and trie methods) and keeps the smallest for every later
    /// block, so only that first block is coded more than once. `Fixed(Phrase)` likewise
    /// keeps the method its first block picked.
    // ponytail: the choice is never revisited, so a stream whose statistics change after
    // its first block keeps the first block's codec; re-trial every N blocks if that bites.
    fn encode_quality(&mut self, cctx: &mut zstd_safe::CCtx) -> Result<Codec> {
        use phrase_codec::Mode;
        let (zbuf, qual) = (&mut self.zbuf, self.qual.as_slice());
        let policy = self.policies[Attribute::Quality as usize];
        Ok(match (policy, self.qual_choice) {
            (CodecPolicy::Phrase(method), _) => {
                codec::phrase_encode_into(zbuf, qual, method.into()).0
            }
            (CodecPolicy::Fixed(Codec::Stored), _) => {
                zbuf.extend_from_slice(qual);
                Codec::Stored
            }
            (CodecPolicy::Fixed(Codec::Zstd), _) | (CodecPolicy::Auto, Some(QualChoice::Zstd)) => {
                codec::encode_into(zbuf, &[qual], cctx, 0)?
            }
            (_, Some(QualChoice::Phrase(mode))) => codec::phrase_encode_into(zbuf, qual, mode).0,
            (CodecPolicy::Fixed(_), _) => {
                let (codec, mode) = codec::phrase_encode_into(zbuf, qual, Mode::Auto);
                self.qual_choice = mode.map(QualChoice::Phrase);
                codec
            }
            (CodecPolicy::Auto, None) => {
                let start = zbuf.len();
                let (codec, mode) = codec::phrase_encode_into(zbuf, qual, Mode::Auto);
                let mut z = Vec::new();
                let z_codec = codec::encode_into(&mut z, &[qual], cctx, 0)?;
                if z.len() < zbuf.len() - start {
                    zbuf.truncate(start);
                    zbuf.extend_from_slice(&z);
                    self.qual_choice = Some(QualChoice::Zstd);
                    z_codec
                } else {
                    // stays undecided (re-trialled) if neither shrank the block
                    self.qual_choice = mode.map(QualChoice::Phrase);
                    codec
                }
            }
        })
    }

    /// Trials the quality codec on the records pushed so far, as a first block would, fixes
    /// the outcome as the quality policy (an undecided `Auto` becomes zstd), settles the
    /// coding of each tag stream they hold and freezes it, and discards the records.
    /// Writers given the settled policies code alike.
    pub(crate) fn settle_policies(&mut self, cctx: &mut zstd_safe::CCtx) -> Result<()> {
        use super::codec::PhraseMethod;
        let q = Attribute::Quality as usize;
        let trials = matches!(
            self.policies[q],
            CodecPolicy::Auto | CodecPolicy::Fixed(Codec::Phrase)
        );
        if trials && self.header.has_qualities() && self.num_records > 0 {
            self.encode_quality(cctx)?;
            self.policies[q] = match (self.policies[q], self.qual_choice) {
                (_, Some(QualChoice::Zstd)) | (CodecPolicy::Auto, None) => {
                    CodecPolicy::Fixed(Codec::Zstd)
                }
                (_, Some(QualChoice::Phrase(phrase_codec::Mode::Trie))) => {
                    CodecPolicy::Phrase(PhraseMethod::Trie)
                }
                (_, Some(QualChoice::Phrase(_))) => CodecPolicy::Phrase(PhraseMethod::Phrase),
                // the phrase codec did not shrink the sample: fix a method anyway, so later
                // writers do not each pick one on their own first block
                (CodecPolicy::Fixed(Codec::Phrase), None) => {
                    CodecPolicy::Phrase(PhraseMethod::Phrase)
                }
                (policy, None) => policy,
            };
        }
        if !self.tags.is_empty() {
            self.zbuf.clear();
            self.encode_tags(cctx)?;
        }
        self.tag_settled.frozen = true;
        self.clear();
        Ok(())
    }

    /// Decompress the block loaded by [`read_from`](Self::read_from).
    pub fn decompress_columns(&mut self) -> Result<()> {
        let header = self
            .loaded
            .ok_or(CbqError::MalformedBlock("no block loaded"))?;
        let zbuf = std::mem::take(&mut self.zbuf);
        let result = self.decompress_from_bytes(&zbuf, header, &mut zstd_safe::DCtx::create());
        self.zbuf = zbuf;
        result
    }

    pub fn flush_to<W: io::Write>(
        &mut self,
        writer: &mut W,
        cctx: &mut zstd_safe::CCtx,
    ) -> Result<Option<BlockHeader>> {
        if self.is_empty() {
            return Ok(None);
        }

        self.encode_sequence();
        self.fill_npos()?;
        self.fill_mask()?;
        let header = self.compress_columns(cctx)?;
        header.write(writer)?;
        writer.write_all(&self.zbuf)?;
        self.clear();

        Ok(Some(header))
    }

    /// Read the column bytes of the block described by `header`; decode them with
    /// [`decompress_columns`](Self::decompress_columns).
    pub fn read_from<R: io::Read>(&mut self, reader: &mut R, header: BlockHeader) -> Result<()> {
        self.clear();
        extension_read(reader, &mut self.zbuf, header.block_len())?;
        self.loaded = Some(header);
        Ok(())
    }

    /// The verified stored bytes of `column` within `bytes`.
    fn column_bytes<'a>(
        bytes: &'a [u8],
        attribute: Attribute,
        column: &Column,
    ) -> Result<&'a [u8]> {
        let src = usize::try_from(column.z_len)
            .ok()
            .and_then(|z| column.offset.checked_add(z))
            .and_then(|end| bytes.get(column.offset..end))
            .ok_or(CbqError::MalformedBlock("truncated column"))?;
        if !cfg!(fuzzing) && column.checksum.is_some_and(|c| c != xxh3_64(src)) {
            return Err(CbqError::ColumnChecksumMismatch(attribute).into());
        }
        Ok(src)
    }

    /// Decode `column` into `dst`, which must have length `expected`.
    fn decode_column(
        bytes: &[u8],
        attribute: Attribute,
        column: &Column,
        dst: &mut [u8],
        dctx: &mut zstd_safe::DCtx,
    ) -> Result<()> {
        let codec = Self::column_codec(attribute, column)?;
        let src = Self::column_bytes(bytes, attribute, column)?;
        codec::decode_into(attribute, codec, src, dst, dctx)
    }

    /// The codec of `column`, which must be known and valid for `attribute`.
    fn column_codec(attribute: Attribute, column: &Column) -> Result<Codec> {
        match column.codec() {
            Ok(codec) if codec.is_valid_for(attribute) => Ok(codec),
            Ok(codec) => Err(codec as u8),
            Err(id) => Err(id),
        }
        .map_err(|codec| CbqError::UnsupportedCodec { attribute, codec }.into())
    }

    /// Check that a column's recorded raw length is the one the block requires
    /// (bounding every allocation by values validated against the header).
    fn expect_raw_len(attribute: Attribute, column: &Column, expected: usize) -> Result<()> {
        if column.raw_len != expected as u64 {
            return Err(CbqError::ColumnLengthMismatch {
                attribute,
                expected: expected as u64,
                found: column.raw_len,
            }
            .into());
        }
        Ok(())
    }

    /// The column for `attribute`, which must be present iff the file has the attribute.
    fn present(
        header: &BlockHeader,
        attribute: Attribute,
        expected: bool,
    ) -> Result<Option<Column>> {
        match (header.get(attribute), expected) {
            (Some(c), true) => Ok(Some(*c)),
            (None, false) => Ok(None),
            (None, true) => Err(CbqError::MalformedBlock("missing column").into()),
            (Some(_), false) => Err(CbqError::MalformedBlock("unexpected column").into()),
        }
    }

    /// The column for an attribute every block has.
    fn always(header: &BlockHeader, attribute: Attribute) -> Result<Column> {
        header
            .get(attribute)
            .copied()
            .ok_or(CbqError::MalformedBlock("missing column").into())
    }

    /// Decode the `NPos` column, the `NChar` column alongside it, and the `Mask` column.
    fn decode_npos(
        &mut self,
        bytes: &[u8],
        header: &BlockHeader,
        dctx: &mut zstd_safe::DCtx,
    ) -> Result<()> {
        if let Some(col) = header.get(Attribute::NPos)
            && self.decode.contains(Attribute::NPos)
        {
            // the Elias-Fano encoding of at most `nuclen` positions below `nuclen` is about
            // `nuclen / 3` bytes plus a small constant
            if col.raw_len > header.nuclen.saturating_add(4096) {
                return Err(CbqError::MalformedBlock("N positions exceed the block").into());
            }
            resize_uninit(&mut self.ef_bytes, col.raw_len as usize);
            Self::decode_column(bytes, Attribute::NPos, col, &mut self.ef_bytes, dctx)?;
            npos::decode(&self.ef_bytes, header.nuclen, &mut self.npos)?;
            // original bytes at those positions (a block without the column restores `N`s)
            if let Some(col) = header.get(Attribute::NChar) {
                Self::expect_raw_len(Attribute::NChar, col, self.npos.len())?;
                resize_uninit(&mut self.nchar, self.npos.len());
                Self::decode_column(bytes, Attribute::NChar, col, &mut self.nchar, dctx)?;
            }
        }
        if let Some(col) = header.get(Attribute::Mask)
            && self.decode.contains(Attribute::Mask)
        {
            // bounded as `NPos` is: at most `nuclen` positions below `nuclen`
            if col.raw_len > header.nuclen.saturating_add(4096) {
                return Err(CbqError::MalformedBlock("case mask exceeds the block").into());
            }
            resize_uninit(&mut self.mask_bytes, col.raw_len as usize);
            Self::decode_column(bytes, Attribute::Mask, col, &mut self.mask_bytes, dctx)?;
            npos::decode(&self.mask_bytes, header.nuclen, &mut self.mask)?;
        }
        Ok(())
    }

    /// Decode a block from its column bytes (everything after the block header).
    pub fn decompress_from_bytes(
        &mut self,
        bytes: &[u8],
        header: BlockHeader,
        dctx: &mut zstd_safe::DCtx,
    ) -> Result<()> {
        // clears the internal state
        self.clear();

        let per_record = self.header.num_segments() as u64;
        if header.num_records.checked_mul(per_record) != Some(header.num_sequences)
            || header.num_sequences > (usize::MAX / 8) as u64
        {
            return Err(CbqError::MalformedBlock("sequence count does not match records").into());
        }
        // The writer's accounting (`record_size`) holds for every block it writes; checking it
        // first bounds every allocation below by a small multiple of `block_size`. Version 1
        // writers counted no per-record overhead, so their lengths columns are bounded by the
        // reader's limit instead (never rejecting a file they wrote).
        let block_size = u128::from(self.header.block_size);
        let (overhead, seq_lens_limit) = if header.version() == 1 {
            (0, u128::from(self.max_block_size))
        } else {
            (RECORD_OVERHEAD as u128, u128::MAX) // already bounded by `min_size`
        };
        let quals = u128::from(self.header.has_qualities()) * u128::from(header.nuclen);
        let flags = u128::from(self.header.has_flags()) * 8;
        let min_size = u128::from(header.num_records) * (overhead + flags)
            + u128::from(header.nuclen).div_ceil(32) * 8
            + quals;
        if min_size > block_size || u128::from(header.num_sequences) * 8 > seq_lens_limit {
            return Err(CbqError::MalformedBlock("block exceeds the file's block_size").into());
        }
        self.nuclen = header.nuclen as usize;
        self.num_records = header.num_records as usize;
        self.num_sequences = header.num_sequences as usize;
        let n_seq = self.num_sequences;

        // sequence lengths
        {
            let col = Self::always(&header, Attribute::SeqLen)?;
            Self::expect_raw_len(Attribute::SeqLen, &col, n_seq * 8)?;
            resize_uninit(&mut self.l_seq, n_seq);
            Self::decode_column(
                bytes,
                Attribute::SeqLen,
                &col,
                cast_slice_mut(&mut self.l_seq),
                dctx,
            )?;
            if checked_sum(&self.l_seq) != Some(header.nuclen) {
                return Err(
                    CbqError::MalformedBlock("sequence lengths do not sum to nuclen").into(),
                );
            }

            // update default quality score buffer size
            let max_len = self.l_seq.iter().copied().max().unwrap_or(0) as usize;
            if max_len > self.qbuf.len() {
                self.qbuf.resize(max_len, self.default_quality_score);
            }
        }

        self.decode_npos(bytes, &header, dctx)?;

        // sequence
        if self.decode.contains(Attribute::Seq) {
            let col = Self::always(&header, Attribute::Seq)?;
            let ebuf_len = self.ebuf_len();
            Self::expect_raw_len(Attribute::Seq, &col, ebuf_len)?;
            resize_uninit(&mut self.ebuf, ebuf_len);
            Self::decode_column(bytes, Attribute::Seq, &col, &mut self.ebuf, dctx)?;
            bitnuc::decode_resize(&self.ebuf, self.nuclen, &mut self.seq)?;
            self.backfill_npos();
        }

        // flags
        if let Some(col) = Self::present(&header, Attribute::Flags, self.header.has_flags())?
            && self.decode.contains(Attribute::Flags)
        {
            Self::expect_raw_len(Attribute::Flags, &col, self.num_records * 8)?;
            resize_uninit(&mut self.flags, self.num_records);
            Self::decode_column(
                bytes,
                Attribute::Flags,
                &col,
                cast_slice_mut(&mut self.flags),
                dctx,
            )?;
        }

        // headers
        if self.header.has_headers() && self.decode.contains(Attribute::Headers) {
            self.decode_headers(bytes, &header, dctx)?;
        }

        // quality scores
        if let Some(col) = Self::present(&header, Attribute::Quality, self.header.has_qualities())?
            && self.decode.contains(Attribute::Quality)
        {
            Self::expect_raw_len(Attribute::Quality, &col, self.nuclen)?;
            if Self::column_codec(Attribute::Quality, &col)? == Codec::Phrase {
                let src = Self::column_bytes(bytes, Attribute::Quality, &col)?;
                let decoder = self.phrase.0.get_or_insert_with(Box::default);
                codec::phrase_decode_into(
                    Attribute::Quality,
                    src,
                    &mut self.qual,
                    self.nuclen,
                    decoder,
                )?;
            } else {
                resize_uninit(&mut self.qual, self.nuclen);
                Self::decode_column(bytes, Attribute::Quality, &col, &mut self.qual, dctx)?;
            }
        }

        // tags (a block without the column has none)
        if let Some(col) = header.get(Attribute::Tags)
            && self.decode.contains(Attribute::Tags)
        {
            self.decode_tags(bytes, col, dctx)?;
        }

        calculate_offsets(&self.l_seq, &mut self.l_seq_offsets);
        calculate_offsets(&self.l_headers, &mut self.l_header_offsets);
        calculate_offsets(&self.l_tags, &mut self.l_tag_offsets);
        Ok(())
    }

    /// Decode the tags column into `l_tags` and `tags`, checking every record's tags.
    fn decode_tags(
        &mut self,
        bytes: &[u8],
        col: &Column,
        dctx: &mut zstd_safe::DCtx,
    ) -> Result<()> {
        let n = self.num_records;
        let lens_len = n * 8;
        let tags_len = col
            .raw_len
            .checked_sub(lens_len as u64)
            .filter(|&t| t <= self.header.block_size)
            .ok_or(CbqError::ColumnLengthMismatch {
                attribute: Attribute::Tags,
                expected: lens_len as u64,
                found: col.raw_len,
            })? as usize;
        if Self::column_codec(Attribute::Tags, col)? == Codec::TagCols {
            let src = Self::column_bytes(bytes, Attribute::Tags, col)?;
            tag_codec::decode(
                src,
                n,
                tags_len,
                dctx,
                &mut self.phrase.0,
                &mut self.tags,
                &mut self.l_tags,
            )?;
        } else {
            resize_uninit(&mut self.tags, col.raw_len as usize);
            Self::decode_column(bytes, Attribute::Tags, col, &mut self.tags, dctx)?;
            resize_uninit(&mut self.l_tags, n);
            cast_slice_mut(&mut self.l_tags).copy_from_slice(&self.tags[..lens_len]);
            self.tags.copy_within(lens_len.., 0);
            self.tags.truncate(tags_len);
            if checked_sum(&self.l_tags) != Some(tags_len as u64) {
                return Err(CbqError::MalformedBlock("tag lengths do not match tag bytes").into());
            }
            // checked once here, so reading a record's tags never fails (`TagCols` checks
            // its tables and streams instead)
            let mut rest = self.tags.as_slice();
            for &len in &self.l_tags {
                let (rec, tail) = rest.split_at(len as usize);
                Tags::parse(rec)?;
                rest = tail;
            }
        }
        Ok(())
    }

    /// Decode the headers column into `l_headers` and `headers`.
    fn decode_headers(
        &mut self,
        bytes: &[u8],
        header: &BlockHeader,
        dctx: &mut zstd_safe::DCtx,
    ) -> Result<()> {
        let n_seq = self.num_sequences;
        let lens_len = n_seq * 8;
        let names = header.get(Attribute::Headers).copied();

        // version 1: lengths and names are separate zstd columns, absent when all names are empty
        if header.version() == 1 {
            resize_uninit(&mut self.l_headers, n_seq);
            let (Some(lens), Some(mut names)) = (header.legacy_header_len, names) else {
                self.l_headers.fill(0);
                return Ok(());
            };
            Self::decode_column(
                bytes,
                Attribute::Headers,
                &lens,
                cast_slice_mut(&mut self.l_headers),
                dctx,
            )?;
            names.raw_len = checked_sum(&self.l_headers).unwrap_or(u64::MAX);
            if names.raw_len > self.header.block_size {
                return Err(
                    CbqError::MalformedBlock("headers exceed the file's block_size").into(),
                );
            }
            resize_uninit(&mut self.headers, names.raw_len as usize);
            return Self::decode_column(bytes, Attribute::Headers, &names, &mut self.headers, dctx);
        }

        let col = names.ok_or(CbqError::MalformedBlock("missing column"))?;
        if (col.raw_len as usize) < lens_len {
            return Err(CbqError::ColumnLengthMismatch {
                attribute: Attribute::Headers,
                expected: lens_len as u64,
                found: col.raw_len,
            }
            .into());
        }
        if col.raw_len - lens_len as u64 > self.header.block_size {
            return Err(CbqError::MalformedBlock("headers exceed the file's block_size").into());
        }
        if Self::column_codec(Attribute::Headers, &col)? == Codec::NameTok {
            let src = Self::column_bytes(bytes, Attribute::Headers, &col)?;
            let names_len = col.raw_len as usize - lens_len;
            self.headers.clear();
            self.l_headers.clear();
            // `max(n_seq)`: the tokenizer's own sanity bound wants at least a byte per name
            header_codec::decode(
                src,
                n_seq,
                names_len.max(n_seq),
                dctx,
                &mut self.headers,
                &mut self.l_headers,
            )?;
            if self.headers.len() != names_len {
                return Err(CbqError::ColumnLengthMismatch {
                    attribute: Attribute::Headers,
                    expected: col.raw_len,
                    found: (lens_len + self.headers.len()) as u64,
                }
                .into());
            }
            return Ok(());
        }
        resize_uninit(&mut self.headers, col.raw_len as usize);
        Self::decode_column(bytes, Attribute::Headers, &col, &mut self.headers, dctx)?;

        // split the raw column: lengths first, then the names
        resize_uninit(&mut self.l_headers, n_seq);
        cast_slice_mut(&mut self.l_headers).copy_from_slice(&self.headers[..lens_len]);
        self.headers.copy_within(lens_len.., 0);
        self.headers.truncate(col.raw_len as usize - lens_len);
        if checked_sum(&self.l_headers) != Some(self.headers.len() as u64) {
            return Err(
                CbqError::MalformedBlock("header lengths do not match header bytes").into(),
            );
        }
        Ok(())
    }

    pub(crate) fn take_incomplete(&mut self, other: &Self) -> Result<()> {
        if !self.can_ingest(other) {
            return Err(CbqError::CannotIngestBlock {
                self_block_size: self.header.block_size as usize,
                other_block_size: other.header.block_size as usize,
            }
            .into());
        }

        // increment attributes
        {
            self.nuclen += other.nuclen;
            self.num_records += other.num_records;
            self.num_sequences += other.num_sequences;
            self.current_size += other.current_size;
        }

        // extend data
        {
            self.seq.extend_from_slice(&other.seq);
            self.flags.extend_from_slice(&other.flags);
            self.headers.extend_from_slice(&other.headers);
            self.qual.extend_from_slice(&other.qual);
            self.l_seq.extend_from_slice(&other.l_seq);
            self.l_headers.extend_from_slice(&other.l_headers);
            self.tags.extend_from_slice(&other.tags);
            self.l_tags.extend_from_slice(&other.l_tags);
        }

        {
            // Note:
            //
            // Remaining buffers and attributes are left untouched.
            // These are not modified because they aren't used mid-writing
            // and are populated during the flush step.
        }

        Ok(())
    }

    #[must_use]
    pub fn iter_records(&self, range: BlockRange) -> RefRecordIter<'_> {
        RefRecordIter {
            block: self,
            range,
            qbuf: &self.qbuf,
            index: 0,
            num_segments: self.header.num_segments(),
            has_headers: self.header.has_headers(),
            headers_decoded: self.decode.contains(Attribute::Headers),
        }
    }
}

/// A zero-copy iterator over [`RefRecord`](crate::cbq::RefRecord)s in a [`ColumnarBlock`](crate::cbq::ColumnarBlock)
pub struct RefRecordIter<'a> {
    /// The block containing the records
    block: &'a ColumnarBlock,

    /// The record range of this block
    range: BlockRange,

    /// Record index within the block
    index: usize,

    /// Segments per record
    num_segments: usize,

    /// Convenience attribute if block has headers
    has_headers: bool,

    /// Whether the headers were decoded (else they read as empty)
    headers_decoded: bool,

    /// Preallocated buffer for quality scores
    qbuf: &'a [u8],
}
impl<'a> Iterator for RefRecordIter<'a> {
    type Item = RefRecord<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.index >= self.block.num_records {
            return None;
        }
        let global_index =
            self.range.cumulative_records as usize - self.block.num_records + self.index;

        // the index stands in for missing headers only, so skip formatting it otherwise
        let rr_index = if self.has_headers {
            RefRecordIndex::default()
        } else {
            RefRecordIndex::new(global_index)
        };

        let record = RefRecord {
            block: self.block,
            index: self.index,
            qbuf: self.qbuf,
            global_index,
            first_seq: self.index * self.num_segments,
            num_segments: self.num_segments,
            has_headers: self.has_headers,
            headers_decoded: self.headers_decoded,
            rr_index,
        };

        self.index += 1;
        Some(record)
    }
    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        self.index = self.index.saturating_add(n);
        self.next()
    }
}

/// A convenience struct for creating global indices as `&[u8]` buffers
#[derive(Clone, Copy, Default)]
struct RefRecordIndex {
    index_buf: [u8; 20],
    index_len: usize,
}
impl RefRecordIndex {
    fn new(index: usize) -> Self {
        let mut index_buf = [0u8; 20];
        let mut num_buf = core::fmt::NumBuffer::new();
        let header_str = index.format_into(&mut num_buf);
        let index_len = header_str.len();
        index_buf[..index_len].copy_from_slice(header_str.as_bytes());
        Self {
            index_buf,
            index_len,
        }
    }

    fn as_bytes(&self) -> &[u8] {
        &self.index_buf[..self.index_len]
    }
}

/// A reference to a record in a [`ColumnarBlock`](crate::cbq::ColumnarBlock) that implements the [`BinseqRecord`](crate::BinseqRecord) trait
#[derive(Clone)]
pub struct RefRecord<'a> {
    /// A reference to the block containing this record
    block: &'a ColumnarBlock,

    /// Preallocated buffer for quality scores
    qbuf: &'a [u8],

    /// Local index of this record within the block
    index: usize,

    /// Global index of this record in the file
    global_index: usize,

    /// Index of the record's first segment in the block's per-sequence columns
    first_seq: usize,

    /// Segments per record
    num_segments: usize,

    /// Whether the file stores headers
    has_headers: bool,

    /// Whether the headers were decoded (else they read as empty)
    headers_decoded: bool,

    /// A buffer to the name of this record when not storing headers
    rr_index: RefRecordIndex,
}
impl RefRecord<'_> {
    /// Position of segment `i` in the block's per-sequence columns.
    #[inline]
    fn seq_idx(&self, i: usize) -> usize {
        if i >= self.num_segments {
            segment_out_of_range(i, self.num_segments);
        }
        self.first_seq + i
    }

    #[inline]
    fn seq_span(&self, i: usize) -> std::ops::Range<usize> {
        let j = self.seq_idx(i);
        span(self.block.l_seq_offsets[j], self.block.l_seq[j])
    }
}
impl BinseqRecord for RefRecord<'_> {
    fn index(&self) -> u64 {
        self.global_index as u64
    }

    fn flag(&self) -> Option<u64> {
        self.block.flags.get(self.index).copied()
    }

    fn num_segments(&self) -> usize {
        self.num_segments
    }

    fn seg_seq(&self, i: usize) -> &[u8] {
        self.block.seq.get(self.seq_span(i)).unwrap_or_default()
    }

    fn seg_len(&self, i: usize) -> usize {
        self.block.l_seq[self.seq_idx(i)] as usize
    }

    fn seg_qual(&self, i: usize) -> &[u8] {
        if self.block.header.has_qualities() {
            self.block.qual.get(self.seq_span(i)).unwrap_or_default()
        } else {
            &self.qbuf[..self.seg_len(i)]
        }
    }

    fn seg_header(&self, i: usize) -> &[u8] {
        let j = self.seq_idx(i);
        match (self.has_headers, self.headers_decoded) {
            (true, true) => {
                let span = span(self.block.l_header_offsets[j], self.block.l_headers[j]);
                &self.block.headers[span]
            }
            (true, false) => &[],
            (false, _) => self.rr_index.as_bytes(),
        }
    }

    fn has_quality(&self) -> bool {
        self.block.header.has_qualities()
    }

    fn tags(&self) -> Tags<'_> {
        match self.block.l_tags.get(self.index) {
            Some(&len) => {
                let span = span(self.block.l_tag_offsets[self.index], len);
                Tags::new_unchecked(&self.block.tags[span])
            }
            None => Tags::EMPTY,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Error;
    use crate::cbq::core::FileHeaderBuilder;
    use crate::cbq::core::codec::{Codec, PhraseMethod};
    use crate::{SequencingRecord, SequencingSegment};
    use zstd::zstd_safe;

    fn full_header(block_size: usize) -> FileHeader {
        FileHeaderBuilder::new()
            .paired(true)
            .headers(true)
            .qualities(true)
            .flags(true)
            .block_size(block_size)
            .build()
    }

    fn unpaired_header(block_size: usize) -> FileHeader {
        FileHeaderBuilder::new()
            .paired(false)
            .headers(false)
            .qualities(false)
            .flags(false)
            .block_size(block_size)
            .build()
    }

    fn full_record<'a>(
        s_seq: &'a [u8],
        x_seq: &'a [u8],
        s_qual: &'a [u8],
        x_qual: &'a [u8],
    ) -> SequencingRecord<'a> {
        SequencingRecord::new()
            .segment(SequencingSegment::new(s_seq).qual(s_qual).header(b"read1"))
            .segment(SequencingSegment::new(x_seq).qual(x_qual).header(b"read2"))
            .flag(42)
    }

    // ==================== On-disk compatibility with the legacy u64 packing ====================

    /// The byte-native encoder (padded to whole 8-byte words) must stay
    /// bit-identical with the legacy u64-per-32-bases packing so cbq files
    /// remain interchangeable across binseq versions in both directions.
    #[test]
    fn test_ebuf_matches_legacy_word_stream() {
        for len in [1usize, 5, 9, 31, 32, 33, 63, 64, 65, 127, 128, 129, 1000] {
            let seq: Vec<u8> = (0..len).map(|i| b"ACGT"[(i * 7 + 3) % 4]).collect();

            // new path, as performed by `encode_sequence`
            let mut ebuf = Vec::new();
            bitnuc::encode_resize(&seq, &mut ebuf);
            ebuf.resize(len.div_ceil(32) * 8, 0);

            // legacy path, as performed by the previous implementation
            let mut legacy_words: Vec<u64> = Vec::new();
            bitnuc_deprec::twobit::encode_with_invalid(&seq, &mut legacy_words).unwrap();
            assert_eq!(ebuf, cast_slice::<u64, u8>(&legacy_words), "len {len}");

            // legacy words decode with the new decoder (old files, new reader)
            let mut dbuf = Vec::new();
            bitnuc::decode_resize(cast_slice(&legacy_words), len, &mut dbuf).unwrap();
            assert_eq!(dbuf, seq, "len {len}");

            // new bytes decode with the legacy decoder (new files, old reader)
            let new_words: Vec<u64> = bytemuck::pod_collect_to_vec(&ebuf);
            let mut old_dbuf = Vec::new();
            bitnuc_deprec::twobit::decode(&new_words, len, &mut old_dbuf).unwrap();
            assert_eq!(old_dbuf, seq, "len {len}");
        }
    }

    /// N positions are restored from the Elias-Fano index regardless of how
    /// the encoder packs them, so blocks written with either bitnuc decode
    /// identically once `backfill_npos` runs.
    #[test]
    fn test_npos_backfill_covers_encoder_differences() {
        let seq = b"ACGTNNACGTNACGTACGTACGTACGTACGTNNNNACGTACGTACGTACGTACGTACGTACGTN";

        let header = unpaired_header(1 << 16);
        let mut block = ColumnarBlock::new(header);
        block
            .push(SequencingRecord::new().segment(SequencingSegment::new(seq)))
            .unwrap();

        let mut cctx = zstd_safe::CCtx::create();
        let mut buffer = Vec::new();
        let block_header = block.flush_to(&mut buffer, &mut cctx).unwrap().unwrap();

        let mut cursor = std::io::Cursor::new(buffer[block_header.encoded_len()..].to_vec());
        let mut reader_block = ColumnarBlock::new(header);
        reader_block.read_from(&mut cursor, block_header).unwrap();
        reader_block.decompress_columns().unwrap();

        let range = BlockRange::new(0, block_header.num_records);
        let rec = reader_block.iter_records(range).next().unwrap();
        assert_eq!(rec.seg_seq(0), seq);
    }

    // ==================== push()/validate_record() error paths ====================

    #[test]
    fn test_push_record_size_exceeds_block() {
        let mut block = ColumnarBlock::new(unpaired_header(4));
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGTACGTACGT"));
        let result = block.push(record);
        assert!(matches!(
            result,
            Err(Error::WriteError(
                WriteError::RecordSizeExceedsMaximumBlockSize(_, _)
            ))
        ));
    }

    #[test]
    fn test_push_block_full() {
        // Block fits exactly one record (32bp -> 1 word == 8 bytes, plus 8 of overhead)
        let mut block = ColumnarBlock::new(unpaired_header(16));
        let seq = vec![b'A'; 32];
        block
            .push(SequencingRecord::new().segment(SequencingSegment::new(&seq)))
            .unwrap();

        let result = block.push(SequencingRecord::new().segment(SequencingSegment::new(&seq)));
        assert!(matches!(
            result,
            Err(Error::CbqError(CbqError::BlockFull { .. }))
        ));
    }

    #[test]
    fn test_push_paired_mismatch() {
        let mut block = ColumnarBlock::new(full_header(1 << 16));
        // Full header requires paired, flags, headers, and qualities but this
        // record is missing all of them.
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGT"));
        let result = block.push(record);
        assert!(matches!(
            result,
            Err(Error::WriteError(WriteError::SegmentCount {
                expected: 2,
                found: 1
            }))
        ));
    }

    #[test]
    fn test_push_headers_mismatch() {
        let header = FileHeaderBuilder::new()
            .paired(false)
            .headers(true)
            .qualities(false)
            .flags(false)
            .block_size(1 << 16)
            .build();
        let mut block = ColumnarBlock::new(header);
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGT"));
        let result = block.push(record);
        assert!(matches!(
            result,
            Err(Error::WriteError(WriteError::ConfigurationMismatch {
                attribute: "header",
                ..
            }))
        ));
    }

    #[test]
    fn test_push_qualities_mismatch() {
        let header = FileHeaderBuilder::new()
            .paired(false)
            .headers(false)
            .qualities(true)
            .flags(false)
            .block_size(1 << 16)
            .build();
        let mut block = ColumnarBlock::new(header);
        let record = SequencingRecord::new().segment(SequencingSegment::new(b"ACGT"));
        let result = block.push(record);
        assert!(matches!(
            result,
            Err(Error::WriteError(WriteError::ConfigurationMismatch {
                attribute: "qualities",
                ..
            }))
        ));
    }

    #[test]
    fn test_usage() {
        let mut block = ColumnarBlock::new(unpaired_header(1 << 16));
        assert!(block.usage().abs() < f64::EPSILON);
        let seq = vec![b'A'; 32];
        block
            .push(SequencingRecord::new().segment(SequencingSegment::new(&seq)))
            .unwrap();
        assert!(block.usage() > 0.0);
    }

    // ==================== Internal error paths (direct private-method calls) ====================

    #[test]
    fn test_push_rejects_mismatched_record_untouched() {
        let header = |paired, flags, headers, qualities| {
            FileHeaderBuilder::new()
                .paired(paired)
                .flags(flags)
                .headers(headers)
                .qualities(qualities)
                .block_size(1 << 16)
                .build()
        };
        let one = [SequencingSegment::new(b"ACGT")];
        let one_hq = [SequencingSegment::new(b"ACGT").header(b"r").qual(b"IIII")];
        let short_qual = [SequencingSegment::new(b"ACGT").qual(b"III")];
        let x_no_header = [
            SequencingSegment::new(b"ACGT").header(b"r"),
            SequencingSegment::new(b"TT"),
        ];
        let cases: [(FileHeader, &[SequencingSegment], &str); 6] = [
            (header(true, false, false, false), &one, "segments"),
            (header(false, true, false, false), &one, "flag"),
            (header(false, false, true, false), &one, "header"),
            (header(true, false, true, false), &x_no_header, "header"),
            (header(false, false, false, true), &one, "qualities"),
            (
                header(false, false, false, true),
                &short_qual,
                "quality length",
            ),
        ];
        for (header, segments, what) in cases {
            let mut block = ColumnarBlock::new(header);
            let err = block
                .push(SequencingRecord::from_segments(segments, None))
                .unwrap_err();
            let ok = match &err {
                Error::WriteError(WriteError::SegmentCount { .. }) => what == "segments",
                Error::WriteError(WriteError::QualityLength { .. }) => what == "quality length",
                Error::WriteError(WriteError::ConfigurationMismatch { attribute, .. }) => {
                    *attribute == what
                }
                _ => false,
            };
            assert!(ok, "{what}: {err:?}");
            // nothing was appended
            assert_eq!(block.num_records, 0);
            assert!(block.l_seq.is_empty() && block.seq.is_empty() && block.l_headers.is_empty());
        }
        // extra segments and attributes are ignored
        let mut block = ColumnarBlock::new(header(false, false, false, false));
        block
            .push(SequencingRecord::from_segments(&x_no_header, Some(1)))
            .unwrap();
        block
            .push(SequencingRecord::from_segments(&one_hq, None))
            .unwrap();
        assert_eq!(block.num_sequences, 2);
    }

    #[test]
    fn test_take_incomplete_cannot_ingest() {
        let mut block = ColumnarBlock::new(unpaired_header(16));
        let seq = vec![b'A'; 32];
        block
            .push(SequencingRecord::new().segment(SequencingSegment::new(&seq)))
            .unwrap();

        let mut other = ColumnarBlock::new(unpaired_header(16));
        other
            .push(SequencingRecord::new().segment(SequencingSegment::new(&seq)))
            .unwrap();

        let result = block.take_incomplete(&other);
        assert!(matches!(
            result,
            Err(Error::CbqError(CbqError::CannotIngestBlock { .. }))
        ));
    }

    // ==================== Full round-trip through streaming (read_from/decompress_columns) ====================

    #[test]
    fn test_full_feature_roundtrip_streaming() {
        let s_seq = b"ACGTNACGT";
        let x_seq = b"TTGGNCCAA";
        let s_qual = vec![b'I'; s_seq.len()];
        let x_qual = vec![b'J'; x_seq.len()];

        let header = full_header(1 << 16);
        let mut block = ColumnarBlock::new(header);
        block
            .push(full_record(s_seq, x_seq, &s_qual, &x_qual))
            .unwrap();

        let mut cctx = zstd_safe::CCtx::create();
        let mut buffer = Vec::new();
        let block_header = block.flush_to(&mut buffer, &mut cctx).unwrap().unwrap();

        // Stream the compressed columns back through `read_from` + `decompress_columns`,
        // matching what the streaming `Reader` does.
        let mut cursor = std::io::Cursor::new(buffer[block_header.encoded_len()..].to_vec());
        let mut reader_block = ColumnarBlock::new(header);
        reader_block.read_from(&mut cursor, block_header).unwrap();
        reader_block.decompress_columns().unwrap();

        let range = BlockRange::new(0, block_header.num_records);
        let rec = reader_block.iter_records(range).next().unwrap();

        assert_eq!(rec.flag(), Some(42));
        assert_eq!(rec.seg_header(0), b"read1");
        assert_eq!(rec.seg_header(1), b"read2");
        assert_eq!(rec.num_segments(), 2);
        assert!(rec.has_quality());
        assert_eq!(rec.seg_qual(0), s_qual.as_slice());
        assert_eq!(rec.seg_qual(1), x_qual.as_slice());

        assert_eq!(rec.seg_seq(0), s_seq);
        assert_eq!(rec.seg_seq(1), x_seq);
    }

    // ==================== Full round-trip through decompress_from_bytes (mmap path) ====================

    #[test]
    fn test_full_feature_roundtrip_from_bytes() {
        let s_seq = b"ACGTNACGT";
        let x_seq = b"TTGGNCCAA";
        let s_qual = vec![b'I'; s_seq.len()];
        let x_qual = vec![b'J'; x_seq.len()];

        let header = full_header(1 << 16);
        let mut block = ColumnarBlock::new(header);
        block
            .push(full_record(s_seq, x_seq, &s_qual, &x_qual))
            .unwrap();

        let mut cctx = zstd_safe::CCtx::create();
        let mut buffer = Vec::new();
        let block_header = block.flush_to(&mut buffer, &mut cctx).unwrap().unwrap();

        // Skip the serialized block header - `decompress_from_bytes` expects
        // only the compressed column bytes, matching `MmapReader::load_block`.
        let column_bytes = &buffer[block_header.encoded_len()..];

        let mut dctx = zstd_safe::DCtx::create();
        let mut reader_block = ColumnarBlock::new(header);
        reader_block
            .decompress_from_bytes(column_bytes, block_header, &mut dctx)
            .unwrap();

        let range = BlockRange::new(0, block_header.num_records);
        let rec = reader_block.iter_records(range).next().unwrap();

        assert_eq!(rec.flag(), Some(42));
        assert_eq!(rec.seg_header(0), b"read1");
        assert_eq!(rec.seg_header(1), b"read2");
        assert_eq!(rec.num_segments(), 2);
        assert!(rec.has_quality());
        assert_eq!(rec.seg_qual(0), s_qual.as_slice());
        assert_eq!(rec.seg_qual(1), x_qual.as_slice());
        assert_eq!(rec.seg_seq(0), s_seq);
        assert_eq!(rec.seg_seq(1), x_seq);
    }

    // ==================== Default header fallback (no headers stored) ====================

    #[test]
    fn test_default_header_fallback_uses_record_index() {
        let header = unpaired_header(1 << 16);
        let mut block = ColumnarBlock::new(header);
        block
            .push(SequencingRecord::new().segment(SequencingSegment::new(b"ACGT")))
            .unwrap();

        let mut cctx = zstd_safe::CCtx::create();
        let mut buffer = Vec::new();
        let block_header = block.flush_to(&mut buffer, &mut cctx).unwrap().unwrap();

        let mut cursor = std::io::Cursor::new(buffer[block_header.encoded_len()..].to_vec());
        let mut reader_block = ColumnarBlock::new(header);
        reader_block.read_from(&mut cursor, block_header).unwrap();
        reader_block.decompress_columns().unwrap();

        let range = BlockRange::new(0, block_header.num_records);
        let rec = reader_block.iter_records(range).next().unwrap();
        assert_eq!(rec.seg_header(0), b"0");
        assert_eq!(rec.num_segments(), 1);
        assert!(!rec.has_quality());
        assert_eq!(rec.flag(), None);
    }

    // ==================== Column directory, codecs and checksums ====================

    /// Encode one full-feature record; returns (file header, block header, serialized block).
    fn encoded_full_block() -> (FileHeader, BlockHeader, Vec<u8>) {
        let header = full_header(1 << 16);
        let mut block = ColumnarBlock::new(header);
        let qual = vec![b'I'; 9];
        block
            .push(full_record(b"ACGTNACGT", b"TTGGNCCAA", &qual, &qual))
            .unwrap();
        let mut buffer = Vec::new();
        let bh = block
            .flush_to(&mut buffer, &mut zstd_safe::CCtx::create())
            .unwrap()
            .unwrap();
        (header, bh, buffer)
    }

    fn decode(header: FileHeader, bytes: &[u8]) -> Result<ColumnarBlock> {
        let bh = BlockHeader::from_bytes(bytes)?;
        let mut block = ColumnarBlock::new(header);
        block.decompress_from_bytes(
            &bytes[bh.encoded_len()..],
            bh,
            &mut zstd_safe::DCtx::create(),
        )?;
        Ok(block)
    }

    #[test]
    fn test_directory_lists_present_attributes() {
        let (_, bh, buffer) = encoded_full_block();
        let attrs: Vec<_> = bh.columns().map(|(a, _)| a).collect();
        assert_eq!(
            attrs,
            [
                Attribute::SeqLen,
                Attribute::Seq,
                Attribute::NPos,
                Attribute::Flags,
                Attribute::Headers,
                Attribute::Quality
            ]
        );
        assert_eq!(BlockHeader::from_bytes(&buffer).unwrap(), bh);
        assert_eq!(buffer.len(), bh.encoded_len() + bh.block_len());
        // tiny columns do not compress: the writer falls back to stored
        assert!(bh.columns().any(|(_, c)| c.codec() == Ok(Codec::Stored)));
        // headers raw layout: u64 lengths then names
        let h = bh.get(Attribute::Headers).unwrap();
        assert_eq!(h.raw_len, 2 * 8 + 10);
    }

    #[test]
    fn test_column_corruption_detected() {
        let (header, bh, buffer) = encoded_full_block();
        for (attribute, col) in bh.columns() {
            let mut bad = buffer.clone();
            bad[bh.encoded_len() + col.offset] ^= 0x01;
            assert!(
                matches!(
                    decode(header, &bad),
                    Err(Error::CbqError(CbqError::ColumnChecksumMismatch(a))) if a == attribute
                ),
                "{attribute:?}"
            );
        }
    }

    #[test]
    fn test_unknown_codec_is_an_error() {
        let (header, bh, mut buffer) = encoded_full_block();
        // the quality column is the last directory entry; its codec is byte 1 of the entry
        let entry = bh.encoded_len() - 32;
        assert_eq!(buffer[entry], Attribute::Quality as u8);
        buffer[entry + 1] = 200;
        super::super::block_header::reseal(&mut buffer[..bh.encoded_len()]);
        let parsed = BlockHeader::from_bytes(&buffer).unwrap();
        assert_eq!(parsed.get(Attribute::Quality).unwrap().codec(), Err(200));
        assert!(matches!(
            decode(header, &buffer),
            Err(Error::CbqError(CbqError::UnsupportedCodec {
                attribute: Attribute::Quality,
                codec: 200
            }))
        ));
    }

    #[test]
    fn test_unknown_attribute_is_skipped() {
        fn records(block: &ColumnarBlock, n: u64) -> Vec<(Option<u64>, Vec<Vec<u8>>)> {
            block
                .iter_records(BlockRange::new(0, n))
                .map(|r| {
                    let fields = [
                        r.seg_seq(0),
                        r.seg_seq(1),
                        r.seg_header(0),
                        r.seg_header(1),
                        r.seg_qual(0),
                    ];
                    let fields = fields
                        .into_iter()
                        .chain([r.seg_qual(1)])
                        .map(<[u8]>::to_vec);
                    (r.flag(), fields.collect())
                })
                .collect()
        }

        let (header, bh, buffer) = encoded_full_block();
        let expected = records(&decode(header, &buffer).unwrap(), bh.num_records);

        // forge a trailing column with an attribute id unknown to this build
        let payload = b"from the future";
        let mut entry = vec![Attribute::COUNT as u8, 1, 0, 0, 0, 0, 0, 0];
        entry.extend_from_slice(&(payload.len() as u64).to_le_bytes());
        entry.extend_from_slice(&99u64.to_le_bytes());
        entry.extend_from_slice(&xxh3_64(payload).to_le_bytes());
        let mut forged = buffer[..bh.encoded_len()].to_vec();
        forged[4] += 1;
        forged.extend_from_slice(&entry);
        super::super::block_header::reseal(&mut forged);
        forged.extend_from_slice(&buffer[bh.encoded_len()..]);
        forged.extend_from_slice(payload);

        let fbh = BlockHeader::from_bytes(&forged).unwrap();
        assert_eq!(
            fbh.unknown_attributes().collect::<Vec<_>>(),
            [Attribute::COUNT as u8]
        );
        assert_eq!(bh.unknown_attributes().count(), 0);
        assert_eq!(forged.len(), fbh.encoded_len() + fbh.block_len());
        assert_eq!(fbh.columns().count(), bh.columns().count());

        let mut stream = ColumnarBlock::new(header);
        stream
            .read_from(&mut &forged[fbh.encoded_len()..], fbh)
            .unwrap();
        stream.decompress_columns().unwrap();
        let mmap = decode(header, &forged).unwrap();
        assert_eq!(records(&stream, fbh.num_records), expected);
        assert_eq!(records(&mmap, fbh.num_records), expected);

        // unknown ids still obey the ascending order rule
        let mut bad = forged[..fbh.encoded_len()].to_vec();
        let last = bad.len() - 32;
        bad[last] = Attribute::Quality as u8;
        super::super::block_header::reseal(&mut bad);
        assert!(BlockHeader::from_bytes(&bad).is_err());
    }

    #[test]
    fn test_raw_len_mismatch_is_an_error() {
        let (header, bh, mut buffer) = encoded_full_block();
        // claim a longer quality column: decoding must refuse rather than allocate it
        let raw_len = bh.encoded_len() - 32 + 16;
        buffer[raw_len..raw_len + 8].copy_from_slice(&(1u64 << 40).to_le_bytes());
        super::super::block_header::reseal(&mut buffer[..bh.encoded_len()]);
        assert!(matches!(
            decode(header, &buffer),
            Err(Error::CbqError(CbqError::ColumnLengthMismatch { .. }))
        ));
    }

    #[test]
    fn test_missing_column_is_an_error() {
        // a file that declares qualities must carry the quality column
        let (header, _, buffer) = encoded_full_block();
        let no_qual = FileHeaderBuilder::new()
            .paired(true)
            .flags(true)
            .headers(true)
            .qualities(false)
            .build();
        assert!(decode(no_qual, &buffer).is_err());
        assert!(decode(header, &buffer).is_ok());
    }

    #[test]
    fn test_empty_headers_roundtrip() {
        let header = FileHeaderBuilder::new().headers(true).build();
        let mut block = ColumnarBlock::new(header);
        for _ in 0..3 {
            block
                .push(
                    SequencingRecord::new()
                        .segment(SequencingSegment::new(b"ACGT").qual(b"IIII").header(b"")),
                )
                .unwrap();
        }
        let mut buffer = Vec::new();
        block
            .flush_to(&mut buffer, &mut zstd_safe::CCtx::create())
            .unwrap();
        let decoded = decode(header, &buffer).unwrap();
        let recs: Vec<_> = decoded.iter_records(BlockRange::new(0, 3)).collect();
        assert_eq!(recs.len(), 3);
        assert!(recs.iter().all(|r| r.seg_header(0).is_empty()));
    }

    // ==================== Quality codec policy and phrase codec ====================

    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        *state >> 33
    }

    /// Skewed 3-symbol qualities, like binned Illumina data.
    fn binned(state: &mut u64) -> u8 {
        match lcg(state) % 100 {
            0..=84 => b'F',
            85..=94 => b':',
            _ => b'#',
        }
    }

    /// ~Uniform over 40 values: zstd beats the phrase codec here.
    fn uniform(state: &mut u64) -> u8 {
        b'!' + (lcg(state) % 40) as u8
    }

    /// Flushes 300 unpaired records with qualities from `qual` through `block`, checks
    /// that they decode back on both read paths, and returns the quality codec used.
    fn flush_quals(block: &mut ColumnarBlock, mut qual: impl FnMut() -> u8) -> (Codec, Vec<u8>) {
        let seq = b"ACGTTGCAAC".repeat(15);
        let mut quals = Vec::new();
        for _ in 0..300 {
            let q: Vec<u8> = (0..seq.len()).map(|_| qual()).collect();
            block
                .push(SequencingRecord::new().segment(SequencingSegment::new(&seq).qual(&q)))
                .unwrap();
            quals.push(q);
        }
        let mut buffer = Vec::new();
        let bh = block
            .flush_to(&mut buffer, &mut zstd_safe::CCtx::create())
            .unwrap()
            .unwrap();

        let header = block.header;
        let mut stream = ColumnarBlock::new(header);
        stream
            .read_from(&mut &buffer[bh.encoded_len()..], bh)
            .unwrap();
        stream.decompress_columns().unwrap();
        let mmap = decode(header, &buffer).unwrap();
        for decoded in [&stream, &mmap] {
            let recs = decoded.iter_records(BlockRange::new(0, bh.num_records));
            for (rec, q) in recs.zip(&quals) {
                assert_eq!(rec.seg_qual(0), q.as_slice());
            }
        }
        let codec = bh.get(Attribute::Quality).unwrap().codec().unwrap();
        (codec, buffer)
    }

    fn qual_block(policy: CodecPolicy) -> ColumnarBlock {
        let header = FileHeaderBuilder::new()
            .qualities(true)
            .headers(false)
            .build();
        let mut block = ColumnarBlock::new(header);
        block.set_codec_policy(Attribute::Quality, policy).unwrap();
        block
    }

    #[test]
    fn test_auto_quality_picks_phrase_on_binned_data() {
        let mut block = qual_block(CodecPolicy::Auto);
        let mut state = 11;
        assert_eq!(
            flush_quals(&mut block, || binned(&mut state)).0,
            Codec::Phrase
        );
        assert_eq!(
            flush_quals(&mut block, || binned(&mut state)).0,
            Codec::Phrase
        );
    }

    #[test]
    fn test_auto_quality_first_block_decides() {
        // block 1 is high-entropy -> zstd; block 2 would suit phrase but keeps zstd
        let mut block = qual_block(CodecPolicy::Auto);
        let mut state = 7;
        assert_eq!(
            flush_quals(&mut block, || uniform(&mut state)).0,
            Codec::Zstd
        );
        assert_eq!(
            flush_quals(&mut block, || binned(&mut state)).0,
            Codec::Zstd
        );
    }

    #[test]
    fn test_fixed_quality_codecs() {
        let mut state = 7;
        for codec in [Codec::Phrase, Codec::Zstd, Codec::Stored] {
            let mut block = qual_block(CodecPolicy::Fixed(codec));
            assert_eq!(flush_quals(&mut block, || uniform(&mut state)).0, codec);
        }
    }

    #[test]
    fn test_forced_phrase_method_is_used() {
        for (method, byte) in [(PhraseMethod::Phrase, 1), (PhraseMethod::Trie, 2)] {
            let mut block = qual_block(CodecPolicy::Phrase(method));
            let mut state = 5;
            let (codec, buffer) = flush_quals(&mut block, || binned(&mut state));
            assert_eq!(codec, Codec::Phrase);
            // the phrase-codec buffer's first byte names its method
            let bh = BlockHeader::from_bytes(&buffer).unwrap();
            let col = bh.get(Attribute::Quality).unwrap();
            assert_eq!(buffer[bh.encoded_len() + col.offset], byte, "{method:?}");
        }
    }

    #[test]
    fn test_phrase_only_valid_for_quality() {
        let mut block = qual_block(CodecPolicy::Auto);
        assert!(
            block
                .set_codec_policy(Attribute::Seq, CodecPolicy::Fixed(Codec::Phrase))
                .is_err()
        );
        assert!(
            block
                .set_codec_policy(Attribute::Headers, CodecPolicy::Phrase(PhraseMethod::Trie))
                .is_err()
        );
        block
            .set_codec_policy(Attribute::Seq, CodecPolicy::Fixed(Codec::Stored))
            .unwrap();

        // a reader refuses a phrase-coded sequence column
        let (header, bh, mut buffer) = encoded_full_block();
        let entry = bh.encoded_len() - 32 * (bh.columns().count() - Attribute::Seq as usize);
        assert_eq!(buffer[entry], Attribute::Seq as u8);
        buffer[entry + 1] = Codec::Phrase as u8;
        super::super::block_header::reseal(&mut buffer[..bh.encoded_len()]);
        assert!(matches!(
            decode(header, &buffer),
            Err(Error::CbqError(CbqError::UnsupportedCodec {
                attribute: Attribute::Seq,
                codec: 2
            }))
        ));
    }

    #[test]
    fn test_phrase_declared_length_checked() {
        let mut block = qual_block(CodecPolicy::Fixed(Codec::Phrase));
        let mut state = 3;
        let (_, mut buffer) = flush_quals(&mut block, || binned(&mut state));
        let bh = BlockHeader::from_bytes(&buffer).unwrap();
        let col = *bh.get(Attribute::Quality).unwrap();
        // bump the buffer's varint length (byte 1, after the method byte) and re-checksum
        let start = bh.encoded_len() + col.offset;
        buffer[start + 1] ^= 0x01;
        let sum = xxh3_64(&buffer[start..start + col.z_len as usize]);
        let entry = bh.encoded_len() - 32;
        buffer[entry + 24..entry + 32].copy_from_slice(&sum.to_le_bytes());
        super::super::block_header::reseal(&mut buffer[..bh.encoded_len()]);
        assert!(matches!(
            decode(block.header, &buffer),
            Err(Error::CbqError(CbqError::ColumnLengthMismatch {
                attribute: Attribute::Quality,
                ..
            }))
        ));
    }

    // ==================== Tokenized header column ====================

    fn illumina_names(n: u64) -> Vec<Vec<u8>> {
        (0..n)
            .map(|i| {
                format!(
                    "LH00544:371:232MVLLT3:8:1101:{}:{}",
                    (i * 7919) % 30000,
                    1000 + i * 16
                )
                .into_bytes()
            })
            .collect()
    }

    /// Flushes `names` (one per segment, records in order) through `block`, checks they
    /// decode back on both read paths, and returns the headers codec used.
    fn flush_names(block: &mut ColumnarBlock, names: &[Vec<u8>]) -> (Codec, Vec<u8>) {
        for group in names.chunks(block.header.num_segments()) {
            let segments: Vec<_> = group
                .iter()
                .map(|name| SequencingSegment::new(b"ACGT").header(name))
                .collect();
            block
                .push(SequencingRecord::from_segments(&segments, None))
                .unwrap();
        }
        let mut buffer = Vec::new();
        let bh = block
            .flush_to(&mut buffer, &mut zstd_safe::CCtx::create())
            .unwrap()
            .unwrap();

        let header = block.header;
        let mut stream = ColumnarBlock::new(header);
        stream
            .read_from(&mut &buffer[bh.encoded_len()..], bh)
            .unwrap();
        stream.decompress_columns().unwrap();
        let mmap = decode(header, &buffer).unwrap();
        for decoded in [&stream, &mmap] {
            let got: Vec<Vec<u8>> = decoded
                .iter_records(BlockRange::new(0, bh.num_records))
                .flat_map(|r| {
                    r.segments()
                        .map(|s| s.header().to_vec())
                        .collect::<Vec<_>>()
                })
                .collect();
            assert_eq!(got, names);
        }
        let col = bh.get(Attribute::Headers).unwrap();
        let n_bytes: usize = names.iter().map(Vec::len).sum();
        assert_eq!(col.raw_len as usize, names.len() * 8 + n_bytes);
        (col.codec().unwrap(), buffer)
    }

    fn name_block(segments: u8, policy: CodecPolicy) -> ColumnarBlock {
        let header = FileHeaderBuilder::new()
            .segments(segments)
            .headers(true)
            .qualities(false)
            .build();
        let mut block = ColumnarBlock::new(header);
        block.set_codec_policy(Attribute::Headers, policy).unwrap();
        block
    }

    #[test]
    fn test_name_tok_is_default() {
        let names = illumina_names(500);
        let mut block = name_block(1, CodecPolicy::Auto);
        assert_eq!(flush_names(&mut block, &names).0, Codec::NameTok);
        let mut block = name_block(1, CodecPolicy::Fixed(Codec::NameTok));
        assert_eq!(flush_names(&mut block, &names).0, Codec::NameTok);
        assert_eq!(flush_names(&mut block, &names).0, Codec::NameTok);
    }

    #[test]
    fn test_name_tok_paired_roundtrip() {
        let names: Vec<Vec<u8>> = illumina_names(250)
            .into_iter()
            .flat_map(|n| {
                let mut x = n.clone();
                x.extend_from_slice(b" 2:N:0:ACGT");
                let mut s = n;
                s.extend_from_slice(b" 1:N:0:ACGT");
                [s, x]
            })
            .collect();
        let mut block = name_block(2, CodecPolicy::Fixed(Codec::NameTok));
        assert_eq!(flush_names(&mut block, &names).0, Codec::NameTok);
    }

    /// The tokenizer's lanes cover two segments; three fall back to zstd and still decode.
    #[test]
    fn test_name_tok_three_segments_falls_back() {
        let names: Vec<Vec<u8>> = illumina_names(300);
        let mut block = name_block(3, CodecPolicy::Fixed(Codec::NameTok));
        assert_eq!(flush_names(&mut block, &names).0, Codec::Zstd);
    }

    /// Three segments of different lengths, with N, qualities, headers and a flag,
    /// survive both read paths.
    #[test]
    fn test_three_segment_roundtrip() {
        let header = FileHeaderBuilder::new()
            .segments(3)
            .flags(true)
            .block_size(1 << 16)
            .build();
        let seqs: [&[u8]; 3] = [b"ACGTNACGT", b"TTGGCC", b"NNAC"];
        let quals: Vec<Vec<u8>> = seqs.iter().map(|s| vec![b'F'; s.len()]).collect();
        let names = [b"r1".as_slice(), b"r2", b"i1"];
        let mut block = ColumnarBlock::new(header);
        for i in 0..10u64 {
            let segments: Vec<_> = (0..3)
                .map(|s| {
                    SequencingSegment::new(seqs[s])
                        .qual(&quals[s])
                        .header(names[s])
                })
                .collect();
            block
                .push(SequencingRecord::from_segments(&segments, Some(i)))
                .unwrap();
        }
        // a pair is the wrong shape for this file and is rejected
        let pair = full_record(b"ACGT", b"ACGT", b"FFFF", b"FFFF");
        assert!(block.push(pair).is_err());

        let mut buffer = Vec::new();
        let bh = block
            .flush_to(&mut buffer, &mut zstd_safe::CCtx::create())
            .unwrap()
            .unwrap();
        let mut stream = ColumnarBlock::new(header);
        stream
            .read_from(&mut &buffer[bh.encoded_len()..], bh)
            .unwrap();
        stream.decompress_columns().unwrap();
        let mmap = decode(header, &buffer).unwrap();
        for decoded in [&stream, &mmap] {
            let records: Vec<_> = decoded
                .iter_records(BlockRange::new(0, bh.num_records))
                .collect();
            assert_eq!(records.len(), 10);
            for (i, rec) in records.iter().enumerate() {
                assert_eq!(rec.flag(), Some(i as u64));
                assert_eq!(rec.num_segments(), 3);
                for seg in rec.segments() {
                    let s = seg.index();
                    assert_eq!(seg.seq(), seqs[s]);
                    assert_eq!(seg.qual(), quals[s].as_slice());
                    assert_eq!(seg.header(), names[s]);
                }
            }
        }
    }

    #[test]
    fn test_unshaped_names_fall_back_to_zstd() {
        let ragged: Vec<Vec<u8>> = (0..200)
            .map(|i| "x1:".repeat(1 + i % 7).into_bytes())
            .collect();
        for policy in [CodecPolicy::Auto, CodecPolicy::Fixed(Codec::NameTok)] {
            let mut block = name_block(1, policy);
            assert_eq!(
                flush_names(&mut block, &ragged).0,
                Codec::Zstd,
                "{policy:?}"
            );
        }
    }

    #[test]
    fn test_fixed_header_codecs() {
        let names = illumina_names(300);
        for codec in [Codec::NameTok, Codec::Zstd, Codec::Stored] {
            let mut block = name_block(1, CodecPolicy::Fixed(codec));
            assert_eq!(flush_names(&mut block, &names).0, codec);
        }
    }

    #[test]
    fn test_empty_names_never_tokenized() {
        for policy in [CodecPolicy::Auto, CodecPolicy::Fixed(Codec::NameTok)] {
            let mut block = name_block(1, policy);
            assert_ne!(
                flush_names(&mut block, &vec![Vec::new(); 50]).0,
                Codec::NameTok
            );
        }
    }

    #[test]
    fn test_name_tok_only_valid_for_headers() {
        let mut block = name_block(1, CodecPolicy::Auto);
        assert!(
            block
                .set_codec_policy(Attribute::Quality, CodecPolicy::Fixed(Codec::NameTok))
                .is_err()
        );
        // a reader refuses a tokenized quality column
        let (header, bh, mut buffer) = encoded_full_block();
        let entry = bh.encoded_len() - 32;
        assert_eq!(buffer[entry], Attribute::Quality as u8);
        buffer[entry + 1] = Codec::NameTok as u8;
        super::super::block_header::reseal(&mut buffer[..bh.encoded_len()]);
        assert!(matches!(
            decode(header, &buffer),
            Err(Error::CbqError(CbqError::UnsupportedCodec {
                attribute: Attribute::Quality,
                codec: 3
            }))
        ));
    }

    #[test]
    fn test_name_tok_raw_len_checked() {
        let mut block = name_block(1, CodecPolicy::Fixed(Codec::NameTok));
        let (_, mut buffer) = flush_names(&mut block, &illumina_names(100));
        let bh = BlockHeader::from_bytes(&buffer).unwrap();
        let col = *bh.get(Attribute::Headers).unwrap();
        // the headers entry is last (no qualities); its raw_len is bytes 16..24 of the entry
        let entry = bh.encoded_len() - 32;
        assert_eq!(buffer[entry], Attribute::Headers as u8);
        for raw_len in [col.raw_len - 1, col.raw_len + 1, 1 << 40] {
            buffer[entry + 16..entry + 24].copy_from_slice(&raw_len.to_le_bytes());
            super::super::block_header::reseal(&mut buffer[..bh.encoded_len()]);
            assert!(decode(block.header, &buffer).is_err(), "{raw_len}");
        }
    }

    // ==================== Decode-time size bounds ====================

    /// Every block the writer produces passes the decoder's `block_size` bounds, including
    /// records close to `block_size` and blocks of empty records.
    #[test]
    fn test_writer_blocks_pass_size_bounds() {
        let block_size = 512;
        let mut state = 7;
        for config in 0..16u8 {
            let [paired, headers, quals, flags] = [1, 2, 4, 8].map(|bit| config & bit != 0);
            let header = FileHeaderBuilder::new()
                .paired(paired)
                .headers(headers)
                .qualities(quals)
                .flags(flags)
                .block_size(block_size)
                .build();
            let mut block = ColumnarBlock::new(header);
            let mut pushed = Vec::new();
            let flush = |block: &mut ColumnarBlock, pushed: &mut Vec<Vec<u8>>| {
                let mut buffer = Vec::new();
                block
                    .flush_to(&mut buffer, &mut zstd_safe::CCtx::create())
                    .unwrap();
                let decoded = decode(header, &buffer).unwrap();
                let range = BlockRange::new(0, pushed.len() as u64);
                let seqs: Vec<_> = decoded
                    .iter_records(range)
                    .map(|r| r.seg_seq(0).to_vec())
                    .collect();
                assert_eq!(&seqs, pushed, "config {config}");
                pushed.clear();
            };
            for i in 0..600 {
                // empty, short, and long records (up to all of block_size)
                let len = match lcg(&mut state) % 4 {
                    0 => 0,
                    1 => lcg(&mut state) as usize % 500,
                    _ => lcg(&mut state) as usize % 40,
                };
                let seq: Vec<u8> = (0..len)
                    .map(|_| b"ACGTN"[lcg(&mut state) as usize % 5])
                    .collect();
                let qual = vec![b'I'; len];
                let name = format!("r{i}");
                let segment = SequencingSegment::new(&seq)
                    .header(name.as_bytes())
                    .qual(&qual);
                let mut record = SequencingRecord::new().segment(segment).flag(i);
                if paired {
                    record = record.segment(segment);
                }
                if block.record_size(&record) > block_size {
                    continue;
                }
                if !block.can_fit(&record) {
                    flush(&mut block, &mut pushed);
                }
                block.push(record).unwrap();
                pushed.push(seq);
            }
            flush(&mut block, &mut pushed);
        }
    }

    /// Forged sizes fail before anything is allocated for them.
    #[test]
    fn test_forged_sizes_fail_fast() {
        let start = std::time::Instant::now();
        let (header, bh, buffer) = encoded_full_block();
        assert!(bh.get(Attribute::NPos).is_some());
        let forge = |at: usize, value: u64| {
            let mut bad = buffer.clone();
            bad[at..at + 8].copy_from_slice(&value.to_le_bytes());
            super::super::block_header::reseal(&mut bad[..bh.encoded_len()]);
            decode(header, &bad)
        };
        // every column's raw_len (bytes 16..24 of each 32-byte directory entry)
        for entry in (40..bh.encoded_len()).step_by(32) {
            assert!(forge(entry + 16, 1 << 40).is_err(), "entry {entry}");
        }
        // record count (with a matching sequence count) and nuclen
        let mut bad = buffer.clone();
        bad[8..16].copy_from_slice(&(1u64 << 40).to_le_bytes());
        bad[16..24].copy_from_slice(&(2u64 << 40).to_le_bytes());
        super::super::block_header::reseal(&mut bad[..bh.encoded_len()]);
        assert!(matches!(
            decode(header, &bad),
            Err(Error::CbqError(CbqError::MalformedBlock(_)))
        ));
        assert!(forge(24, 1 << 40).is_err());
        assert!(start.elapsed() < std::time::Duration::from_secs(1));
    }

    /// A version 1 block of empty records (which the old writer counted as 0 bytes) decodes
    /// although its sequence-length column exceeds `block_size`.
    #[test]
    fn test_v1_empty_records_decode() {
        let n = 100u64;
        let seq_lens = zstd::encode_all(&vec![0u8; n as usize * 8][..], 0).unwrap();
        let seq = zstd::encode_all(&[][..], 0).unwrap();
        // RawHeaderV1: magic, version, padding, 7 compressed lengths, nuclen, len_nef,
        // num_records, num_sequences
        let mut bytes = b"BLK\x01\0\0\0\0".to_vec();
        for v in [
            seq_lens.len() as u64,
            0,
            0,
            seq.len() as u64,
            0,
            0,
            0,
            0,
            0,
            n,
            n,
        ] {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        bytes.extend_from_slice(&seq_lens);
        bytes.extend_from_slice(&seq);

        let block = decode(unpaired_header(64), &bytes).unwrap();
        assert!(n * 8 > 64);
        let range = BlockRange::new(0, n);
        assert_eq!(
            block
                .iter_records(range)
                .filter(|r| r.seg_len(0) == 0)
                .count(),
            n as usize
        );

        // the reader's absolute limit still applies
        let mut limited = ColumnarBlock::new(unpaired_header(64));
        limited.max_block_size = n * 8 - 1;
        let bh = BlockHeader::from_bytes(&bytes).unwrap();
        let data = &bytes[bh.encoded_len()..];
        let dctx = &mut zstd_safe::DCtx::create();
        assert!(limited.decompress_from_bytes(data, bh, dctx).is_err());
    }

    // ==================== Selective decoding ====================

    type Fields = (u64, Option<u64>, [Vec<u8>; 6]);

    fn fields(block: &ColumnarBlock) -> Vec<Fields> {
        block
            .iter_records(BlockRange::new(0, block.num_records as u64))
            .map(|r| {
                let f = [
                    r.seg_seq(0),
                    r.seg_seq(1),
                    r.seg_header(0),
                    r.seg_header(1),
                    r.seg_qual(0),
                    r.seg_qual(1),
                ];
                (
                    (r.seg_len(0) + r.seg_len(1)) as u64,
                    r.flag(),
                    f.map(<[u8]>::to_vec),
                )
            })
            .collect()
    }

    /// A paired block with every attribute, `N`s and `NameTok` headers.
    fn selective_block() -> (FileHeader, Vec<u8>) {
        let header = full_header(1 << 20);
        let mut block = ColumnarBlock::new(header);
        block
            .set_codec_policy(Attribute::Headers, CodecPolicy::Fixed(Codec::NameTok))
            .unwrap();
        let names = illumina_names(200);
        let mut state = 7;
        for (i, name) in names.iter().enumerate() {
            let len = 20 + i % 13;
            let seq: Vec<u8> = (0..len).map(|j| b"ACGTN"[(i + j * j) % 5]).collect();
            let qual: Vec<u8> = (0..len).map(|_| binned(&mut state)).collect();
            let rec = SequencingRecord::new()
                .segment(SequencingSegment::new(&seq).qual(&qual).header(name))
                .segment(
                    SequencingSegment::new(&seq[1..])
                        .qual(&qual[1..])
                        .header(name),
                )
                .flag(i as u64);
            block.push(rec).unwrap();
        }
        let mut buffer = Vec::new();
        let bh = block
            .flush_to(&mut buffer, &mut zstd_safe::CCtx::create())
            .unwrap()
            .unwrap();
        assert_eq!(
            bh.get(Attribute::Headers).unwrap().codec(),
            Ok(Codec::NameTok)
        );
        assert!(bh.get(Attribute::NPos).is_some());
        (header, buffer)
    }

    fn decode_only(header: FileHeader, bytes: &[u8], attrs: &[Attribute]) -> Result<ColumnarBlock> {
        let bh = BlockHeader::from_bytes(bytes)?;
        let mut block = ColumnarBlock::new(header);
        block.set_decode(AttributeSet::new(attrs));
        block.decompress_from_bytes(
            &bytes[bh.encoded_len()..],
            bh,
            &mut zstd_safe::DCtx::create(),
        )?;
        Ok(block)
    }

    #[test]
    fn test_selective_decode_matches_full() {
        use Attribute::{Flags, Headers, Quality, Seq};
        let (header, buffer) = selective_block();
        let full = fields(&decode(header, &buffer).unwrap());
        assert!(full.iter().any(|f| f.2[0].contains(&b'N')));
        let sets: &[&[Attribute]] = &[
            &[],
            &[Seq],
            &[Headers],
            &[Quality],
            &[Flags],
            &[Seq, Quality],
            &[Headers, Quality],
            &[Seq, Headers, Flags],
        ];
        for &attrs in sets {
            let set = AttributeSet::new(attrs);
            let got = fields(&decode_only(header, &buffer, attrs).unwrap());
            assert_eq!(got.len(), full.len());
            let field_attr = [Seq, Seq, Headers, Headers, Quality, Quality];
            for (g, f) in got.iter().zip(&full) {
                assert_eq!(g.0, f.0, "{attrs:?}: lengths always decode");
                let flag = if set.contains(Flags) { f.1 } else { None };
                assert_eq!(g.1, flag, "{attrs:?}");
                for (k, attr) in field_attr.into_iter().enumerate() {
                    let want: &[u8] = if set.contains(attr) { &f.2[k] } else { &[] };
                    assert_eq!(g.2[k], want, "{attrs:?} field {k}");
                }
            }
        }
    }

    /// Directory entry offset of `attribute` (entries follow the 40-byte prefix in order).
    fn entry_of(bh: &BlockHeader, attribute: Attribute) -> usize {
        40 + 32 * bh.columns().position(|(a, _)| a == attribute).unwrap()
    }

    #[test]
    fn test_unrequested_columns_are_not_checked() {
        let (header, buffer) = selective_block();
        let bh = BlockHeader::from_bytes(&buffer).unwrap();
        for (attribute, col) in bh.columns() {
            // corrupt bytes
            let mut bad = buffer.clone();
            bad[bh.encoded_len() + col.offset] ^= 0x01;
            assert_eq!(
                decode_only(header, &bad, &[]).is_ok(),
                attribute != Attribute::SeqLen,
                "{attribute:?}"
            );
            assert!(decode_only(header, &bad, &[attribute]).is_err());

            // unknown codec
            let mut bad = buffer.clone();
            let entry = entry_of(&bh, attribute);
            assert_eq!(bad[entry], attribute as u8);
            bad[entry + 1] = 200;
            super::super::block_header::reseal(&mut bad[..bh.encoded_len()]);
            assert_eq!(
                decode_only(header, &bad, &[]).is_ok(),
                attribute != Attribute::SeqLen,
                "{attribute:?}"
            );
            assert!(matches!(
                decode_only(header, &bad, &[attribute]),
                Err(Error::CbqError(CbqError::UnsupportedCodec { attribute: a, codec: 200 })) if a == attribute
            ));
        }

        // `Seq` pulls in `NPos`
        let npos = bh.get(Attribute::NPos).unwrap();
        let mut bad = buffer.clone();
        bad[bh.encoded_len() + npos.offset] ^= 0x01;
        assert!(matches!(
            decode_only(header, &bad, &[Attribute::Seq]),
            Err(Error::CbqError(CbqError::ColumnChecksumMismatch(
                Attribute::NPos
            )))
        ));
    }
}
