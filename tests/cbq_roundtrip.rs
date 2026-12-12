//! Write -> read round-trip property tests for CBQ.
//!
//! Every test writes records the writer accepts and reads them back through the stream
//! `Reader` and the `MmapReader`, asserting exact equality of every field. The `bug_*`
//! tests reproduce bugs these found. The slow randomized tests are ignored by default:
//!
//! ```text
//! cargo test --release --all-features --test cbq_roundtrip -- --include-ignored
//! ```
//!
//! `HUNT_SEED` and `HUNT_ITERS` vary the random tests.
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    clippy::similar_names,
    clippy::too_many_lines
)]

use std::io::Write as _;
use std::sync::{Arc, Mutex};

use binseq::cbq::{
    Attribute, AttributeSet, Codec, CodecPolicy, ColumnarBlockWriter, FileHeaderBuilder,
    MmapReader, PhraseMethod, Reader,
};
use binseq::{
    BinseqRecord, ParallelProcessor, ParallelReader, SequencingRecord, SequencingSegment, TagBuf,
};

// ---------------------------------------------------------------- rng

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
    fn chance(&mut self, pct: usize) -> bool {
        self.below(100) < pct
    }
    fn pick<'a, T>(&mut self, xs: &'a [T]) -> &'a T {
        &xs[self.below(xs.len())]
    }
}

// ---------------------------------------------------------------- model

#[derive(Clone, Debug, PartialEq, Eq)]
struct Seg {
    seq: Vec<u8>,
    qual: Vec<u8>,
    header: Vec<u8>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Rec {
    segs: Vec<Seg>,
    flag: Option<u64>,
    tags: Vec<u8>,
}

#[derive(Clone, Debug)]
struct Cfg {
    segments: u8,
    flags: bool,
    headers: bool,
    qualities: bool,
    block_size: usize,
    level: i32,
    policies: Vec<(Attribute, CodecPolicy)>,
    /// flush after a record with this probability (percent)
    flush_pct: usize,
}

impl Cfg {
    fn new(segments: u8) -> Self {
        Self {
            segments,
            flags: true,
            headers: true,
            qualities: true,
            block_size: 1 << 16,
            level: 0,
            policies: Vec::new(),
            flush_pct: 0,
        }
    }
    fn header(&self) -> binseq::cbq::FileHeader {
        FileHeaderBuilder::new()
            .segments(self.segments)
            .flags(self.flags)
            .headers(self.headers)
            .qualities(self.qualities)
            .block_size(self.block_size)
            .build()
    }
}

fn record_of(r: &Rec) -> (Vec<SequencingSegment<'_>>, Option<u64>) {
    let segs = r
        .segs
        .iter()
        .map(|s| {
            SequencingSegment::new(&s.seq)
                .qual(&s.qual)
                .header(&s.header)
        })
        .collect();
    (segs, r.flag)
}

fn write_with(cfg: &Cfg, recs: &[Rec], rng: &mut Rng) -> binseq::Result<Vec<u8>> {
    let mut w = ColumnarBlockWriter::new(Vec::new(), cfg.header())?;
    w.set_compression_level(cfg.level)?;
    for &(a, p) in &cfg.policies {
        w.set_codec_policy(a, p)?;
    }
    if cfg.flush_pct == 1 || cfg.flush_pct == 0 && cfg.level == 3 {
        // sample a prefix and settle the codecs first
        for r in recs {
            let (segs, flag) = record_of(r);
            if !w.push_sample(SequencingRecord::from_segments(&segs, flag).tags(&r.tags))? {
                break;
            }
        }
        w.settle_codec_policies()?;
    }
    for r in recs {
        let (segs, flag) = record_of(r);
        let rec = SequencingRecord::from_segments(&segs, flag).tags(&r.tags);
        w.push(rec)?;
        if cfg.flush_pct > 0 && rng.chance(cfg.flush_pct) {
            w.flush()?;
        }
    }
    w.finish()?;
    Ok(w.inner_data().to_vec())
}

/// What a record reads back as, given the file configuration.
fn expected(cfg: &Cfg, r: &Rec) -> Rec {
    let n = cfg.segments as usize;
    Rec {
        segs: r.segs[..n]
            .iter()
            .map(|s| Seg {
                seq: s
                    .seq
                    .iter()
                    .map(|&b| match b {
                        b'a' => b'A',
                        b'c' => b'C',
                        b'g' => b'G',
                        b't' => b'T',
                        b => b,
                    })
                    .collect(),
                qual: if cfg.qualities {
                    s.qual.clone()
                } else {
                    vec![b'?'; s.seq.len()]
                },
                header: if cfg.headers {
                    s.header.clone()
                } else {
                    Vec::new()
                },
            })
            .collect(),
        flag: if cfg.flags { r.flag } else { None },
        tags: r.tags.clone(),
    }
}

fn from_record<R: BinseqRecord>(cfg: &Cfg, r: &R) -> Rec {
    Rec {
        segs: (0..r.num_segments())
            .map(|i| Seg {
                seq: r.seg_seq(i).to_vec(),
                qual: r.seg_qual(i).to_vec(),
                // headerless files return the record index; ignore it
                header: if cfg.headers {
                    r.seg_header(i).to_vec()
                } else {
                    Vec::new()
                },
            })
            .collect(),
        flag: r.flag(),
        tags: r.tags().as_bytes().to_vec(),
    }
}

fn read_stream(cfg: &Cfg, bytes: &[u8], decode: Option<AttributeSet>) -> binseq::Result<Vec<Rec>> {
    let mut reader = Reader::new(bytes)?;
    if let Some(d) = decode {
        reader.set_decode(d);
    }
    let mut out = Vec::new();
    while let Some(r) = reader.next_record()? {
        out.push(from_record(cfg, &r));
    }
    Ok(out)
}

#[derive(Clone)]
struct Collect {
    cfg: Cfg,
    out: Arc<Mutex<Vec<(u64, Rec)>>>,
}
impl ParallelProcessor for Collect {
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> binseq::Result<()> {
        let rec = from_record(&self.cfg, &record);
        self.out.lock().unwrap().push((record.index(), rec));
        Ok(())
    }
}

fn read_mmap(cfg: &Cfg, bytes: &[u8], threads: usize) -> binseq::Result<Vec<Rec>> {
    let mut f = tempfile::NamedTempFile::new().unwrap();
    f.write_all(bytes).unwrap();
    f.flush().unwrap();
    let reader = MmapReader::new(f.path())?;
    let c = Collect {
        cfg: cfg.clone(),
        out: Arc::default(),
    };
    reader.process_parallel(c.clone(), threads)?;
    let mut v = std::mem::take(&mut *c.out.lock().unwrap());
    v.sort_by_key(|(i, _)| *i);
    for (k, (i, _)) in v.iter().enumerate() {
        assert_eq!(k as u64, *i, "mmap indices not dense");
    }
    Ok(v.into_iter().map(|(_, r)| r).collect())
}

fn read_stream_parallel(cfg: &Cfg, bytes: &[u8], threads: usize) -> binseq::Result<Vec<Rec>> {
    let reader = Reader::new(bytes)?;
    let c = Collect {
        cfg: cfg.clone(),
        out: Arc::default(),
    };
    reader.process_parallel(c.clone(), threads)?;
    let mut v = std::mem::take(&mut *c.out.lock().unwrap());
    v.sort_by_key(|(i, _)| *i);
    Ok(v.into_iter().map(|(_, r)| r).collect())
}

fn first_diff(want: &[Rec], got: &[Rec]) -> String {
    if want.len() != got.len() {
        return format!("count: want {} got {}", want.len(), got.len());
    }
    for (i, (w, g)) in want.iter().zip(got).enumerate() {
        if w != g {
            return format!("record {i}:\n want {w:?}\n got  {g:?}");
        }
    }
    String::new()
}

/// Write `recs` under `cfg`, then read back through every reader and compare.
fn roundtrip(cfg: &Cfg, recs: &[Rec], seed: u64) -> Result<(), String> {
    let mut rng = Rng(seed);
    let bytes = write_with(cfg, recs, &mut rng).map_err(|e| format!("write failed: {e}"))?;
    let want: Vec<Rec> = recs.iter().map(|r| expected(cfg, r)).collect();
    let got = read_stream(cfg, &bytes, None).map_err(|e| format!("stream read failed: {e}"))?;
    if got != want {
        return Err(format!("stream mismatch: {}", first_diff(&want, &got)));
    }
    let got = read_mmap(cfg, &bytes, 3).map_err(|e| format!("mmap read failed: {e}"))?;
    if got != want {
        return Err(format!("mmap mismatch: {}", first_diff(&want, &got)));
    }
    let got = read_stream_parallel(cfg, &bytes, 2)
        .map_err(|e| format!("stream parallel read failed: {e}"))?;
    if got != want {
        return Err(format!(
            "stream parallel mismatch: {}",
            first_diff(&want, &got)
        ));
    }
    // selective decode: each attribute alone must agree with the full decode
    for attr in [
        Attribute::Seq,
        Attribute::Quality,
        Attribute::Headers,
        Attribute::Flags,
        Attribute::Tags,
    ] {
        let got = read_stream(cfg, &bytes, Some(AttributeSet::new(&[attr])))
            .map_err(|e| format!("selective {attr} read failed: {e}"))?;
        if got.len() != want.len() {
            return Err(format!("selective {attr}: count"));
        }
        for (i, (w, g)) in want.iter().zip(&got).enumerate() {
            let ok = match attr {
                Attribute::Seq => w.segs.iter().zip(&g.segs).all(|(a, b)| a.seq == b.seq),
                Attribute::Quality => w.segs.iter().zip(&g.segs).all(|(a, b)| a.qual == b.qual),
                Attribute::Headers => w
                    .segs
                    .iter()
                    .zip(&g.segs)
                    .all(|(a, b)| a.header == b.header),
                Attribute::Flags => w.flag == g.flag,
                Attribute::Tags => w.tags == g.tags,
                _ => true,
            };
            if !ok {
                return Err(format!(
                    "selective {attr} mismatch at {i}:\n want {w:?}\n got  {g:?}"
                ));
            }
        }
    }
    Ok(())
}

// ---------------------------------------------------------------- generators

fn gen_seq(rng: &mut Rng, len: usize, shape: usize) -> Vec<u8> {
    (0..len)
        .map(|_| match shape {
            0 => *rng.pick(b"ACGT"),
            1 => *rng.pick(b"ACGTN"),
            2 => b'N',
            3 => *rng.pick(b"acgtnACGTN"),
            4 => *rng.pick(b"ACGTRYKMSWBDHVN.-"),
            5 => rng.next() as u8,
            _ => *rng.pick(b"AAAAAAAAAAAAAAAAAAAAAAAAAAN"),
        })
        .collect()
}

fn gen_qual(rng: &mut Rng, len: usize, shape: usize) -> Vec<u8> {
    match shape {
        0 => vec![b'I'; len],
        1 => vec![b'!'; len],
        2 => (0..len).map(|_| 33 + rng.below(42) as u8).collect(),
        3 => (0..len).map(|_| rng.next() as u8).collect(),
        4 => (0..len).map(|_| *rng.pick(b"F:,#")).collect(),
        5 => vec![0; len],
        _ => vec![255; len],
    }
}

fn gen_name(rng: &mut Rng, idx: usize, shape: usize) -> Vec<u8> {
    let n = idx as u64;
    match shape {
        0 => Vec::new(),
        1 => (0..=rng.below(12))
            .map(|_| *rng.pick(b"abcdefghXYZ"))
            .collect(),
        2 => format!("{}", rng.next() % 1_000_000).into_bytes(),
        3 => vec![*rng.pick(b"a:1_.")],
        4 => b"identical_name".to_vec(),
        5 => format!("A00123:8:H5:1:{}:{}:{}", 1101 + n % 4, n * 7, n * 13).into_bytes(),
        6 => (0..=rng.below(6)).map(|_| *rng.pick(b":_/.- ")).collect(),
        7 => format!(":{n}:").into_bytes(),
        8 => format!("r{n:08}").into_bytes(),
        9 => format!("x{}y", u64::MAX - rng.below(3) as u64).into_bytes(),
        10 => format!("x{}0", u64::MAX).into_bytes(), // overflows u64
        11 => (0..=rng.below(10))
            .map(|_| 128 + rng.below(128) as u8)
            .collect(),
        12 => format!("SRR{}.{} {}/1", 1000 + n % 3, n, rng.below(5)).into_bytes(),
        13 => format!("{:x}", rng.next()).into_bytes(),
        14 => (0..8).map(|_| *rng.pick(b"ACGT")).collect(),
        15 => format!(
            "read:{}:{:x}:ACGT{}",
            n,
            rng.next() % 256,
            "ACGT".repeat(rng.below(3))
        )
        .into_bytes(),
        16 => format!("0{n}").into_bytes(), // leading zero
        17 => format!("{}:{}", n, -(n as i64)).into_bytes(),
        18 => format!("a{}b{}c", rng.below(3), "0".repeat(rng.below(4))).into_bytes(),
        19 => (0..rng.below(300))
            .map(|_| 32 + rng.below(95) as u8)
            .collect(),
        _ => format!("{n}").into_bytes(),
    }
}

const TYPES: &[u8] = b"AcCsSiIfZHB";

/// Raw aux entry of type `ty` (array subtype random) with a random value.
fn raw_tag(rng: &mut Rng, key: [u8; 2], ty: u8, out: &mut Vec<u8>) {
    out.extend_from_slice(&key);
    out.push(ty);
    let int = |rng: &mut Rng| -> u64 {
        match rng.below(4) {
            0 => 0,
            1 => rng.below(100) as u64,
            2 => (-(rng.below(100) as i64)) as u64,
            _ => rng.next(),
        }
    };
    match ty {
        b'A' => out.push(if rng.chance(10) {
            rng.next() as u8
        } else {
            *rng.pick(b"ACGT!~")
        }),
        b'c' | b'C' => out.push(int(rng) as u8),
        b's' | b'S' => out.extend_from_slice(&(int(rng) as u16).to_le_bytes()),
        b'i' | b'I' => out.extend_from_slice(&(int(rng) as u32).to_le_bytes()),
        b'f' => out.extend_from_slice(&(rng.next() as u32).to_le_bytes()),
        b'Z' => {
            let s: Vec<u8> = match rng.below(5) {
                0 => Vec::new(),
                1 => (0..rng.below(20)).map(|_| *rng.pick(b"ACGT")).collect(),
                2 => format!("CB:{}-1", rng.below(1000)).into_bytes(),
                3 => (0..rng.below(40))
                    .map(|_| 1 + rng.below(255) as u8)
                    .collect(),
                _ => (0..=rng.below(8)).map(|_| *rng.pick(b"abcxyz")).collect(),
            };
            out.extend_from_slice(&s);
            out.push(0);
        }
        b'H' => {
            let s: Vec<u8> = (0..2 * rng.below(8))
                .map(|_| *rng.pick(b"0123456789ABCDEF"))
                .collect();
            out.extend_from_slice(&s);
            out.push(0);
        }
        _ => {
            let n = match rng.below(4) {
                0 => 0,
                1 => 1,
                2 => rng.below(50),
                _ => rng.below(3000),
            };
            let sub = *rng.pick(b"cCsSiIf");
            let w = match sub {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                _ => 4,
            };
            out.push(sub);
            out.extend_from_slice(&(n as u32).to_le_bytes());
            for _ in 0..n {
                let v = if rng.chance(50) {
                    rng.below(5) as u64
                } else {
                    rng.next()
                };
                out.extend_from_slice(&v.to_le_bytes()[..w]);
            }
        }
    }
}

fn key_of(i: usize) -> [u8; 2] {
    let a = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";
    let b = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";
    [a[(i / b.len()) % a.len()], b[i % b.len()]]
}

/// Raw aux bytes for one record.
fn gen_tags(rng: &mut Rng, shape: usize, idx: usize, nrec: usize) -> Vec<u8> {
    let mut out = Vec::new();
    let one = raw_tag;
    match shape {
        0 => {}
        // every type, fixed keys
        1 => {
            for (i, &ty) in TYPES.iter().enumerate() {
                one(rng, key_of(i), ty, &mut out);
            }
        }
        // random subset of keys/types
        2 => {
            let mut keys: Vec<usize> = (0..20).collect();
            for _ in 0..rng.below(6) {
                let j = rng.below(keys.len());
                let k = keys.swap_remove(j);
                {
                    let t = *rng.pick(TYPES);
                    one(rng, key_of(k), t, &mut out);
                };
            }
        }
        // hundreds of keys per record
        3 => {
            for k in 0..200 + rng.below(200) {
                {
                    let t = *rng.pick(TYPES);
                    one(rng, key_of(k), t, &mut out);
                };
            }
        }
        // thousands of distinct keys per block: one per record
        4 => {
            let t = *rng.pick(TYPES);
            one(rng, key_of(idx % 3000), t, &mut out);
        }
        // same key with different types across records
        5 => {
            let t = *rng.pick(TYPES);
            one(rng, *b"XX", t, &mut out);
        }
        // alternate tagged/untagged
        6 => {
            if idx.is_multiple_of(2) {
                one(rng, *b"CB", b'Z', &mut out);
                one(rng, *b"UB", b'Z', &mut out);
            }
        }
        // only the last record has tags
        7 => {
            if idx + 1 == nrec {
                one(rng, *b"NM", b'i', &mut out);
            }
        }
        // name-like Z strings
        8 => {
            let mut b = TagBuf::new();
            b.push_str(b"RN", format!("A00:{}:{}", idx, idx * 3).as_bytes());
            out.extend_from_slice(b.as_bytes());
        }
        // empty Z strings everywhere
        9 => {
            let mut b = TagBuf::new();
            b.push_str(b"EZ", b"");
            out.extend_from_slice(b.as_bytes());
        }
        // letters-only Z strings (the NameTok single str column case)
        10 => {
            let s: Vec<u8> = (0..=rng.below(10))
                .map(|_| *rng.pick(b"abcdefgh"))
                .collect();
            let mut b = TagBuf::new();
            b.push_str(b"LT", &s);
            out.extend_from_slice(b.as_bytes());
        }
        // huge B array
        11 => {
            let v: Vec<u8> = (0..20_000).map(|i| (i % 7) as u8).collect();
            let mut b = TagBuf::new();
            b.push_array(b"BA", &v);
            out.extend_from_slice(b.as_bytes());
        }
        // counter ints
        _ => {
            let mut b = TagBuf::new();
            b.push_int(b"CT", idx as i64);
            b.push_int(b"NG", -(idx as i64));
            out.extend_from_slice(b.as_bytes());
        }
    }
    out
}

fn gen_recs(rng: &mut Rng, n: usize, segs: usize, extra_segs: bool) -> Vec<Rec> {
    let seq_shape = rng.below(7);
    let qual_shape = rng.below(7);
    let name_shape = rng.below(21);
    let tag_shape = rng.below(13);
    let mixed = rng.chance(30);
    let max_len = *rng.pick(&[0usize, 1, 2, 31, 32, 33, 150, 1000]);
    (0..n)
        .map(|i| {
            let (ss, qs, ns, ts) = if mixed {
                (rng.below(7), rng.below(7), rng.below(21), rng.below(13))
            } else {
                (seq_shape, qual_shape, name_shape, tag_shape)
            };
            let nsegs = segs + if extra_segs { rng.below(3) } else { 0 };
            let segs = (0..nsegs)
                .map(|_| {
                    let len = if rng.chance(50) {
                        max_len
                    } else {
                        rng.below(max_len + 1)
                    };
                    Seg {
                        seq: gen_seq(rng, len, ss),
                        qual: gen_qual(rng, len, qs),
                        header: gen_name(rng, i, ns),
                    }
                })
                .collect();
            Rec {
                segs,
                flag: Some(rng.next() >> rng.below(64)),
                tags: gen_tags(rng, ts, i, n),
            }
        })
        .collect()
}

fn random_policies(rng: &mut Rng) -> Vec<(Attribute, CodecPolicy)> {
    let mut v = Vec::new();
    for a in Attribute::ALL {
        let options: Vec<CodecPolicy> = match a {
            Attribute::Quality => vec![
                CodecPolicy::Auto,
                CodecPolicy::Fixed(Codec::Stored),
                CodecPolicy::Fixed(Codec::Zstd),
                CodecPolicy::Fixed(Codec::Phrase),
                CodecPolicy::Phrase(PhraseMethod::Phrase),
                CodecPolicy::Phrase(PhraseMethod::Trie),
            ],
            Attribute::Headers => vec![
                CodecPolicy::Auto,
                CodecPolicy::Fixed(Codec::Stored),
                CodecPolicy::Fixed(Codec::Zstd),
                CodecPolicy::Fixed(Codec::NameTok),
            ],
            Attribute::Tags => vec![
                CodecPolicy::Auto,
                CodecPolicy::Fixed(Codec::Stored),
                CodecPolicy::Fixed(Codec::Zstd),
                CodecPolicy::Fixed(Codec::TagCols),
            ],
            _ => vec![
                CodecPolicy::Auto,
                CodecPolicy::Fixed(Codec::Stored),
                CodecPolicy::Fixed(Codec::Zstd),
            ],
        };
        v.push((a, *rng.pick(&options)));
    }
    v
}

fn random_cfg(rng: &mut Rng) -> Cfg {
    let segments = *rng.pick(&[1u8, 1, 2, 2, 3]);
    let mut cfg = Cfg::new(segments);
    cfg.flags = rng.chance(60);
    cfg.headers = rng.chance(70);
    cfg.qualities = rng.chance(70);
    cfg.block_size = *rng.pick(&[1usize << 10, 4 << 10, 64 << 10, 1 << 20, 8 << 20]);
    cfg.level = *rng.pick(&[0, 1, 3, -5, 19]);
    cfg.policies = random_policies(rng);
    cfg.flush_pct = *rng.pick(&[0, 0, 1, 20]);
    cfg
}

// ---------------------------------------------------------------- tests

#[test]
#[ignore = "slow in debug builds; run with --release --include-ignored"]
fn random_roundtrips() {
    let iters: u64 = std::env::var("HUNT_ITERS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(300);
    let base: u64 = std::env::var("HUNT_SEED")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(1);
    let mut failures = Vec::new();
    for seed in base..base + iters {
        let mut rng = Rng(seed);
        let cfg = random_cfg(&mut rng);
        let n = *rng.pick(&[1usize, 2, 7, 100, 1000, 3000]);
        let extra = rng.chance(20);
        let recs = gen_recs(&mut rng, n, cfg.segments as usize, extra);
        // records too big for the block are rejected at push; shrink the set then
        let mut cfg = cfg;
        loop {
            let res = std::panic::catch_unwind(|| roundtrip(&cfg, &recs, seed));
            match res {
                Ok(Ok(())) => {}
                Ok(Err(e)) if e.contains("maximum block size") && cfg.block_size < 1 << 28 => {
                    cfg.block_size *= 16;
                    continue;
                }
                Ok(Err(e)) => failures.push(format!("seed {seed}: {cfg:?}\n  {e}")),
                Err(_) => failures.push(format!("seed {seed}: PANIC {cfg:?}")),
            }
            break;
        }
    }
    for f in &failures {
        eprintln!("{}", &f[..f.len().min(3000)]);
    }
    assert!(failures.is_empty(), "{} failures", failures.len());
}

// ---------------------------------------------------------------- targeted edge cases

fn rec1(seq: &[u8], name: &[u8], tags: &[u8], segs: usize) -> Rec {
    Rec {
        segs: (0..segs)
            .map(|_| Seg {
                seq: seq.to_vec(),
                qual: vec![b'I'; seq.len()],
                header: name.to_vec(),
            })
            .collect(),
        flag: Some(7),
        tags: tags.to_vec(),
    }
}

fn check(cfg: &Cfg, recs: &[Rec]) {
    if let Err(e) = roundtrip(cfg, recs, 0) {
        panic!("{cfg:?}\n{}", &e[..e.len().min(2000)]);
    }
}

fn all_quality_policies() -> Vec<CodecPolicy> {
    vec![
        CodecPolicy::Auto,
        CodecPolicy::Fixed(Codec::Stored),
        CodecPolicy::Fixed(Codec::Zstd),
        CodecPolicy::Fixed(Codec::Phrase),
        CodecPolicy::Phrase(PhraseMethod::Phrase),
        CodecPolicy::Phrase(PhraseMethod::Trie),
    ]
}

#[test]
fn empty_sequences_every_quality_policy() {
    for p in all_quality_policies() {
        for segs in [1u8, 2, 3] {
            let mut cfg = Cfg::new(segs);
            cfg.policies = vec![(Attribute::Quality, p)];
            let recs: Vec<Rec> = (0..10)
                .map(|_| rec1(b"", b"r", b"", segs as usize))
                .collect();
            check(&cfg, &recs);
            // a first block of empty reads, then real ones
            cfg.flush_pct = 100;
            let mut recs = recs;
            recs.extend(
                (0..10).map(|i| rec1(b"ACGTN", format!("r{i}").as_bytes(), b"", segs as usize)),
            );
            check(&cfg, &recs);
        }
    }
}

#[test]
fn names_edge_cases_every_header_policy() {
    let long = vec![b'q'; 70_000];
    let long_digits: Vec<u8> = std::iter::repeat_n(b'7', 70_000).collect();
    let sets: Vec<Vec<Vec<u8>>> = vec![
        vec![b"abcdefgh".to_vec(); 1],
        (0..50)
            .map(|i| ["abc", "de", "fghij"][i % 3].to_string().into_bytes())
            .collect(),
        (0..50).map(|i| format!("{i}").into_bytes()).collect(),
        (0..50).map(|i| format!("{i:05}").into_bytes()).collect(),
        (0..50)
            .map(|i| format!("{}", i as u64 * 1_000_000_007).into_bytes())
            .collect(),
        (0..50)
            .map(|i| format!("{}{}", u64::MAX, i).into_bytes())
            .collect(),
        (0..50)
            .map(|i| format!("x{}", u64::MAX - i).into_bytes())
            .collect(),
        (0..50).map(|i| format!("{i:019}").into_bytes()).collect(),
        (0..50).map(|i| format!("{i:020}").into_bytes()).collect(),
        (0..50)
            .map(|i| {
                if i % 2 == 0 {
                    b"0".to_vec()
                } else {
                    b"00".to_vec()
                }
            })
            .collect(),
        (0..50)
            .map(|i| {
                if i % 2 == 0 {
                    b"7".to_vec()
                } else {
                    b"07".to_vec()
                }
            })
            .collect(),
        (0..50).map(|i| format!(":{i}:").into_bytes()).collect(),
        (0..50).map(|_| b":::".to_vec()).collect(),
        (0..50).map(|i| vec![b'a'; 1 + i % 5]).collect(),
        (0..50).map(|i| vec![200u8 + (i % 50) as u8; 3]).collect(),
        (0..50)
            .map(|i| format!("{:x}", i * 77_777).into_bytes())
            .collect(),
        (0..50)
            .map(|i| format!("{:08x}", i * 77_777).into_bytes())
            .collect(),
        (0..50)
            .map(|i| ["ACGT", "TTTT", "GGCA"][i % 3].as_bytes().to_vec())
            .collect(),
        (0..50)
            .map(|i| ["ACG", "TTT", "GGC"][i % 3].as_bytes().to_vec())
            .collect(),
        (0..50)
            .map(|i| ["ACGTA", "TTTTC", "GGCAG"][i % 3].as_bytes().to_vec())
            .collect(),
        (0..50)
            .map(|i| ["abc", "fff", "012"][i % 3].as_bytes().to_vec())
            .collect(),
        (0..50)
            .map(|i| format!("a.{}.b", ["0.93", "0", "12"][i % 3]).into_bytes())
            .collect(),
        (0..50)
            .map(|i| format!("f {} {}", i, i % 3).into_bytes())
            .collect(),
        (0..50).map(|i| format!("-{i}").into_bytes()).collect(),
        (0..50)
            .map(|i| if i == 0 { Vec::new() } else { b"x".to_vec() })
            .collect(),
        (0..50)
            .map(|i| if i == 49 { Vec::new() } else { b"x".to_vec() })
            .collect(),
        (0..50)
            .map(|i| {
                if i % 2 == 0 {
                    Vec::new()
                } else {
                    format!("{i}").into_bytes()
                }
            })
            .collect(),
        vec![long.clone(), long.clone()],
        vec![long.clone(), b"q".to_vec()],
        vec![long_digits.clone(), long_digits.clone()],
        (0..3)
            .map(|i| {
                let mut v = long.clone();
                v.extend(format!("{i}").bytes());
                v
            })
            .collect(),
        (0..300)
            .map(|i| {
                (0..300)
                    .map(|j| {
                        if (i + j) % 7 == 0 {
                            b':'
                        } else {
                            b'a' + ((i * j) % 26) as u8
                        }
                    })
                    .collect()
            })
            .collect(),
        (0..50)
            .map(|i| format!("a{}", ".".repeat(i % 3 + 1)).into_bytes())
            .collect(),
        (0..50)
            .map(|i| format!("{}{}", "1".repeat(i % 20 + 1), "x").into_bytes())
            .collect(),
        (0..50)
            .map(|i| format!("r/{}", ["1", "2"][i % 2]).into_bytes())
            .collect(),
        (0..50)
            .map(|i| format!("r{} {}", i / 2, ["1:N:0:ACGT", "2:N:0:ACGT"][i % 2]).into_bytes())
            .collect(),
        (0..50)
            .map(|i| format!("r{} {}", i, ["1:N:0:ACGT", "2:N:0:ACGT"][i % 2]).into_bytes())
            .collect(),
        (0..50)
            .map(|i| format!("{}", if i % 2 == 0 { i } else { i - 1 }).into_bytes())
            .collect(),
        (0..50)
            .map(|i| vec![b'a', 0, b'0' + (i % 10) as u8])
            .collect(),
        (0..50).map(|_| vec![0u8; 3]).collect(),
    ];
    let header_policies = [
        CodecPolicy::Auto,
        CodecPolicy::Fixed(Codec::Stored),
        CodecPolicy::Fixed(Codec::Zstd),
        CodecPolicy::Fixed(Codec::NameTok),
    ];
    let mut failures = Vec::new();
    for (si, names) in sets.iter().enumerate() {
        for &p in &header_policies {
            for segs in [1u8, 2] {
                let mut cfg = Cfg::new(segs);
                cfg.block_size = 8 << 20;
                cfg.policies = vec![(Attribute::Headers, p)];
                // mates: pair consecutive names so stride-2 lanes see real differences
                let recs: Vec<Rec> = names
                    .chunks(segs as usize)
                    .filter(|c| c.len() == segs as usize)
                    .map(|c| Rec {
                        segs: c
                            .iter()
                            .map(|n| Seg {
                                seq: b"ACGT".to_vec(),
                                qual: b"IIII".to_vec(),
                                header: n.clone(),
                            })
                            .collect(),
                        flag: Some(0),
                        tags: Vec::new(),
                    })
                    .collect();
                if recs.is_empty() {
                    continue;
                }
                if let Err(e) = roundtrip(&cfg, &recs, 0) {
                    failures.push(format!(
                        "set {si} policy {p:?} segs {segs}: {}",
                        &e[..e.len().min(400)]
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
#[ignore = "slow in debug builds; run with --release --include-ignored"]
fn tags_edge_cases_every_tag_policy() {
    let tag_policies = [
        CodecPolicy::Auto,
        CodecPolicy::Fixed(Codec::Stored),
        CodecPolicy::Fixed(Codec::Zstd),
        CodecPolicy::Fixed(Codec::TagCols),
    ];
    let mut failures = Vec::new();
    for shape in 0..13 {
        for &p in &tag_policies {
            for n in [1usize, 2, 50, 3000] {
                let mut rng = Rng(shape as u64 * 1000 + n as u64);
                let mut cfg = Cfg::new(1);
                cfg.block_size = 64 << 20;
                cfg.policies = vec![(Attribute::Tags, p)];
                let recs: Vec<Rec> = (0..n)
                    .map(|i| Rec {
                        segs: vec![Seg {
                            seq: b"AC".to_vec(),
                            qual: b"II".to_vec(),
                            header: b"x".to_vec(),
                        }],
                        flag: Some(0),
                        tags: gen_tags(&mut rng, shape, i, n),
                    })
                    .collect();
                if let Err(e) = roundtrip(&cfg, &recs, 0) {
                    failures.push(format!(
                        "shape {shape} policy {p:?} n {n}: {}",
                        &e[..e.len().min(400)]
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn many_segments() {
    for segs in [3u8, 8, 9, 255] {
        let mut cfg = Cfg::new(segs);
        cfg.block_size = 8 << 20;
        let recs: Vec<Rec> = (0..20)
            .map(|i| {
                rec1(
                    &b"ACGTNacgt"[..i % 9],
                    format!("r{i}").as_bytes(),
                    b"",
                    segs as usize,
                )
            })
            .collect();
        check(&cfg, &recs);
    }
}

#[test]
fn block_size_boundaries() {
    // records of a fixed configured size; block sizes around multiples of it
    let rec = rec1(&[b'A'; 40], b"name", b"", 1);
    // configured: flags 8 + seq 16 + header 4 + qual 40 + overhead 8 = 76
    for bs in [75usize, 76, 77, 151, 152, 153, 228] {
        let mut cfg = Cfg::new(1);
        cfg.block_size = bs;
        let recs = vec![rec.clone(); 7];
        let mut rng = Rng(0);
        match write_with(&cfg, &recs, &mut rng) {
            Ok(_) => check(&cfg, &recs),
            Err(e) => assert!(bs < 76, "bs {bs}: {e}"),
        }
    }
}

// ---------------------------------------------------------------- parallel FASTX

#[cfg(feature = "paraseq")]
fn fastx_bytes(
    fq: &std::path::Path,
    threads: usize,
    policy: Option<(Attribute, CodecPolicy)>,
    bs: usize,
) -> Vec<u8> {
    use binseq::{BinseqWriterBuilder, write::Format};
    let out = tempfile::NamedTempFile::new().unwrap();
    let mut b = BinseqWriterBuilder::new(Format::Cbq)
        .quality(true)
        .headers(true)
        .block_size(bs);
    if let Some((a, p)) = policy {
        b = b.codec_policy(a, p);
    }
    b.encode_fastx(std::fs::File::create(out.path()).unwrap())
        .input(fq)
        .threads(threads)
        .ordered(true)
        .run()
        .unwrap();
    std::fs::read(out.path()).unwrap()
}

#[cfg(feature = "paraseq")]
#[test]
#[ignore = "slow in debug builds; run with --release --include-ignored"]
fn fastx_parallel_is_deterministic() {
    let mut rng = Rng(42);
    let mut fq = tempfile::Builder::new()
        .suffix(".fastq")
        .tempfile()
        .unwrap();
    let mut recs = Vec::new();
    for i in 0..60_000 {
        let len = 50 + rng.below(100);
        let seq = gen_seq(&mut rng, len, 1);
        // random-byte qualities in the printable range: phrase codec may not shrink them
        let qual: Vec<u8> = if i < 30_000 {
            (0..len).map(|_| 33 + rng.below(94) as u8).collect()
        } else {
            (0..len).map(|_| *rng.pick(b"F:,#")).collect()
        };
        writeln!(
            fq,
            "@r{i}:{}\n{}\n+\n{}",
            rng.below(1000),
            String::from_utf8_lossy(&seq),
            String::from_utf8_lossy(&qual)
        )
        .unwrap();
        recs.push((seq, qual));
    }
    fq.flush().unwrap();
    let mut failures = Vec::new();
    for policy in [
        None,
        Some((Attribute::Quality, CodecPolicy::Fixed(Codec::Phrase))),
        Some((Attribute::Quality, CodecPolicy::Fixed(Codec::Zstd))),
        Some((Attribute::Headers, CodecPolicy::Fixed(Codec::NameTok))),
    ] {
        for bs in [4096usize, 1 << 16, 1 << 20] {
            let one = fastx_bytes(fq.path(), 1, policy, bs);
            for t in [2, 8] {
                let other = fastx_bytes(fq.path(), t, policy, bs);
                if other != one {
                    failures.push(format!(
                        "policy {policy:?} bs {bs} threads {t}: {} vs {} bytes",
                        other.len(),
                        one.len()
                    ));
                }
            }
            // content check
            let cfg = Cfg {
                flags: false,
                ..Cfg::new(1)
            };
            let got = read_stream(&cfg, &one, None).unwrap();
            assert_eq!(got.len(), recs.len());
            for (g, (s, q)) in got.iter().zip(&recs) {
                assert_eq!(&g.segs[0].seq, s);
                assert_eq!(&g.segs[0].qual, q);
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

// ---------------------------------------------------------------- ingest

#[test]
#[ignore = "slow in debug builds; run with --release --include-ignored"]
fn ingest_random_interleavings() {
    use binseq::{BinseqWriter, BinseqWriterBuilder, write::Format};
    let mut failures = Vec::new();
    for seed in 0..200u64 {
        let mut rng = Rng(seed);
        let mut cfg = random_cfg(&mut rng);
        cfg.block_size = *rng.pick(&[1usize << 12, 1 << 16, 1 << 20]);
        let ordered_only = rng.chance(50);
        let mut b = BinseqWriterBuilder::new(Format::Cbq)
            .segments(cfg.segments)
            .flags(cfg.flags)
            .headers(cfg.headers)
            .quality(cfg.qualities)
            .block_size(cfg.block_size)
            .compression_level(cfg.level);
        for &(a, p) in &cfg.policies {
            b = b.codec_policy(a, p);
        }
        let n = 1 + rng.below(2000);
        let recs = gen_recs(&mut rng, n, cfg.segments as usize, false);
        if recs.iter().any(|r| {
            let (segs, flag) = record_of(r);
            SequencingRecord::from_segments(&segs, flag)
                .tags(&r.tags)
                .configured_size_cbq(cfg.segments as usize, cfg.flags, cfg.headers, cfg.qualities)
                + 8
                > cfg.block_size
        }) {
            continue;
        }
        let res = std::panic::catch_unwind(|| -> Result<(), String> {
            let mut rng = Rng(seed ^ 0xdead);
            let mut main = b.clone().build(Vec::new()).map_err(|e| e.to_string())?;
            let mut workers: Vec<BinseqWriter<Vec<u8>>> = (0..3)
                .map(|_| main.new_headless_buffer().unwrap())
                .collect();
            let mut pending: Vec<Vec<usize>> = vec![Vec::new(); 3];
            let mut order: Vec<usize> = Vec::new();
            for (i, r) in recs.iter().enumerate() {
                let (segs, flag) = record_of(r);
                let rec = SequencingRecord::from_segments(&segs, flag).tags(&r.tags);
                let who = rng.below(4);
                if who == 3 {
                    main.push(rec).map_err(|e| e.to_string())?;
                    order.push(i);
                } else {
                    workers[who].push(rec).map_err(|e| e.to_string())?;
                    pending[who].push(i);
                }
                if rng.chance(5) {
                    let w = rng.below(3);
                    if ordered_only || rng.chance(50) {
                        main.ingest(&mut workers[w]).map_err(|e| e.to_string())?;
                        order.append(&mut pending[w]);
                    } else {
                        main.ingest_completed(&mut workers[w])
                            .map_err(|e| e.to_string())?;
                    }
                }
            }
            for w in 0..3 {
                main.ingest(&mut workers[w]).map_err(|e| e.to_string())?;
                order.append(&mut pending[w]);
            }
            main.finish().map_err(|e| e.to_string())?;
            let BinseqWriter::Cbq(main) = main else {
                unreachable!()
            };
            let bytes = main.inner_data().to_vec();
            let got = read_stream(&cfg, &bytes, None).map_err(|e| format!("read: {e}"))?;
            let got_m = read_mmap(&cfg, &bytes, 2).map_err(|e| format!("mmap: {e}"))?;
            if got != got_m {
                return Err("stream vs mmap differ".into());
            }
            let want: Vec<Rec> = order.iter().map(|&i| expected(&cfg, &recs[i])).collect();
            if ordered_only {
                if got != want {
                    return Err(format!("order mismatch: {}", first_diff(&want, &got)));
                }
            } else {
                let key = |r: &Rec| format!("{r:?}");
                let mut a: Vec<String> = want.iter().map(key).collect();
                let mut g: Vec<String> = got.iter().map(key).collect();
                a.sort();
                g.sort();
                if a != g {
                    return Err(format!(
                        "multiset mismatch: want {} got {}",
                        a.len(),
                        g.len()
                    ));
                }
            }
            Ok(())
        });
        match res {
            Ok(Ok(())) => {}
            Ok(Err(e)) => failures.push(format!(
                "seed {seed} ordered={ordered_only}: {}",
                &e[..e.len().min(500)]
            )),
            Err(_) => failures.push(format!("seed {seed}: PANIC")),
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A file with zero records (e.g. every read filtered upstream) is written and its index
/// reads back, but `ParallelReader::process_parallel` on it fails with `OutOfRange`.
#[test]
fn bug_empty_file_process_parallel() {
    let header = FileHeaderBuilder::new().build();
    let mut w = ColumnarBlockWriter::new(Vec::new(), header).unwrap();
    w.finish().unwrap();
    let mut f = tempfile::NamedTempFile::new().unwrap();
    f.write_all(w.inner_data()).unwrap();
    let c = Collect {
        cfg: Cfg::new(1),
        out: Arc::default(),
    };

    // the stream reader's process_parallel is fine
    Reader::new(w.inner_data())
        .unwrap()
        .process_parallel(c.clone(), 2)
        .unwrap();

    let mmap = MmapReader::new(f.path()).unwrap();
    assert_eq!(mmap.num_records(), 0);
    let r1 = mmap.clone().process_parallel(c.clone(), 2);
    let r2 = binseq::BinseqReader::new(f.path())
        .unwrap()
        .process_parallel(c.clone(), 2);
    let r3 = Reader::new(w.inner_data())
        .unwrap()
        .process_parallel_range(c.clone(), 2, 0..0);
    assert!(
        r1.is_ok() && r2.is_ok() && r3.is_ok(),
        "MmapReader: {r1:?}\nBinseqReader: {r2:?}\nReader range 0..0: {r3:?}"
    );
}

#[test]
#[ignore = "slow in debug builds; run with --release --include-ignored"]
fn big_blocks_phrase_and_nametok() {
    let mut rng = Rng(9);
    for qp in [
        CodecPolicy::Phrase(PhraseMethod::Phrase),
        CodecPolicy::Phrase(PhraseMethod::Trie),
        CodecPolicy::Auto,
    ] {
        let mut cfg = Cfg::new(2);
        cfg.block_size = 256 << 20;
        cfg.policies = vec![(Attribute::Quality, qp)];
        let recs: Vec<Rec> = (0..150_000)
            .map(|i| Rec {
                segs: (0..2)
                    .map(|m| {
                        let len = 150;
                        Seg {
                            seq: gen_seq(&mut rng, len, 1),
                            qual: gen_qual(&mut rng, len, if i % 2 == 0 { 2 } else { 4 }),
                            header: format!(
                                "A00:{}:{}:{} {}:N:0",
                                i / 1000,
                                i % 1000,
                                rng.below(1 << 20),
                                m + 1
                            )
                            .into_bytes(),
                        }
                    })
                    .collect(),
                flag: Some(i as u64),
                tags: Vec::new(),
            })
            .collect();
        check(&cfg, &recs);
    }
}

#[test]
fn max_columns_paired_names() {
    for ntok in [254usize, 255, 256, 257, 258] {
        let mut cfg = Cfg::new(2);
        cfg.block_size = 8 << 20;
        cfg.policies = vec![(Attribute::Headers, CodecPolicy::Fixed(Codec::NameTok))];
        let recs: Vec<Rec> = (0..40)
            .map(|r| Rec {
                segs: (0..2)
                    .map(|m| {
                        let mut name = Vec::new();
                        for j in 0..ntok {
                            if j % 2 == 0 {
                                name.push(b'a' + ((r + m + j) % 26) as u8);
                            } else {
                                name.extend(format!("{}", r * 7 + m + j).bytes());
                            }
                        }
                        Seg {
                            seq: b"A".to_vec(),
                            qual: b"I".to_vec(),
                            header: name,
                        }
                    })
                    .collect(),
                flag: Some(0),
                tags: Vec::new(),
            })
            .collect();
        check(&cfg, &recs);
    }
}

// ---------------------------------------------------------------- corruption

fn try_all_readers(cfg: &Cfg, bytes: &[u8]) {
    let _ = read_stream(cfg, bytes, None);
    let _ = read_stream(cfg, bytes, Some(AttributeSet::new(&[Attribute::Headers])));
    let _ = read_stream_parallel(cfg, bytes, 2);
    if let Ok(mut r) = Reader::new(bytes) {
        r.allow_truncated(true);
        while let Ok(Some(_)) = r.next_block() {}
    }
    let _ = read_mmap(cfg, bytes, 2);
}

#[test]
#[ignore = "slow in debug builds; run with --release --include-ignored"]
fn corrupt_files_never_panic() {
    let mut panics = Vec::new();
    for seed in 0..12u64 {
        let mut rng = Rng(seed + 77);
        let mut cfg = random_cfg(&mut rng);
        cfg.block_size = 1 << 14;
        cfg.flush_pct = 0;
        let recs = gen_recs(&mut rng, 200, cfg.segments as usize, false);
        let Ok(bytes) = write_with(&cfg, &recs, &mut Rng(0)) else {
            continue;
        };
        let step = (bytes.len() / 300).max(1);
        for cut in (0..bytes.len()).step_by(step) {
            let b = &bytes[..cut];
            if std::panic::catch_unwind(|| try_all_readers(&cfg, b)).is_err() {
                panics.push(format!("seed {seed} truncated at {cut}/{}", bytes.len()));
            }
        }
        for i in (0..bytes.len()).step_by(step) {
            for x in [0x01u8, 0x80, 0xff] {
                let mut b = bytes.clone();
                b[i] ^= x;
                if std::panic::catch_unwind(|| try_all_readers(&cfg, &b)).is_err() {
                    panics.push(format!("seed {seed} flip {x:#x} at {i}/{}", bytes.len()));
                }
            }
        }
    }
    assert!(panics.is_empty(), "{}", panics.join("\n"));
}

/// After `settle_codec_policies`, every writer made from the settled one should code alike.
/// Under `Fixed(Phrase)` with a sample the phrase codec cannot shrink, the policy is left
/// unsettled and each per-thread writer picks its own phrase method on its first block.
#[test]
fn bug_settle_fixed_phrase_incompressible_sample() {
    let header = FileHeaderBuilder::new()
        .qualities(true)
        .headers(false)
        .flags(false)
        .block_size(1 << 16)
        .build();
    let mut main = ColumnarBlockWriter::new(Vec::new(), header).unwrap();
    main.set_codec_policy(Attribute::Quality, CodecPolicy::Fixed(Codec::Phrase))
        .unwrap();
    let mut rng = Rng(5);
    let seq = vec![b'A'; 100];
    loop {
        let q: Vec<u8> = (0..100).map(|_| rng.next() as u8).collect();
        let segs = [SequencingSegment::new(&seq).qual(&q)];
        if !main
            .push_sample(SequencingRecord::from_segments(&segs, None))
            .unwrap()
        {
            break;
        }
    }
    main.settle_codec_policies().unwrap();
    eprintln!(
        "policy after settle: {:?}",
        main.codec_policy(Attribute::Quality)
    );
    // two worker writers whose first blocks differ, then an identical block
    let mut outs = Vec::new();
    for first in [
        b"FFFFFFFFFF:FFFFFFFF,FFF".as_slice(),
        b"ABCDEFGHIJ".as_slice(),
    ] {
        let mut w = ColumnarBlockWriter::new_headless(Vec::new(), header).unwrap();
        w.set_codec_policy(Attribute::Quality, main.codec_policy(Attribute::Quality))
            .unwrap();
        let mut rng = Rng(1);
        for _ in 0..400 {
            let q: Vec<u8> = (0..100)
                .map(|i| first[(i + rng.below(3)) % first.len()])
                .collect();
            let segs = [SequencingSegment::new(&seq).qual(&q)];
            w.push(SequencingRecord::from_segments(&segs, None))
                .unwrap();
        }
        w.flush().unwrap();
        let start = w.inner_data().len();
        let mut rng = Rng(2);
        for _ in 0..400 {
            let q: Vec<u8> = (0..100).map(|_| *rng.pick(b"FFFFFFF:,")).collect();
            let segs = [SequencingSegment::new(&seq).qual(&q)];
            w.push(SequencingRecord::from_segments(&segs, None))
                .unwrap();
        }
        w.flush().unwrap();
        outs.push(w.inner_data()[start..].to_vec());
    }
    // the quality column's codec and its first stored byte (phrase method: 1 phrase, 2 trie)
    let qual = |b: &[u8]| {
        let n = b[4] as usize;
        let mut off = 40 + n * 32;
        for c in 0..n {
            let e = &b[40 + c * 32..72 + c * 32];
            let z = u64::from_le_bytes(e[8..16].try_into().unwrap()) as usize;
            if e[0] == Attribute::Quality as u8 {
                return (e[1], b[off]);
            }
            off += z;
        }
        unreachable!()
    };
    eprintln!(
        "quality (codec, method byte): {:?} vs {:?}",
        qual(&outs[0]),
        qual(&outs[1])
    );
    assert_eq!(
        outs[0], outs[1],
        "identical blocks coded differently by two settled writers"
    );
}

// ---------------------------------------------------------------- name grammar fuzz

#[derive(Clone)]
enum Field {
    Const(Vec<u8>),
    Num {
        width: usize,
        lead: bool,
        max: u64,
        sorted: bool,
    },
    Hex {
        width: usize,
        upper: bool,
    },
    Acgt(usize),
    Letters(usize, usize),
    Choice(Vec<Vec<u8>>),
    Delim(u8),
    Bytes(usize),
}

fn gen_field(rng: &mut Rng) -> Field {
    match rng.below(9) {
        0 => Field::Const(
            (0..=rng.below(4))
                .map(|_| *rng.pick(b"abXY09:_./- \x80\xff"))
                .collect(),
        ),
        1 => Field::Num {
            width: rng.below(21),
            lead: rng.chance(30),
            max: *rng.pick(&[1u64, 9, 10, 255, 1 << 20, u64::MAX / 3, u64::MAX]),
            sorted: rng.chance(50),
        },
        2 => Field::Hex {
            width: 1 + rng.below(12),
            upper: rng.chance(30),
        },
        3 => Field::Acgt(1 + rng.below(20)),
        4 => {
            let a = rng.below(4);
            Field::Letters(a, a + rng.below(4))
        }
        5 => Field::Choice(
            (0..=rng.below(4))
                .map(|_| (0..rng.below(4)).map(|_| *rng.pick(b"ab1:.")).collect())
                .collect(),
        ),
        6 => Field::Delim(*rng.pick(b":_./- |#")),
        7 => Field::Bytes(rng.below(5)),
        _ => Field::Num {
            width: 0,
            lead: false,
            max: 100,
            sorted: true,
        },
    }
}

fn render(rng: &mut Rng, f: &Field, row: usize, out: &mut Vec<u8>) {
    match f {
        Field::Const(c) => out.extend_from_slice(c),
        Field::Num {
            width,
            lead,
            max,
            sorted,
        } => {
            let v = if *sorted {
                (row as u64).min(*max)
            } else {
                rng.next() % max.saturating_add(1).max(1)
            };
            let v = if *max == u64::MAX && rng.chance(20) {
                u64::MAX - rng.below(5) as u64
            } else {
                v
            };
            if *lead {
                out.extend(format!("{v:0w$}", w = *width).bytes());
            } else {
                out.extend(format!("{v}").bytes());
            }
        }
        Field::Hex { width, upper } => {
            let v = rng.next();
            let s = if *upper {
                format!("{v:016X}")
            } else {
                format!("{v:016x}")
            };
            out.extend_from_slice(&s.as_bytes()[16 - (*width).min(16)..]);
        }
        Field::Acgt(w) => out.extend((0..*w).map(|_| *rng.pick(b"ACGT"))),
        Field::Letters(a, b) => {
            let n = a + rng.below(b - a + 1);
            out.extend((0..n).map(|_| *rng.pick(b"abcdefgh")));
        }
        Field::Choice(cs) => out.extend_from_slice(rng.pick(cs)),
        Field::Delim(d) => out.push(*d),
        Field::Bytes(n) => out.extend((0..*n).map(|_| 1 + rng.below(255) as u8)),
    }
}

#[test]
#[ignore = "slow in debug builds; run with --release --include-ignored"]
fn name_grammar_roundtrips() {
    let iters: u64 = std::env::var("HUNT_ITERS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(3000);
    let mut failures = Vec::new();
    for seed in 0..iters {
        let mut rng = Rng(seed * 31 + 7);
        let fields: Vec<Field> = (0..=rng.below(8)).map(|_| gen_field(&mut rng)).collect();
        let segs = *rng.pick(&[1u8, 2]);
        let mate_mode = rng.below(3);
        let n = *rng.pick(&[1usize, 2, 3, 17, 300]);
        let recs: Vec<Rec> = (0..n)
            .map(|row| {
                let mut base = Vec::new();
                for f in &fields {
                    render(&mut rng, f, row, &mut base);
                }
                Rec {
                    segs: (0..segs as usize)
                        .map(|m| {
                            let header = match mate_mode {
                                0 => base.clone(),
                                1 => {
                                    let mut h = base.clone();
                                    h.extend(format!(" {}:N", m + 1).bytes());
                                    h
                                }
                                _ => {
                                    let mut h = Vec::new();
                                    for f in &fields {
                                        render(&mut rng, f, row, &mut h);
                                    }
                                    h
                                }
                            };
                            Seg {
                                seq: Vec::new(),
                                qual: Vec::new(),
                                header,
                            }
                        })
                        .collect(),
                    flag: None,
                    tags: Vec::new(),
                }
            })
            .collect();
        let mut cfg = Cfg::new(segs);
        cfg.flags = false;
        cfg.qualities = false;
        cfg.block_size = 1 << 24;
        cfg.policies = vec![(
            Attribute::Headers,
            *rng.pick(&[CodecPolicy::Auto, CodecPolicy::Fixed(Codec::NameTok)]),
        )];
        // also route the same strings through a Z tag (TagCols NameTok stream)
        let mut cfg_tags = cfg.clone();
        cfg_tags.headers = false;
        let tag_recs: Vec<Rec> = recs
            .iter()
            .map(|r| {
                let mut t = b"RNZ".to_vec();
                t.extend(r.segs[0].header.iter().copied().filter(|&b| b != 0));
                t.push(0);
                Rec {
                    tags: t,
                    ..r.clone()
                }
            })
            .collect();
        for (c, rs) in [(&cfg, &recs), (&cfg_tags, &tag_recs)] {
            let res = std::panic::catch_unwind(|| roundtrip(c, rs, 0));
            match res {
                Ok(Ok(())) => {}
                Ok(Err(e)) => failures.push(format!(
                    "seed {seed} headers={}: {}",
                    c.headers,
                    &e[..e.len().min(600)]
                )),
                Err(_) => failures.push(format!("seed {seed}: PANIC")),
            }
        }
    }
    for f in failures.iter().take(10) {
        eprintln!("{f}");
    }
    assert!(failures.is_empty(), "{} failures", failures.len());
}

/// A caller that keeps reading after `next_record` returned an error (e.g. to skip a bad
/// block) must get an error or a well-formed record, never a panic.
#[test]
fn bug_next_record_after_error() {
    let mut cfg = Cfg::new(1);
    cfg.block_size = 4096;
    let mut rng = Rng(3);
    let recs: Vec<Rec> = (0..60)
        .map(|i| Rec {
            segs: vec![Seg {
                seq: gen_seq(&mut rng, 100, 0),
                qual: gen_qual(&mut rng, 100, 3),
                header: format!("r{i}").into_bytes(),
            }],
            flag: Some(1),
            tags: Vec::new(),
        })
        .collect();
    // block 0 holds 5 records, block 1 a full block
    let mut w = ColumnarBlockWriter::new(Vec::new(), cfg.header()).unwrap();
    for (i, r) in recs.iter().enumerate() {
        let (segs, flag) = record_of(r);
        w.push(SequencingRecord::from_segments(&segs, flag))
            .unwrap();
        if i == 4 {
            w.flush().unwrap();
        }
    }
    w.finish().unwrap();
    let bytes = w.inner_data().to_vec();
    // locate the second block and corrupt the last byte of its column data (the quality
    // column comes after seq/flags/headers), so seqs decode but the block fails
    let f = {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        f.write_all(&bytes).unwrap();
        f
    };
    let m = MmapReader::new(f.path()).unwrap();
    assert!(m.num_blocks() >= 3, "{}", m.num_blocks());
    let r1 = m.index().iter_blocks().nth(2).unwrap().offset() as usize;
    let mut bad = bytes.clone();
    bad[r1 - 20] ^= 0xff; // inside block 1's last column
    let mut reader = Reader::new(&bad[..]).unwrap();
    let mut seen = 0;
    let mut errors = 0;
    for _ in 0..200 {
        match reader.next_record() {
            Ok(Some(r)) => {
                let _ = from_record(&cfg, &r);
                seen += 1;
            }
            Ok(None) => break,
            Err(_) => errors += 1,
        }
    }
    eprintln!("seen {seen} errors {errors}");
}

#[test]
#[ignore = "slow in debug builds; run with --release --include-ignored"]
fn midstream_policy_and_level_changes() {
    let mut failures = Vec::new();
    for seed in 0..150u64 {
        let mut rng = Rng(seed + 5000);
        let mut cfg = random_cfg(&mut rng);
        cfg.block_size = 1 << 20;
        let recs = gen_recs(&mut rng, 600, cfg.segments as usize, false);
        let res = std::panic::catch_unwind(|| -> Result<(), String> {
            let mut rng = Rng(seed);
            let mut w =
                ColumnarBlockWriter::new(Vec::new(), cfg.header()).map_err(|e| e.to_string())?;
            for r in &recs {
                let (segs, flag) = record_of(r);
                w.push(SequencingRecord::from_segments(&segs, flag).tags(&r.tags))
                    .map_err(|e| e.to_string())?;
                if rng.chance(3) {
                    w.flush().map_err(|e| e.to_string())?;
                    for (a, p) in random_policies(&mut rng) {
                        if rng.chance(50) {
                            w.set_codec_policy(a, p).map_err(|e| e.to_string())?;
                        }
                    }
                    let lvl = *rng.pick(&[i32::MIN, -131_072, -1, 0, 22, 23, i32::MAX]);
                    w.set_compression_level(lvl)
                        .map_err(|e| format!("level {lvl}: {e}"))?;
                }
            }
            w.finish().map_err(|e| e.to_string())?;
            let bytes = w.inner_data().to_vec();
            let want: Vec<Rec> = recs.iter().map(|r| expected(&cfg, r)).collect();
            let got = read_stream(&cfg, &bytes, None).map_err(|e| format!("read: {e}"))?;
            if got != want {
                return Err(first_diff(&want, &got));
            }
            Ok(())
        });
        match res {
            Ok(Ok(())) => {}
            Ok(Err(e)) => failures.push(format!("seed {seed}: {}", &e[..e.len().min(300)])),
            Err(_) => failures.push(format!("seed {seed}: PANIC")),
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

// ---------------------------------------------------------------- crafted NameTok payload

fn vm_hwm_kib() -> u64 {
    let s = std::fs::read_to_string("/proc/self/status").unwrap();
    s.lines()
        .find(|l| l.starts_with("VmHWM:"))
        .and_then(|l| l.split_whitespace().nth(1))
        .and_then(|v| v.parse().ok())
        .unwrap()
}

fn varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push(v as u8 | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

/// Replaces the `attr` column of the first block of `file` (a single-block file) with
/// `codec` and `payload`, resealing the column and header checksums.
fn forge_column(
    file: &[u8],
    data_start: usize,
    attr: u8,
    codec: u8,
    payload: &[u8],
    raw_len: u64,
) -> Vec<u8> {
    use xxhash_rust::xxh3::xxh3_64;
    const PREFIX: usize = 40;
    const COL: usize = 32;
    let n_cols = file[data_start + 4] as usize;
    let hdr_end = data_start + PREFIX + n_cols * COL;
    let mut header = file[data_start..hdr_end].to_vec();
    let mut data_off = hdr_end;
    let mut cols = Vec::new();
    for c in 0..n_cols {
        let e = &header[PREFIX + c * COL..PREFIX + (c + 1) * COL];
        let z = u64::from_le_bytes(e[8..16].try_into().unwrap()) as usize;
        cols.push((e[0], file[data_off..data_off + z].to_vec()));
        data_off += z;
    }
    let rest = &file[data_off..];
    let mut body = Vec::new();
    for (c, (a, bytes)) in cols.iter().enumerate() {
        let e = &mut header[PREFIX + c * COL..PREFIX + (c + 1) * COL];
        if *a == attr {
            e[1] = codec;
            e[2..6].copy_from_slice(&0i32.to_le_bytes());
            e[8..16].copy_from_slice(&(payload.len() as u64).to_le_bytes());
            e[16..24].copy_from_slice(&raw_len.to_le_bytes());
            e[24..32].copy_from_slice(&xxh3_64(payload).to_le_bytes());
            body.extend_from_slice(payload);
        } else {
            body.extend_from_slice(bytes);
        }
    }
    header[32..40].fill(0);
    let sum = xxh3_64(&header);
    header[32..40].copy_from_slice(&sum.to_le_bytes());
    let mut out = file[..data_start].to_vec();
    out.extend_from_slice(&header);
    out.extend_from_slice(&body);
    out.extend_from_slice(rest);
    out
}

/// A ~3 KB `NameTok` payload of 512 constant numeric columns makes the decoder allocate
/// 512 columns x (8 + 1) bytes x records, far beyond the block's size, before the row
/// assembly notices the output exceeds the bound.
#[test]
#[ignore = "peak RSS is per process: run alone with --exact --include-ignored"]
fn bug_crafted_name_tok_amplifies_memory() {
    let n = 100_000usize;
    let header = FileHeaderBuilder::new()
        .headers(true)
        .qualities(false)
        .flags(false)
        .block_size(1 << 20)
        .build();
    let mut w = ColumnarBlockWriter::new(Vec::new(), header).unwrap();
    for _ in 0..n {
        let segs = [SequencingSegment::new(b"").header(b"x")];
        w.push(SequencingRecord::from_segments(&segs, None))
            .unwrap();
    }
    w.finish().unwrap();
    let file = w.inner_data().to_vec();
    let data_start = 64;
    assert_eq!(&file[data_start..data_start + 3], b"BLK");

    // stride 1, 512 columns, each K_NUM (kind 2, lane 0) bit-packed with 0 bits
    let mut payload = vec![1u8];
    varint(&mut payload, 512);
    for _ in 0..512 {
        payload.push(2);
        let body = [
            0u8, /* width */
            0,   /* M_BITPACK */
            0,   /* lo */
            0,   /* bits */
        ];
        varint(&mut payload, body.len() as u64);
        payload.extend_from_slice(&body);
    }
    let raw_len = (n * 8 + n) as u64; // n names of one byte, as written
    let forged = forge_column(&file, data_start, 4, 3, &payload, raw_len);
    eprintln!(
        "payload {} bytes, file {} bytes",
        payload.len(),
        forged.len()
    );

    let before = vm_hwm_kib();
    let mut reader = Reader::new(&forged[..]).unwrap();
    let err = reader.next_block().map(|_| ()).unwrap_err();
    let after = vm_hwm_kib();
    eprintln!(
        "decode error: {err}; peak RSS grew by {} MiB",
        (after - before) / 1024
    );
    assert!(
        after - before < 64 * 1024,
        "decoding one 1 MiB block of a {} byte file grew peak RSS by {} MiB",
        forged.len(),
        (after - before) / 1024
    );
}
