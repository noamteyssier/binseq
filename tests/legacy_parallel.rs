//! BQ and VBQ read back through `BinseqReader::process_parallel` exactly what was written.
#![allow(deprecated)] // writing BQ and VBQ is deprecated, reading them is not

use std::sync::{Arc, Mutex};

use binseq::write::Format;
use binseq::{
    BinseqReader, BinseqRecord, BinseqWriterBuilder, ParallelProcessor, ParallelReader, Result,
    SequencingRecord, SequencingSegment,
};

/// (seq, qual, header) per segment
type Seg = (Vec<u8>, Vec<u8>, Vec<u8>);
type Record = (u64, Option<u64>, Vec<Seg>);

#[derive(Clone, Default)]
struct Collect(Arc<Mutex<Vec<Record>>>);
impl ParallelProcessor for Collect {
    fn process_record<R: BinseqRecord>(&mut self, r: R) -> Result<()> {
        let segs = (0..r.num_segments())
            .map(|i| {
                let s = r.seg_seq(i).to_vec();
                let q = r.seg_qual(i).to_vec();
                let h = r.seg_header(i).to_vec();
                (s, q, h)
            })
            .collect();
        self.0.lock().unwrap().push((r.index(), r.flag(), segs));
        Ok(())
    }
}

fn flag(i: usize) -> u64 {
    3 * i as u64
}

fn seq(i: usize, len: usize) -> Vec<u8> {
    (0..len).map(|j| b"ACGT"[(i * 7 + j * 3) % 4]).collect()
}

/// Writes `n` records of `segments` segments (record `i` flagged `3 * i`), returns what
/// was written.
///
/// With `ingest`, records go through headless writers in uneven batches, each ingested
/// into the file's writer: their partial blocks must merge without losing a record.
fn write(
    path: &std::path::Path,
    builder: BinseqWriterBuilder,
    n: usize,
    segments: usize,
    fixed: bool,
    ingest: bool,
) -> Vec<Vec<Seg>> {
    let mut w = builder.build(std::fs::File::create(path).unwrap()).unwrap();
    let expected: Vec<Vec<Seg>> = (0..n)
        .map(|i| {
            (0..segments)
                .map(|s| {
                    let len = if fixed {
                        50 - s * 10
                    } else {
                        20 + (i * 13 + s) % 80
                    };
                    let q = vec![b'!' + (i % 40) as u8; len];
                    (seq(i, len), q, format!("r{i}/{}", s + 1).into_bytes())
                })
                .collect()
        })
        .collect();
    let mut local = w.new_headless_buffer().unwrap();
    let mut batches = [37, 5, 120, 61, 1].into_iter().cycle();
    let mut left = batches.next().unwrap();
    for (i, rec) in expected.iter().enumerate() {
        let segs: Vec<_> = rec
            .iter()
            .map(|(s, q, h)| SequencingSegment::new(s).qual(q).header(h))
            .collect();
        let rec = SequencingRecord::from_segments(&segs, Some(flag(i)));
        if ingest { local.push(rec) } else { w.push(rec) }.unwrap();
        left -= 1;
        if ingest && left == 0 {
            w.ingest(&mut local).unwrap();
            left = batches.next().unwrap();
        }
    }
    w.ingest(&mut local).unwrap();
    w.finish().unwrap();
    expected
}

/// Records of `path` read in parallel: the reader, their segments and their flags.
fn read(path: &std::path::Path, threads: usize) -> (BinseqReader, Vec<Vec<Seg>>, Vec<Option<u64>>) {
    let open = || {
        let mut r = BinseqReader::new(path).unwrap();
        r.set_default_quality_score(b'#');
        r
    };
    let out = Collect::default();
    open().process_parallel(out.clone(), threads).unwrap();
    let reader = open();
    let mut got = std::mem::take(&mut *out.0.lock().unwrap());
    got.sort_by_key(|(i, ..)| *i);
    assert!(
        got.iter()
            .enumerate()
            .all(|(i, (idx, ..))| *idx == i as u64)
    );
    let flags = got.iter().map(|(_, f, _)| *f).collect();
    (reader, got.into_iter().map(|(.., s)| s).collect(), flags)
}

#[test]
fn vbq_parallel_matches_written() {
    let dir = tempfile::tempdir().unwrap();
    for segments in [1, 2] {
        for (quality, headers) in [(true, true), (false, false)] {
            let path = dir.path().join("x.vbq");
            let builder = BinseqWriterBuilder::new(Format::Vbq)
                .segments(segments as u8)
                .quality(quality)
                .headers(headers)
                .block_size(4096); // many blocks
            let expected = write(&path, builder, 500, segments, false, false);
            let (reader, got, _) = read(&path, 3);
            assert_eq!(reader.num_segments(), segments);
            assert_eq!(reader.num_records().unwrap(), Some(500));
            assert!(reader.metadata().is_none());
            assert_eq!(got.len(), expected.len());
            for (i, (g, e)) in got.iter().zip(&expected).enumerate() {
                for ((gs, gq, gh), (es, eq, eh)) in g.iter().zip(e) {
                    assert_eq!(gs, es, "record {i}");
                    if quality {
                        assert_eq!(gq, eq, "record {i}");
                    } else {
                        assert_eq!(*gq, vec![b'#'; es.len()], "record {i}");
                    }
                    if headers {
                        assert_eq!(gh, eh, "record {i}");
                    } else {
                        assert_eq!(gh, i.to_string().as_bytes());
                    }
                }
            }
        }
    }
}

#[test]
fn bq_parallel_matches_written() {
    let dir = tempfile::tempdir().unwrap();
    for segments in [1, 2] {
        for flags in [false, true] {
            for bitsize in [binseq::BitSize::Two, binseq::BitSize::Four] {
                let path = dir.path().join("x.bq");
                let builder = BinseqWriterBuilder::new(Format::Bq)
                    .segments(segments as u8)
                    .slen(50)
                    .xlen(if segments == 2 { 40 } else { 0 })
                    .flags(flags)
                    .bitsize(bitsize);
                let expected = write(&path, builder, 300, segments, true, false);
                let (reader, got, got_flags) = read(&path, 3);
                assert_eq!(reader.num_segments(), segments);
                assert_eq!(reader.num_records().unwrap(), Some(300));
                for (i, (g, e)) in got.iter().zip(&expected).enumerate() {
                    let what =
                        format!("{segments} segments, flags {flags}, {bitsize:?}: record {i}");
                    assert_eq!(got_flags[i], flags.then(|| flag(i)), "{what}");
                    assert_eq!(g.len(), segments, "{what}");
                    for ((gs, gq, gh), (es, _, _)) in g.iter().zip(e) {
                        assert_eq!(gs, es, "{what}");
                        assert_eq!(*gq, vec![b'#'; es.len()], "{what}");
                        assert_eq!(gh, i.to_string().as_bytes(), "{what}");
                    }
                }
            }
        }
    }
}

#[test]
fn vbq_ingested_batches_match_written() {
    let dir = tempfile::tempdir().unwrap();
    for compression in [false, true] {
        let path = dir.path().join("x.vbq");
        let builder = BinseqWriterBuilder::new(Format::Vbq)
            .segments(2)
            .quality(true)
            .headers(true)
            .compression(compression)
            .block_size(4096);
        let expected = write(&path, builder, 2000, 2, false, true);
        let (_, got, _) = read(&path, 4);
        assert_eq!(got.len(), expected.len(), "compression {compression}");
        for (i, (g, e)) in got.iter().zip(&expected).enumerate() {
            assert!(g == e, "compression {compression}: record {i} differs");
        }
    }
}

/// Reads every record of `path` both ways, ignoring errors.
fn read_all(path: &std::path::Path) {
    if let Ok(mut r) = binseq::vbq::MmapReader::new(path) {
        let mut block = r.new_block();
        while let Ok(true) = r.read_block_into(&mut block) {
            for rec in block.iter() {
                for i in 0..rec.num_segments() {
                    let _ = (rec.seg_seq(i), rec.seg_qual(i), rec.seg_header(i));
                }
            }
        }
    }
    if let Ok(r) = BinseqReader::new(path) {
        let _ = r.process_parallel(Collect::default(), 2);
    }
}

/// Truncated and corrupted BQ and VBQ files are errors, never panics.
#[test]
fn corrupt_legacy_files_never_panic() {
    let dir = tempfile::tempdir().unwrap();
    let (path, corrupt) = (dir.path().join("x"), dir.path().join("c"));
    let builders = [
        BinseqWriterBuilder::new(Format::Bq)
            .segments(2)
            .slen(50)
            .xlen(40)
            .flags(true),
        BinseqWriterBuilder::new(Format::Vbq)
            .segments(2)
            .flags(true)
            .compression(false),
        BinseqWriterBuilder::new(Format::Vbq)
            .segments(2)
            .flags(true)
            .compression(true),
    ];
    let mut panics = Vec::new();
    for builder in builders {
        let builder = builder.quality(true).headers(true).block_size(4096);
        write(&path, builder, 200, 2, true, false);
        let bytes = std::fs::read(&path).unwrap();
        let mut check = |b: &[u8], what: String| {
            std::fs::write(&corrupt, b).unwrap();
            if std::panic::catch_unwind(|| read_all(&corrupt)).is_err() {
                panics.push(what);
            }
        };
        let step = (bytes.len() / 400).max(1);
        for cut in (0..bytes.len()).step_by(step) {
            check(&bytes[..cut], format!("truncated at {cut}/{}", bytes.len()));
        }
        // every header byte, then a sample of the rest
        for i in (0..64.min(bytes.len())).chain((64..bytes.len()).step_by(step)) {
            let mut b = bytes.clone();
            b[i] ^= 0xff;
            check(&b, format!("flipped {i}/{}", bytes.len()));
        }
    }
    assert!(panics.is_empty(), "{}", panics.join("\n"));
}

/// The packed sequences of BQ and VBQ records decode to what was written.
#[test]
fn packed_sequences_decode_to_written() {
    let dir = tempfile::tempdir().unwrap();
    for bitsize in [binseq::BitSize::Two, binseq::BitSize::Four] {
        let path = dir.path().join("x.bq");
        let builder = BinseqWriterBuilder::new(Format::Bq)
            .segments(2)
            .slen(50)
            .xlen(40)
            .flags(true)
            .bitsize(bitsize);
        let expected = write(&path, builder, 100, 2, true, false);
        let reader = binseq::bq::MmapReader::new(&path).unwrap();
        for (i, e) in expected.iter().enumerate() {
            let rec = reader.get(i).unwrap();
            let (mut s, mut x) = (Vec::new(), Vec::new());
            rec.decode_s(&mut s).unwrap();
            rec.decode_x(&mut x).unwrap();
            assert_eq!((&s, &x), (&e[0].0, &e[1].0), "bq {bitsize:?} record {i}");
            let mut buf = Vec::new();
            bitsize.decode(rec.xbuf(), 40, &mut buf).unwrap();
            assert_eq!(buf, e[1].0, "bq {bitsize:?} record {i}");
        }

        let path = dir.path().join("x.vbq");
        let builder = BinseqWriterBuilder::new(Format::Vbq)
            .segments(2)
            .bitsize(bitsize)
            .block_size(4096);
        let expected = write(&path, builder, 100, 2, false, false);
        let mut reader = binseq::vbq::MmapReader::new(&path).unwrap();
        let mut block = reader.new_block();
        let mut i = 0;
        while reader.read_block_into(&mut block).unwrap() {
            for rec in block.iter() {
                assert_eq!(rec.bitsize(), bitsize);
                for (seg, packed) in [(0, rec.sbuf()), (1, rec.xbuf())] {
                    let mut buf = Vec::new();
                    let want = &expected[i][seg].0;
                    bitsize.decode(packed, want.len(), &mut buf).unwrap();
                    assert_eq!(&buf, want, "vbq {bitsize:?} record {i}");
                }
                i += 1;
            }
        }
        assert_eq!(i, expected.len());
    }
}
