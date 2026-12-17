# CBQ encode parallelism: why ~1.4 CPUs at 16 threads, and the fix

Measured 2026-12-17 on marx (Ryzen 7700X, 8C/16T, 30 GB RAM, NVMe), `cbqm-bench encode-cbq --variant auto`
(ordered, quality + headers), one cargo build at a time, every timed run under `flock /tmp/cbqm-bench.lock`.
Times are medians of 3 runs (range in brackets) unless marked n=1. CPU = user + sys.

## 1. Root cause

**The reader was not the bottleneck. The writer compressed every block serially.**

In ordered mode, `FastxEncoder` calls `writer.ingest(thread_writer)` in `on_batch_complete`, under the global
writer mutex and inside paraseq's order gate. A paraseq batch is 1024 records. For short reads that is far
less than a 1 MiB CBQ block (novaseq6000: about 300 KB/batch, 3 batches/block), so a thread-local block never
fills. Every record is copied into the global writer's open block, and `flush_block` (2-bit packing, N
positions, header/quality/zstd coding) then runs under the lock, in batch order, one block at a time. Every
worker waits in `wait_turn` behind it. Encode wall time was the same at 1 thread and at 16.

Stage breakdown, from an in-memory 20M-read prefix of novaseq6000 (5.89 GB on tmpfs, so no disk):

| stage | measurement | time |
|---|---|---|
| reader (paraseq fill + parse), 1 thread | `decode -f fastq -t 1` | 1.16 s [1.16-1.18] (5.1 GB/s) |
| reader, 16 threads | `decode -f fastq -t 16` | 0.65 s [0.64-0.65] |
| whole encode, 1 thread | baseline `-t 1` (n=1) | 7.41 s, 7.37 CPU s |
| whole encode, 16 threads | baseline `-t 16` | 7.59 s [7.43-7.60], 10.4 CPU s |
| so: block encode + compress (serial under lock) | 7.4 - 1.2 | about 6.2 s, 82% of wall |
| output I/O | 0.65 GB written | under 0.5 s sys, overlapped |

**A second finding changes how to read the T20 numbers.** The "1.2 GB/s parse" from the full file is NVMe
read speed, not parse speed. The 13.7 GiB file does not stay in the page cache next to everything else on
this 30 GB machine, and each sequential pass evicts pages ahead of itself. One patched encode logged
`fsin_blocks` 25.1M (12.9 GB read from the device). `cat` and the 1-thread parse varied between 6.4 s and
12.1 s from run to run. Parse CPU for the whole file is about 3-4 s.

## 2. Changes

| repo | worktree | branch | commits |
|---|---|---|---|
| binseq | `~/dev/binseq-encode-par` | `perf/cbq-encode-parallel` (from dev-0.12.0 17d8be7) | `2ef023b`, `cb686b1`, plus this report |
| paraseq | `~/dev/paraseq-encode-par` | `perf/encode-parallel` (from main 001db95) | `e2bed6d` |

- **binseq `2ef023b`** (works with crates.io paraseq). `ColumnarBlockWriter::ingest_deferred` makes the same
  block boundaries as `ingest`, but only moves records (a `mem::swap` of blocks where possible, otherwise the
  same `take_incomplete` copy). When the open block is full, it is swapped into the thread's buffer with a
  turn number. The worker encodes it on its own thread (`flush_block`) and hands it back with `submit`. A
  small reorder map writes blocks in turn order. `finish` errors (`WriteError::DeferredBlocksPending`, a new
  variant on a `#[non_exhaustive]` enum) if a turn was never submitted. VBQ/BQ and unordered paths are
  unchanged. Here the worker compresses at the start of its next batch.
- **paraseq `e2bed6d`**. New default no-op hook, `on_batch_released`, on `GenericProcessor`,
  `ParallelProcessor`, `PairedParallelProcessor` and `MultiParallelProcessor` (forwarded by the adapters and
  `Ordered`). It is called after `on_batch_complete` and after the order gate advances, before the worker
  claims its next batch (pool worker and single-thread path). It is additive, and there is a test (once per
  batch, 1 and 8 threads).
- **binseq `cb686b1`**. The encoder compresses its deferred block in `on_batch_released`. Compressing at the
  start of the next batch (commit 1) held that batch's order turn, and other threads waited behind it. This
  commit has a **temporary** `[patch.crates-io] paraseq = { path = "../paraseq-encode-par" }` in Cargo.toml
  (and an updated Cargo.lock).

Checks: binseq `cargo test --all-features` 392 passed, `cargo fmt`, `cargo clippy --all-targets --all-features
-- -D warnings` clean. paraseq: 151 + 4 tests pass, fmt and clippy (`--all-features`, its prek hook) clean.
The existing `test_ordered_output_is_thread_count_independent` (32 KiB blocks, CBQ single/paired, 2 and 8
threads) covers the completed-blocks path.

### Effect

novaseq6000_SRR11214033, full file, 14.72 GB FASTQ, 50M x 125 bp, **1 segment** (the manifest has 1, not paired).
GB/s is FASTQ bytes over wall time.

| input | threads | baseline wall | patched wall | baseline CPU | patched CPU | GB/s base -> patched |
|---|---|---|---|---|---|---|
| FASTQ (disk-bound, see above) | 16 | 18.92 [18.89-19.01] | **11.87** [11.81-12.41] | 26.6 | 26.5 | 0.78 -> 1.24 |
| FASTQ | 4 | 22.70 [22.57-22.87] | 12.09 [12.01-12.10] | 23.8 | 21.8 | 0.65 -> 1.22 |
| FASTQ.gz (gzip -6, 2.76 GB) | 16 | 18.76 [18.66-19.01] | **12.19** [11.93-12.26] | 35.3 | 34.1 | 0.78 -> 1.21 |
| FASTQ.gz | 8 | - | 10.24 [10.22-10.28] | - | 30.5 | -> 1.44 |
| FASTQ.gz | 4 | 22.33 [22.20-22.59] | **10.26** [10.01-10.28] | 31.7 | 28.1 | 0.66 -> 1.43 |
| FASTQ.gz | 1 (n=1) | 26.98 | 26.96 | 26.5 | 26.5 | 0.55 -> 0.55 |

In memory (20M-read prefix on tmpfs, 5.89 GB): this isolates the encoder from the disk.

| threads | baseline | commit 1 only | commit 1 + hook | unordered (ceiling) |
|---|---|---|---|---|
| 1 | 7.41 (n=1) | 7.52 [7.51-7.54] | 7.64 [7.45-7.75] | - |
| 4 | 7.86 [7.70-7.88] | 6.69 [6.53-6.77] | 2.11 [1.95-2.12] | 2.13 [1.98-2.14] |
| 8 | - | - | 1.25 [1.09-1.25] | - |
| 16 | 7.59 [7.43-7.60] | 2.57 [2.35-2.61] | **1.25** [1.11-1.27] | 1.27 [1.27-1.27] |

At 16 threads that is 0.78 -> 4.7 GB/s, a 6.1x gain. CPU/wall is 10 at 16 threads (14.0 CPU s), up from 1.4.
Ordered encode now matches unordered.

Correctness:
- **Byte identity** (`cmp`) of the baseline and patched encodes:
  - novaseq6000 full, FASTQ and FASTQ.gz, at 1/4/8/16 threads: all identical to the baseline (1,627,273,538 B).
  - The 20M prefix at 1/4/8/16 threads.
  - All 17 dev corpora (single and paired) with auto at 16 threads.
  - zstd/phrase/trie/nametok on novaseq6000 and miseq_ERR3393463 (dev).
  - A Revio prefix (40k reads) at 16 and 3 threads.
  - A 4-segment 10x3p prefix (1M records) at 16 and 5 threads.
  - All 29 combinations: identical.
- **Hash**: `hash-fastq reads.fastq` gives 50000000 records, hash e5544290e19ac4fb. `decode -f cbq --verify`
  of the patched gz encode gives the same 50000000, e5544290e19ac4fb.

## 3. What's left

- **FASTQ.gz**: single-stream inflate now bounds the encode, as the author expected. Parse-only through
  paraseq takes 9.17 s [9.13-10.32] at 4 threads and 9.68 s at 16. The patched encode is 10.2 s at 4-8
  threads, about 6% over that. At 16 threads it is 12.2 s. With 16 workers on 8 cores, SMT siblings slow down
  whichever worker is inflating (paraseq fills batches inside the worker that holds the reader lock). Options:
  run gz encodes at 8 threads, or a paraseq change to give inflate a dedicated reader thread outside the
  worker count (not done: it is a reader redesign). Beyond about 1.5 GB/s, gzip needs parallel inflate
  (BGZF, rapidgzip), which is out of scope.
- **Uncompressed, on this machine**: bound by the disk read (about 1.2-1.3 GB/s here, for the cache reason
  above). From memory, about 4.7 GB/s, CPU-bound on 8 physical cores (8 and 16 threads give the same wall).
- **Long reads (Revio)**: a 1024-read batch (about 40 MB) already fills many blocks per thread, so most
  compression was already parallel. Only the per-batch tail block was serial, which fits the 2.1 CPU/wall in
  T20. Revio prefix (1.59 GB, 40k reads, 16 threads): 0.55 s [0.48-0.57] -> 0.45 s [0.45-0.46], but at about
  40 batches the prefix is too small to judge. The full 30 GB file was not timed.
- **Not changed**: ordered VBQ encode still compresses under the lock (VBQ writing is deprecated and is a
  comparison point in the paper).
- **API and release**: paraseq needs a release with `on_batch_released` (additive default trait method, minor
  bump). Then binseq drops the `[patch.crates-io]` and requires that version. binseq's public API gains only
  `WriteError::DeferredBlocksPending` (non_exhaustive enum). Without the paraseq release, commit `2ef023b`
  alone gives about 3x at 16 threads (7.6 -> 2.6 s in memory) but little at 4 threads.
- **Risks**:
  - Peak RSS at 16 threads rises from about 57 MB to about 100 MB: each worker can hold one full block, plus
    the reorder map, bounded by the thread count.
  - `ingest_deferred` moves blocks between writers, so it relies on settled codec policies (the FASTX encoder
    always settles). The doc comment says so.
  - Output is byte-identical to pin 3bb84a7. Whether the paper's encode table (T20) is re-timed on this is the
    author's call.

## 4. Reproduce

```sh
# harness: bench copy repointed at the worktrees (binseq path + [patch.crates-io] paraseq path)
cd ~/dev/manuscripts/cbq-manuscript/work/t21
#   bin/cbqm-bench-base = bench built at binseq 17d8be7 + paraseq 0.6.3 (crates.io)
#   bin/cbqm-bench-new  = commit 2ef023b (also has CBQM_UNORDERED=1 toggle for the unordered ceiling)
#   bin/cbqm-bench-hook = commit cb686b1 + paraseq e2bed6d
(cd bench && cargo build --release && cp target/release/cbqm-bench ../bin/cbqm-bench-hook)
./time.sh LABEL 3 bin/cbqm-bench-hook encode-cbq --variant auto -t 16 --out out.cbq reads.fastq     # reads.fastq.gz for gz
./time.sh LABEL 3 bin/cbqm-bench-hook decode -f fastq -t 16 --min-secs 0 reads.fastq                 # reader only
cmp out.cbq <baseline encode>                         # byte identity
bin/cbqm-bench-hook hash-fastq reads.fastq; bin/cbqm-bench-hook decode -f cbq -t 16 --verify out.cbq
# in-memory prefix: head -n 80000000 reads.fastq > $TMPFS/n20m.fastq
```
`time.sh` wraps each run in `flock /tmp/cbqm-bench.lock /usr/bin/time` and appends to `runs.csv` (all raw rows are there).
Wall time spent: about 35 min, of which about 12 min was timed runs.
