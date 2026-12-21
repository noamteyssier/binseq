# CBQ per-record tags

CBQ v2, binseq 0.12.0. This document is normative for the `Tags` attribute and
the `TagCols` codec. The rest of the
CBQ format is described in the `cbq` module docs.

The key words MUST, MUST NOT, SHOULD and MAY are used as in RFC 2119.

## 1. Model

A record MAY carry tags: an ordered list of `(key, type, value)` entries, the optional
fields of SAM. Tags belong to the whole record, not to one segment. Information about a
single segment is stored under a key of its own (for example a tag that only describes
R2), so other segments carry nothing for it.

A record with no tags and a record whose tags are empty are the same thing.

## 2. Record encoding

A record's tags are the concatenation of its entries in the SAM/BAM binary aux encoding,
exactly as BAM stores them after the quality scores:

```text
entry = key [2] | type u8 | value
```

| type | value (little-endian) |
|---|---|
| `A` | 1 byte |
| `c` `C` | `i8` `u8` |
| `s` `S` | `i16` `u16` |
| `i` `I` | `i32` `u32` |
| `f` | `f32` |
| `Z` `H` | bytes, then a terminating NUL |
| `B` | subtype u8 (one of `cCsSiIf`), count u32, then `count` elements of the subtype |

A record's tags are **well formed** when all of the following hold. Writers MUST reject
records whose tags are not, and readers MUST reject a block holding any record whose tags
are not:

1. The bytes split exactly into entries: no entry is truncated and nothing is left over.
2. Every key matches `[A-Za-z][A-Za-z0-9]`.
3. Every type is one of the table above, and every `B` subtype is one of `cCsSiIf`.
4. No key appears twice in the same record.

Value contents are not checked: an `A` need not be printable, an `H` string need not be
hex, and a `Z` string may hold any byte except NUL. Tags copied from BAM therefore round
trip byte for byte, even when the BAM itself bends the SAM rules. Readers return each
record's bytes unchanged, in their original order.

## 3. The `Tags` column

`Attribute::Tags` has id **7**.

- **Presence.** A block has a `Tags` column if, and only if, at least one of its records
  has tags. A block without the column has no tags on any record. Writers MUST NOT write the
  column for a block whose records all have empty tags. Files without tags are therefore
  byte-identical to files written before tags existed.
- **Raw layout.** With `n` records in the block:
  ```text
  len u64 × n | the n records' tag bytes, concatenated in record order
  ```
  The column's `raw_len` in the block directory is always the size of this layout,
  `8n + T`, where `T` is the total number of tag bytes, whatever codec stores it. Readers
  MUST reject a column with `raw_len < 8n` or `raw_len − 8n` above the block size, and
  a column whose lengths do not sum to `T`.
- **Codecs.** The column's codec is one of:

  | id | codec | stored bytes |
  |---|---|---|
  | 0 | `Stored` | the raw layout |
  | 1 | `Zstd` | one or more zstd frames that decode, concatenated, to the raw layout. Writers emit one frame for the lengths and one for the tag bytes |
  | 4 | `TagCols` | the payload of section 4, which stands for the whole raw layout |

  Readers MUST reject any other codec for this attribute. The column checksum covers the
  stored bytes, as for every column.

## 4. The `TagCols` codec (id 4)

CRAM's layout for aux fields, with a codec chosen per stream. A block's tags are split into
**series**, one per distinct `(key, type, subtype)`, each holding that tag's values across
the block. Each record keeps only the id of its **tag line**: the ordered list of series it
carries.

### 4.1 Payload

Integers in the framing below are unsigned LEB128 varints (`varint`). Stream contents are
not varints; they are described in 4.3.

```text
n_series varint
n_series × { key [2] | type u8 | subtype u8 }
n_lines  varint
n_lines  × { len varint | len × series_id varint }
[line-id stream]          only if n_lines > 1
n_series × series stream  in series-table order
```

- A series entry's `subtype` is the array subtype for `B` and MUST be 0 for every other
  type. Its key, type and subtype MUST satisfy the rules of section 2, and no two series
  entries may be equal.
- Every `series_id` MUST be below `n_series`. A line MUST NOT name two series with the
  same key. A line MAY be empty: records without tags use the empty line.
- `n_lines` MUST be at least 1. If `n_lines == 1`, the line-id stream is absent and every
  record uses line 0. Otherwise the line-id stream holds one `u32` per record.
- The payload MUST end exactly after the last stream.

Writers SHOULD number series and lines in order of first appearance in the block. Readers
MUST NOT rely on any order.

A varint is at most 10 bytes and MUST fit in a `u64`. Writers MUST use the shortest
encoding, and readers MUST reject longer ones (a final byte of zero after the first byte),
so every payload has exactly one encoding.

### 4.2 Stream framing

```text
codec u8 | transform u8 | raw_len varint | z_len varint | z_len bytes
```

`raw_len` is the size of the stream's contents after decoding and undoing the transform.

### 4.3 Stream contents

The values of a series are stored as BAM stores them, without key or type:

| series type | each value | kind |
|---|---|---|
| `c C s S i I` | the integer, its own width | integer, width 1, 2 or 4 |
| `f` | the `f32` | float, width 4 |
| `A` | the byte | bytes |
| `Z H` | the bytes, then NUL | string |
| `B` | count u32, then the elements (the subtype is in the series entry) | bytes |

The line-id stream is an integer stream of width 4.

A series stream's value count is the number of records whose line names that series, and
it follows from the line ids. Readers MUST reject:

- a fixed-width stream whose `raw_len` is not `count × width`;
- a string stream that does not split into exactly `count` NUL-terminated strings;
- a `B` stream whose arrays do not end exactly at `raw_len`;
- a stream whose `raw_len` exceeds the tag bytes not yet accounted for. Decoded sizes are
  bounded by `T` before anything is allocated.

### 4.4 Stream codecs and transforms

| kind | codecs | transforms |
|---|---|---|
| integer | `Stored` (0), `Zstd` (1) | 0, 1, 2 |
| float | `Stored`, `Zstd` | 0, 1 |
| string | `Stored`, `Zstd`, `Phrase` (2), `NameTok` (3) | 0 |
| bytes | `Stored`, `Zstd`, `Phrase` | 0 |

Readers MUST reject any other combination.

Transforms apply before the codec on write and are undone after it on read:

- **0, plain.** The values as they are.
- **1, byte planes.** For `n` values of width `w`, byte `p` of value `i` moves to offset
  `p·n + i`: all low bytes, then all second bytes, and so on. For `w = 1` it is the identity.
- **2, delta then byte planes** (integers only). Each value is replaced by its wrapping
  difference from the previous value, read as an unsigned `w`-byte integer (the first value
  is taken against 0). Then the values are split into byte planes as in transform 1.

Codecs:

- **`Stored`**: the bytes as they are.
- **`Zstd`**: one or more zstd frames.
- **`Phrase`**: one phrase-codec buffer, as for the `Quality` attribute.
- **`NameTok`**: the strings, without their NULs, as the names of a `NameTok` payload with
  stride 1, `count` names and `count ≥ 1`. A decoded name MUST NOT contain NUL; each
  value is the name followed by NUL.

### 4.5 Reconstruction

For each record in order, take its line (from the line-id stream, or line 0). For each
series id in the line, append `key`, `type`, the subtype if the type is `B`, then the next
value of that series. A record's length is the number of bytes appended for it. After the
last record every stream MUST be fully consumed and the total MUST equal `T`. The rebuilt
records are then checked as in section 2, like tags read from any other codec.

## 5. Writer behaviour (non-normative)

- `CodecPolicy` for `Tags` defaults to `Auto`: `TagCols`, falling back to `Zstd` (or
  `Stored`) in a block where `TagCols` is not smaller than the raw layout.
  `Fixed(TagCols)` behaves the same way, as `Fixed(NameTok)` does for headers.
  `Fixed(Zstd)` and `Fixed(Stored)` use the raw layout.
- In the first block where a stream (a series, or the line ids) appears, the encoder
  tries every codec and transform its kind allows (zstd with each transform, phrase,
  `NameTok`) and keeps the smallest. If none shrinks the stream (a few values, or
  incompressible ones), it is stored and tried again in the next block. Otherwise the
  encoder remembers the winner, and the runner-up if that
  was at most 30% larger, and every later block of the same writer races only those
  one or two. A choice that does not apply to a block (`NameTok` on strings that do not
  tokenize) falls back to zstd for that block.
- `settle_codec_policies` settles the streams seen in the sample and freezes the
  choices. Per-thread writers made from the settled writer copy them. A stream that first
  appears after settling is trialled in every block, so a block's bytes depend only on its
  records and the settled choices, and ordered parallel writes are byte-identical for any
  thread count.

## 6. Compatibility

- CBQ readers skip attributes they do not know, so a reader without tag support still
  reads the rest of a tagged file (and returns no tags).
- `TagCols` is valid only for `Tags`. A reader that knows the attribute but not this codec
  rejects the column rather than misreading it.
- A later release MAY allow more stream codecs (for example rANS, under its own global
  codec id) or transforms without a new `TagCols` id: the payload layout is unchanged, and
  older readers reject combinations they do not know (4.4) instead of misreading them.
  Any other change to the payload needs a new codec id.
- BQ and VBQ records have no tags. The deprecated BQ and VBQ writers reject records with
  tags instead of dropping them.

## 7. Library API (non-normative)

- Write: `SequencingRecord::tags(&[u8])` takes aux bytes, from a BAM record or from
  `TagBuf` (`push_char`, `push_int` (smallest width), `push_float`, `push_str`, `push_array`).
- Read: `BinseqRecord::tags() -> Tags` (`iter`, `get(b"CB")`, `as_bytes`). It is empty for
  BQ and VBQ. `Tag::as_bytes` is one tag exactly as stored, to copy it unchanged.
- Tags-only decoding: `set_decode(AttributeSet::new(&[Attribute::Tags]))`.
