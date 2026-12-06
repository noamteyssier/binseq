use std::collections::HashSet;

use xxhash_rust::xxh3::xxh3_64;

use crate::{Result, error::CbqError};

/// The largest metadata section a reader accepts and a writer produces (16 MiB).
pub const MAX_METADATA_LEN: u32 = 16 << 20;

/// The smallest nonempty section: an entry count and a checksum.
pub(crate) const MIN_METADATA_LEN: u32 = 4 + 8;

/// Key-value metadata stored once, after a CBQ file's header.
///
/// Keys are unique, non-empty UTF-8 strings and values are UTF-8 strings; entries keep the
/// order they were inserted in. The library gives no key a special meaning: by convention,
/// tools may use it for segment names, the sample, or the command that wrote the file.
///
/// On disk (all integers little-endian), counted in the file header's `metadata_len`:
///
/// ```text
/// n_entries u32
/// n × { key_len u16 | key | value_len u32 | value }
/// checksum u64   (xxh3-64 of the bytes above)
/// ```
///
/// A file without metadata has no section (`metadata_len` 0).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Metadata {
    entries: Vec<(String, String)>,
    /// The encoded size of the section, including the count and checksum
    encoded_len: usize,
}

impl Metadata {
    /// Creates empty metadata.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds an entry. Fails if the key is empty, longer than `u16::MAX` bytes or already
    /// present, or if the section would exceed [`MAX_METADATA_LEN`].
    pub fn insert(&mut self, key: impl Into<String>, value: impl Into<String>) -> Result<()> {
        let (key, value) = (key.into(), value.into());
        if key.is_empty() {
            return Err(CbqError::InvalidMetadata("empty key".into()).into());
        }
        if key.len() > usize::from(u16::MAX) {
            return Err(
                CbqError::InvalidMetadata(format!("key longer than {} bytes", u16::MAX)).into(),
            );
        }
        // ponytail: linear scan per insert; files carry few entries
        if self.get(&key).is_some() {
            return Err(CbqError::InvalidMetadata(format!("duplicate key {key:?}")).into());
        }
        let base = if self.entries.is_empty() {
            MIN_METADATA_LEN as usize
        } else {
            self.encoded_len
        };
        let encoded_len = base + 2 + key.len() + 4 + value.len();
        if encoded_len > MAX_METADATA_LEN as usize {
            return Err(
                CbqError::InvalidMetadata(format!("larger than {MAX_METADATA_LEN} bytes")).into(),
            );
        }
        self.encoded_len = encoded_len;
        self.entries.push((key, value));
        Ok(())
    }

    /// The value stored under `key`.
    #[must_use]
    pub fn get(&self, key: &str) -> Option<&str> {
        self.entries
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    /// The entries in insertion order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&str, &str)> {
        self.entries.iter().map(|(k, v)| (k.as_str(), v.as_str()))
    }

    /// The number of entries.
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// True if there are no entries.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// The section's bytes (empty when there are no entries).
    pub(crate) fn encode(&self) -> Vec<u8> {
        if self.entries.is_empty() {
            return Vec::new();
        }
        let mut out = Vec::with_capacity(self.encoded_len);
        out.extend_from_slice(&(self.entries.len() as u32).to_le_bytes());
        for (key, value) in &self.entries {
            out.extend_from_slice(&(key.len() as u16).to_le_bytes());
            out.extend_from_slice(key.as_bytes());
            out.extend_from_slice(&(value.len() as u32).to_le_bytes());
            out.extend_from_slice(value.as_bytes());
        }
        out.extend_from_slice(&xxh3_64(&out).to_le_bytes());
        debug_assert_eq!(out.len(), self.encoded_len);
        out
    }

    /// Parses a whole section (`metadata_len` bytes; empty means no metadata).
    pub(crate) fn decode(bytes: &[u8]) -> Result<Self> {
        let malformed = |msg| CbqError::MalformedMetadata(msg);
        if bytes.is_empty() {
            return Ok(Self::default());
        }
        let (body, checksum) = bytes
            .split_last_chunk::<8>()
            .ok_or(malformed("truncated section"))?;
        if !cfg!(fuzzing) && xxh3_64(body) != u64::from_le_bytes(*checksum) {
            return Err(CbqError::MetadataChecksumMismatch.into());
        }
        let mut rest = body;
        let mut take = |n: usize| -> Result<&[u8]> {
            let (head, tail) = rest
                .split_at_checked(n)
                .ok_or(malformed("truncated entry"))?;
            rest = tail;
            Ok(head)
        };
        let n_entries = u32::from_le_bytes(take(4)?.try_into().unwrap());
        let mut metadata = Self::default();
        let mut seen = HashSet::new();
        for _ in 0..n_entries {
            let key_len = u16::from_le_bytes(take(2)?.try_into().unwrap());
            let key = std::str::from_utf8(take(key_len.into())?)
                .map_err(|_| malformed("key is not UTF-8"))?;
            let value_len = u32::from_le_bytes(take(4)?.try_into().unwrap());
            let value = std::str::from_utf8(take(value_len as usize)?)
                .map_err(|_| malformed("value is not UTF-8"))?;
            if key.is_empty() {
                return Err(malformed("empty key").into());
            }
            if !seen.insert(key) {
                return Err(malformed("duplicate key").into());
            }
            metadata.entries.push((key.to_owned(), value.to_owned()));
        }
        if !rest.is_empty() {
            return Err(malformed("bytes after the last entry").into());
        }
        metadata.encoded_len = bytes.len();
        Ok(metadata)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Metadata {
        let mut m = Metadata::new();
        m.insert("segment.0", "R1").unwrap();
        m.insert("sample", "pbmc_1k").unwrap();
        m.insert("note", "").unwrap();
        m
    }

    #[test]
    fn test_golden_bytes() {
        let m = Metadata::new();
        assert!(m.encode().is_empty());
        assert_eq!(Metadata::decode(&[]).unwrap(), m);

        let mut m = Metadata::new();
        m.insert("k", "vv").unwrap();
        let mut expected = vec![1, 0, 0, 0, 1, 0, b'k', 2, 0, 0, 0, b'v', b'v'];
        expected.extend_from_slice(&xxh3_64(&expected).to_le_bytes());
        assert_eq!(m.encode(), expected);
        assert_eq!(Metadata::decode(&expected).unwrap(), m);
    }

    #[test]
    fn test_roundtrip_keeps_order() {
        let m = sample();
        let decoded = Metadata::decode(&m.encode()).unwrap();
        assert_eq!(decoded, m);
        let keys: Vec<_> = decoded.iter().map(|(k, _)| k).collect();
        assert_eq!(keys, ["segment.0", "sample", "note"]);
        assert_eq!(decoded.get("sample"), Some("pbmc_1k"));
        assert_eq!(decoded.get("missing"), None);
    }

    #[test]
    fn test_insert_rejects() {
        let mut m = sample();
        assert!(m.insert("sample", "again").is_err());
        assert!(m.insert("", "v").is_err());
        assert!(m.insert("k".repeat(1 << 16), "v").is_err());
        assert!(
            m.insert("big", "v".repeat(MAX_METADATA_LEN as usize))
                .is_err()
        );
        assert_eq!(m, sample(), "failed inserts change nothing");
    }

    #[test]
    fn test_decode_rejects() {
        let bytes = sample().encode();
        // every truncation fails, and so does every single-byte change
        for len in 1..bytes.len() {
            assert!(Metadata::decode(&bytes[..len]).is_err(), "len {len}");
        }
        for i in 0..bytes.len() {
            let mut bad = bytes.clone();
            bad[i] ^= 1;
            assert!(Metadata::decode(&bad).is_err(), "byte {i}");
        }

        // well-formed checksums over malformed bodies
        let seal = |mut body: Vec<u8>| {
            body.extend_from_slice(&xxh3_64(&body).to_le_bytes());
            body
        };
        let entry = |k: &[u8], v: &[u8]| {
            let mut e = (k.len() as u16).to_le_bytes().to_vec();
            e.extend_from_slice(k);
            e.extend_from_slice(&(v.len() as u32).to_le_bytes());
            e.extend_from_slice(v);
            e
        };
        let section = |n: u32, entries: &[Vec<u8>]| {
            let mut body = n.to_le_bytes().to_vec();
            body.extend(entries.concat());
            seal(body)
        };
        let duplicate = section(2, &[entry(b"a", b"1"), entry(b"a", b"2")]);
        assert!(Metadata::decode(&duplicate).is_err());
        assert!(Metadata::decode(&section(1, &[entry(b"", b"1")])).is_err());
        assert!(Metadata::decode(&section(1, &[entry(b"\xff", b"1")])).is_err());
        assert!(Metadata::decode(&section(2, &[entry(b"a", b"1")])).is_err());
        assert!(Metadata::decode(&section(1, &[entry(b"a", b"1"), vec![0]])).is_err());
        assert!(Metadata::decode(&section(1, &[entry(b"a", b"1")])).is_ok());
    }
}
