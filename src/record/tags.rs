//! Per-record tags in the SAM/BAM optional-field ("aux") binary encoding.
//!
//! A record's tags are the concatenation of entries `key[2] type value`, exactly as BAM
//! stores them after the quality scores, so tags taken from a BAM or unaligned CRAM record
//! are written unchanged and read back byte for byte.
//!
//! | type | value |
//! |---|---|
//! | `A` | one printable character |
//! | `c` `C` `s` `S` `i` `I` | `i8` `u8` `i16` `u16` `i32` `u32`, little-endian |
//! | `f` | `f32`, little-endian |
//! | `Z` `H` | a NUL-terminated string (`H`: hex digits) |
//! | `B` | an element type (`cCsSiIf`), a `u32` count, then the elements |
//!
//! Keys match `[A-Za-z][A-Za-z0-9]`. Build tags with [`TagBuf`]; read them with [`Tags`].

use crate::{Error, Result};

/// Size of a fixed-width value or array element of type `ty`, `None` for other types.
pub(crate) const fn fixed_size(ty: u8) -> Option<usize> {
    match ty {
        b'A' | b'c' | b'C' => Some(1),
        b's' | b'S' => Some(2),
        b'i' | b'I' | b'f' => Some(4),
        _ => None,
    }
}

const fn is_key(key: [u8; 2]) -> bool {
    key[0].is_ascii_alphabetic() && key[1].is_ascii_alphanumeric()
}

/// Length of the value of type `ty` (and array subtype) at the start of `v`.
fn value_len(ty: u8, v: &[u8]) -> std::result::Result<usize, &'static str> {
    if let Some(n) = fixed_size(ty) {
        return if v.len() >= n {
            Ok(n)
        } else {
            Err("truncated value")
        };
    }
    match ty {
        b'Z' | b'H' => v
            .iter()
            .position(|&b| b == 0)
            .map(|i| i + 1)
            .ok_or("unterminated string"),
        b'B' => {
            let [sub, count @ ..] = v else {
                return Err("truncated array");
            };
            let count = count.first_chunk::<4>().ok_or("truncated array")?;
            let elem = match *sub {
                b'A' => None,
                _ => fixed_size(*sub),
            }
            .ok_or("bad array type")?;
            (u32::from_le_bytes(*count) as usize)
                .checked_mul(elem)
                .and_then(|n| n.checked_add(5))
                .filter(|&n| n <= v.len())
                .ok_or("truncated array")
        }
        _ => Err("unknown type"),
    }
}

/// Splits the first entry off `bytes`: `(key, type, value bytes, rest)`.
#[allow(clippy::type_complexity)]
pub(crate) fn split_entry(
    bytes: &[u8],
) -> std::result::Result<([u8; 2], u8, &[u8], &[u8]), &'static str> {
    let [k0, k1, ty, v @ ..] = bytes else {
        return Err("truncated tag");
    };
    if !is_key([*k0, *k1]) {
        return Err("bad key");
    }
    let n = value_len(*ty, v)?;
    Ok(([*k0, *k1], *ty, &v[..n], &v[n..]))
}

/// A record's tags: well-formed aux bytes (checked once, so reading never fails).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Tags<'a>(&'a [u8]);

impl<'a> Tags<'a> {
    /// No tags.
    pub const EMPTY: Tags<'static> = Tags(&[]);

    /// Checks that `bytes` are well-formed aux bytes with no key twice.
    pub fn parse(bytes: &'a [u8]) -> Result<Self> {
        // one bit per key: 6 bits of the letter (upper and lower case differ), then the
        // second character's offset from '0' (< 75)
        let mut seen = [0u64; 128];
        let mut rest = bytes;
        while !rest.is_empty() {
            let ([k0, k1], _, _, tail) = split_entry(rest).map_err(Error::MalformedTags)?;
            let bit = usize::from(k0 & 0x3f) << 7 | usize::from(k1 - b'0');
            if seen[bit / 64] & 1 << (bit % 64) != 0 {
                return Err(Error::MalformedTags("duplicate key"));
            }
            seen[bit / 64] |= 1 << (bit % 64);
            rest = tail;
        }
        Ok(Self(bytes))
    }

    /// Wraps bytes already checked by [`parse`](Self::parse).
    pub(crate) const fn new_unchecked(bytes: &'a [u8]) -> Self {
        Self(bytes)
    }

    /// The aux bytes, as BAM stores them.
    #[must_use]
    pub const fn as_bytes(&self) -> &'a [u8] {
        self.0
    }

    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// The tags in stored order.
    #[must_use]
    pub fn iter(&self) -> TagIter<'a> {
        TagIter(self.0)
    }

    /// The value of the first tag named `key`.
    #[must_use]
    pub fn get(&self, key: &[u8; 2]) -> Option<TagValue<'a>> {
        self.iter().find(|t| t.key == *key).map(|t| t.value)
    }
}

impl<'a> IntoIterator for &Tags<'a> {
    type Item = Tag<'a>;
    type IntoIter = TagIter<'a>;
    fn into_iter(self) -> TagIter<'a> {
        self.iter()
    }
}

/// Iterator over [`Tags`].
#[derive(Clone, Debug)]
pub struct TagIter<'a>(&'a [u8]);

impl<'a> Iterator for TagIter<'a> {
    type Item = Tag<'a>;

    fn next(&mut self) -> Option<Tag<'a>> {
        // the bytes were validated, so this stops only at the end
        let (key, ty, v, rest) = split_entry(self.0).ok()?;
        let raw = &self.0[..self.0.len() - rest.len()];
        self.0 = rest;
        Some(Tag {
            key,
            value: TagValue::from_raw(ty, v),
            raw,
        })
    }
}

/// One tag: a two-character key and its value.
///
/// Tags are equal when their keys and values are, whatever width an integer is stored in.
#[derive(Clone, Copy, Debug)]
pub struct Tag<'a> {
    pub key: [u8; 2],
    pub value: TagValue<'a>,
    raw: &'a [u8],
}

impl<'a> Tag<'a> {
    /// The tag's aux bytes (key, type and value), exactly as stored.
    ///
    /// ```
    /// let tags = binseq::Tags::parse(b"NMi\x01\0\0\0CBZACGT\0").unwrap();
    /// let nm = tags.iter().next().unwrap();
    /// assert_eq!(nm.value, binseq::TagValue::Int(1));
    /// assert_eq!(nm.as_bytes(), b"NMi\x01\0\0\0");
    /// ```
    #[must_use]
    pub const fn as_bytes(&self) -> &'a [u8] {
        self.raw
    }
}

impl PartialEq for Tag<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.key == other.key && self.value == other.value
    }
}

/// A tag value. Integers of every width read as `Int`; the stored width is
/// in [`Tag::as_bytes`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TagValue<'a> {
    /// `A`
    Char(u8),
    /// `c` `C` `s` `S` `i` `I`
    Int(i64),
    /// `f`
    Float(f32),
    /// `Z`, without its NUL
    String(&'a [u8]),
    /// `H`, without its NUL
    Hex(&'a [u8]),
    /// `B`
    Array(TagArray<'a>),
}

impl<'a> TagValue<'a> {
    /// Decodes a validated value of type `ty`.
    fn from_raw(ty: u8, v: &'a [u8]) -> Self {
        match ty {
            b'A' => Self::Char(v[0]),
            b'Z' => Self::String(&v[..v.len() - 1]),
            b'H' => Self::Hex(&v[..v.len() - 1]),
            b'B' => Self::Array(TagArray {
                subtype: v[0],
                data: &v[5..],
            }),
            b'f' => Self::Float(f32::from_le_bytes([v[0], v[1], v[2], v[3]])),
            _ => Self::Int(int_at(ty, v)),
        }
    }
}

/// The integer of type `ty` at the start of `v` (which holds one).
fn int_at(ty: u8, v: &[u8]) -> i64 {
    match ty {
        b'c' => i64::from(v[0].cast_signed()),
        b'C' => i64::from(v[0]),
        b's' => i64::from(i16::from_le_bytes([v[0], v[1]])),
        b'S' => i64::from(u16::from_le_bytes([v[0], v[1]])),
        b'i' => i64::from(i32::from_le_bytes([v[0], v[1], v[2], v[3]])),
        _ => i64::from(u32::from_le_bytes([v[0], v[1], v[2], v[3]])),
    }
}

/// A `B` array: little-endian elements of one type.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TagArray<'a> {
    subtype: u8,
    data: &'a [u8],
}

impl<'a> TagArray<'a> {
    /// The element type (`c C s S i I f`).
    #[must_use]
    pub const fn subtype(&self) -> u8 {
        self.subtype
    }

    /// The elements' little-endian bytes.
    #[must_use]
    pub const fn as_bytes(&self) -> &'a [u8] {
        self.data
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.data.len() / fixed_size(self.subtype).unwrap_or(1)
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }

    /// The elements, as `f64` (exact for every element type).
    pub fn iter(&self) -> impl ExactSizeIterator<Item = f64> + 'a {
        let (ty, n) = (self.subtype, fixed_size(self.subtype).unwrap_or(1));
        self.data.chunks_exact(n).map(move |c| match ty {
            b'f' => f64::from(f32::from_le_bytes([c[0], c[1], c[2], c[3]])),
            _ => int_at(ty, c) as f64,
        })
    }
}

/// An array element type for [`TagBuf::push_array`].
pub trait TagElement: Copy + sealed::Sealed {
    #[doc(hidden)]
    const CODE: u8;
    #[doc(hidden)]
    fn put(self, dst: &mut Vec<u8>);
}

mod sealed {
    pub trait Sealed {}
}

macro_rules! elements {
    ($($t:ty => $c:literal),*) => {$(
        impl sealed::Sealed for $t {}
        impl TagElement for $t {
            const CODE: u8 = $c;
            fn put(self, dst: &mut Vec<u8>) {
                dst.extend_from_slice(&self.to_le_bytes());
            }
        }
    )*};
}
elements!(i8 => b'c', u8 => b'C', i16 => b's', u16 => b'S', i32 => b'i', u32 => b'I', f32 => b'f');

/// Builds a record's tags; pass [`as_bytes`](Self::as_bytes) to
/// [`SequencingRecord::tags`](crate::SequencingRecord::tags).
///
/// ```
/// use binseq::{TagBuf, TagValue, Tags};
///
/// let mut tags = TagBuf::new();
/// tags.push_str(b"CB", b"ACGTACGT-1").push_int(b"NM", 3).push_array(b"fi", &[7u8, 9, 11]);
/// let tags = Tags::parse(tags.as_bytes()).unwrap();
/// assert_eq!(tags.get(b"NM"), Some(TagValue::Int(3)));
/// ```
///
/// # Panics
///
/// The `push_*` methods panic on a key outside `[A-Za-z][A-Za-z0-9]`, a string containing
/// NUL, or an array longer than `u32::MAX`.
#[derive(Clone, Debug, Default)]
pub struct TagBuf(Vec<u8>);

impl TagBuf {
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// The aux bytes built so far.
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        &self.0
    }

    /// Removes every tag, keeping the allocation.
    pub fn clear(&mut self) {
        self.0.clear();
    }

    fn entry(&mut self, key: [u8; 2], ty: u8) -> &mut Vec<u8> {
        assert!(is_key(key), "invalid tag key {key:?}");
        self.0.extend_from_slice(&key);
        self.0.push(ty);
        &mut self.0
    }

    /// An `A` tag.
    ///
    /// # Panics
    ///
    /// Panics on an invalid key or a `value` that is not printable ASCII.
    pub fn push_char(&mut self, key: &[u8; 2], value: u8) -> &mut Self {
        assert!(
            value.is_ascii_graphic(),
            "A tags hold a printable character"
        );
        self.entry(*key, b'A').push(value);
        self
    }

    /// An integer tag, in the smallest type that holds it (as htslib writes them).
    ///
    /// # Panics
    ///
    /// Panics on an invalid key or a `value` outside `i32::MIN..=u32::MAX`.
    pub fn push_int(&mut self, key: &[u8; 2], value: i64) -> &mut Self {
        let (ty, bytes): (u8, &[u8]) = if let Ok(v) = u8::try_from(value) {
            (b'C', &[v])
        } else if let Ok(v) = i8::try_from(value) {
            (b'c', &v.to_le_bytes())
        } else if let Ok(v) = u16::try_from(value) {
            (b'S', &v.to_le_bytes())
        } else if let Ok(v) = i16::try_from(value) {
            (b's', &v.to_le_bytes())
        } else if let Ok(v) = u32::try_from(value) {
            (b'I', &v.to_le_bytes())
        } else if let Ok(v) = i32::try_from(value) {
            (b'i', &v.to_le_bytes())
        } else {
            panic!("tag integer {value} out of range");
        };
        self.entry(*key, ty).extend_from_slice(bytes);
        self
    }

    /// An `f` tag.
    pub fn push_float(&mut self, key: &[u8; 2], value: f32) -> &mut Self {
        self.entry(*key, b'f')
            .extend_from_slice(&value.to_le_bytes());
        self
    }

    /// A `Z` tag.
    ///
    /// # Panics
    ///
    /// Panics on an invalid key or a `value` containing NUL.
    pub fn push_str(&mut self, key: &[u8; 2], value: &[u8]) -> &mut Self {
        assert!(!value.contains(&0), "tag strings cannot contain NUL");
        let dst = self.entry(*key, b'Z');
        dst.extend_from_slice(value);
        dst.push(0);
        self
    }

    /// A `B` tag.
    ///
    /// # Panics
    ///
    /// Panics on an invalid key or more than `u32::MAX` values.
    pub fn push_array<T: TagElement>(&mut self, key: &[u8; 2], values: &[T]) -> &mut Self {
        let n = u32::try_from(values.len()).expect("tag array too long");
        let dst = self.entry(*key, b'B');
        dst.push(T::CODE);
        dst.extend_from_slice(&n.to_le_bytes());
        for v in values {
            v.put(dst);
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_every_type() {
        let mut b = TagBuf::new();
        b.push_char(b"XA", b'q')
            .push_int(b"c0", -5)
            .push_int(b"C0", 200)
            .push_int(b"s0", -300)
            .push_int(b"S0", 60_000)
            .push_int(b"i0", -70_000)
            .push_int(b"I0", 4_000_000_000)
            .push_float(b"rq", 0.99)
            .push_str(b"CB", b"ACGT-1")
            .push_array(b"fi", &[1u8, 2, 3])
            .push_array(b"fl", &[1.5f32, -2.0]);
        let tags = Tags::parse(b.as_bytes()).unwrap();
        assert_eq!(&tags.as_bytes()[..4], b"XAAq");
        assert_eq!(tags.get(b"XA"), Some(TagValue::Char(b'q')));
        for (k, v) in [
            (b"c0", -5),
            (b"C0", 200),
            (b"s0", -300),
            (b"S0", 60_000),
            (b"i0", -70_000),
            (b"I0", 4_000_000_000),
        ] {
            assert_eq!(tags.get(k), Some(TagValue::Int(v)), "{k:?}");
        }
        assert_eq!(tags.get(b"rq"), Some(TagValue::Float(0.99)));
        assert_eq!(tags.get(b"CB"), Some(TagValue::String(b"ACGT-1")));
        let Some(TagValue::Array(a)) = tags.get(b"fi") else {
            panic!()
        };
        assert_eq!((a.subtype(), a.len()), (b'C', 3));
        assert_eq!(a.iter().collect::<Vec<_>>(), [1.0, 2.0, 3.0]);
        let Some(TagValue::Array(a)) = tags.get(b"fl") else {
            panic!()
        };
        assert_eq!(a.iter().collect::<Vec<_>>(), [1.5, -2.0]);
        assert_eq!(tags.iter().count(), 11);
        assert_eq!(tags.get(b"zz"), None);
        assert_eq!((&tags).into_iter().count(), 11);
        let Some(TagValue::Array(a)) = tags.get(b"fi") else {
            panic!()
        };
        assert_eq!(a.as_bytes(), [1, 2, 3]);
        assert!(!a.is_empty());
        // hex strings, which TagBuf does not write, read like strings
        let hex = Tags::parse(b"XHH1AE3\0").unwrap();
        assert_eq!(hex.get(b"XH"), Some(TagValue::Hex(b"1AE3")));
    }

    #[test]
    fn tag_as_bytes_is_the_stored_entry() {
        let entries = [
            &b"NMi\x01\0\0\0"[..], // wider than TagBuf would write
            b"CBZACGT-1\0",
            b"XHH1AE3\0",
            b"XAAq",
            b"fiBS\x02\0\0\0\x01\0\x02\0",
        ];
        let bytes = entries.concat();
        let tags = Tags::parse(&bytes).unwrap();
        let found: Vec<_> = tags.iter().map(|t| t.as_bytes()).collect();
        assert_eq!(found, entries);
        // the stored width does not affect equality
        let narrow = Tags::parse(b"NMC\x01").unwrap();
        assert_eq!(tags.iter().next(), narrow.iter().next());
        let other = Tags::parse(b"NMC\x02").unwrap();
        assert_ne!(tags.iter().next(), other.iter().next());
    }

    #[test]
    #[should_panic(expected = "out of range")]
    fn push_int_out_of_range_panics() {
        TagBuf::new().push_int(b"NM", i64::from(u32::MAX) + 1);
    }

    #[test]
    fn malformed_is_rejected() {
        for bad in [
            &b"C"[..],
            b"CB",
            b"CBZabc",             // no NUL
            b"1BZa\0",             // bad key
            b"CBQ\0",              // unknown type
            b"NMi\x01\0\0",        // short int
            b"fiBC\x05\0\0\0\x01", // short array
            b"fiB",                // no array subtype
            b"fiBC\x05",           // short array count
            b"fiBA\x01\0\0\0x",    // char arrays are not BAM
            b"fiBZ\x00\0\0\0",     // bad array type
            b"fiBC\xff\xff\xff\xff",
            b"NMC\x01CBZ\0NMC\x02", // duplicate key
        ] {
            assert!(Tags::parse(bad).is_err(), "{bad:?}");
        }
        assert!(Tags::parse(b"").unwrap().is_empty());
        // keys differ by case or digit; every distinct key is accepted once
        Tags::parse(b"nMC\x01NMC\x01NmC\x01N0C\x01").unwrap();
        let mut all = Vec::new();
        for k0 in (b'A'..=b'Z').chain(b'a'..=b'z') {
            for k1 in (b'0'..=b'9').chain(b'A'..=b'Z').chain(b'a'..=b'z') {
                all.extend_from_slice(&[k0, k1, b'A', b'x']);
            }
        }
        Tags::parse(&all).unwrap();
        all.extend_from_slice(b"zzAx");
        assert!(Tags::parse(&all).is_err());
    }
}
