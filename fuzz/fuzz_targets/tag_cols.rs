//! Input: record count as u16 LE, tags length as u16 LE, then the TagCols payload.
#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let [a, b, c, d, payload @ ..] = data {
        let n = usize::from(u16::from_le_bytes([*a, *b]));
        let tags_len = usize::from(u16::from_le_bytes([*c, *d]));
        let _ = binseq::cbq::fuzz_tag_cols_decode(payload, n, tags_len);
    }
});
