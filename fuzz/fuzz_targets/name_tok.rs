//! Input: name count as u16 LE, then the NameTok payload.
#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let [a, b, payload @ ..] = data {
        let n = usize::from(u16::from_le_bytes([*a, *b]));
        let _ = binseq::cbq::fuzz_name_tok_decode(payload, n, 1 << 20);
    }
});
