#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let _ = binseq::cbq::BlockHeader::from_bytes(data);
});
