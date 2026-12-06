#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    binseq_fuzz::drive(data);
    binseq_fuzz::load_index(data);
});
