//! Blocks behind a valid file header; the first byte picks single or paired-end.
#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    let mut bytes = binseq_fuzz::file_header(mode & 1 == 1).as_bytes().to_vec();
    bytes.extend_from_slice(rest);
    binseq_fuzz::drive(&bytes);
});
