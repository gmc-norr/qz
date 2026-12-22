//! Fuzz `qz_lib::compression::verify` — the public archive-verification entry point.
//!
//! `fast: false` on purpose: fast verify only recomputes per-block CRC32s and never
//! calls BSC, so it would leave the decode paths this task exists to cover untouched.
//! Deep verify reconstructs the FASTQ and is a second, differently-shaped route into
//! the same decoders (`decompress` writes files; `verify` checksums in memory).
#![no_main]

use libfuzzer_sys::fuzz_target;
use qz_fuzz::Scratch;

fuzz_target!(|data: &[u8]| {
    // `Scratch::new` PANICS if the scratch dir or file cannot be created: an
    // environment failure must stop the campaign loudly, never skip iterations
    // silently. Its message says so, so it is not read as a decoder finding.
    let scratch = Scratch::new(data);
    let config = qz_lib::cli::VerifyConfig {
        input: scratch.input(),
        working_dir: scratch.dir().to_path_buf(),
        num_threads: 1,
        fast: false,
    };
    let result = qz_lib::compression::verify(&config);
    qz_fuzz::trace("qz_verify", &result);
});
