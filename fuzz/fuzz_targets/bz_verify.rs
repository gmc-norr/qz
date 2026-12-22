//! Fuzz `bz_lib::verify` — the public BAM archive-verification entry point.
//!
//! `VerifyConfig` here is `{ input, fast }` only: unlike qz's, it has no
//! `working_dir` and no `num_threads` (see `crates/bz-lib/src/cli.rs`). `fast: false`
//! is the deep mode that actually reconstructs records; `fast: true` would stop at
//! the payload CRCs and prove nothing about the decoders.
#![no_main]

use libfuzzer_sys::fuzz_target;
use qz_fuzz::Scratch;

fuzz_target!(|data: &[u8]| {
    // `Scratch::new` PANICS if the scratch dir or file cannot be created: an
    // environment failure must stop the campaign loudly, never skip iterations
    // silently. Its message says so, so it is not read as a decoder finding.
    let scratch = Scratch::new(data);
    let config = bz_lib::VerifyConfig {
        input: scratch.input(),
        fast: false,
    };
    let result = bz_lib::verify(&config);
    qz_fuzz::trace("bz_verify", &result);
});
