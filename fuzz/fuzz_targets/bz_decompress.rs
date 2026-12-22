//! Fuzz `bz_lib::decompress` — the public BAM decode entry point.
#![no_main]

use libfuzzer_sys::fuzz_target;
use qz_fuzz::Scratch;

fuzz_target!(|data: &[u8]| {
    // `Scratch::new` PANICS if the scratch dir or file cannot be created: an
    // environment failure must stop the campaign loudly, never skip iterations
    // silently. Its message says so, so it is not read as a decoder finding.
    let scratch = Scratch::new(data);
    let config = bz_lib::DecompressConfig {
        input: scratch.input(),
        output: scratch.out("out.bam"),
        working_dir: scratch.dir().to_path_buf(),
    };
    let result = bz_lib::decompress(&config);
    qz_fuzz::trace("bz_decompress", &result);
});
