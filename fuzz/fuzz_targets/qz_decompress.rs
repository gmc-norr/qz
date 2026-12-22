//! Fuzz `qz_lib::compression::decompress` — the public FASTQ decode entry point.
//!
//! One `-o` covers every mode the classifier dispatches on except paired-cluster:
//! single-end writes it directly, paired and reference use it as a prefix
//! (`_R1.fastq`/`_R2.fastq`). A paired-cluster archive wants two exact paths and is
//! rejected before decoding, which is why the committed cluster seed is single-end.
#![no_main]

use libfuzzer_sys::fuzz_target;
use qz_fuzz::Scratch;

fuzz_target!(|data: &[u8]| {
    // `Scratch::new` PANICS if the scratch dir or file cannot be created: an
    // environment failure must stop the campaign loudly, never skip iterations
    // silently. Its message says so, so it is not read as a decoder finding.
    let scratch = Scratch::new(data);
    let config = qz_lib::cli::DecompressConfig {
        input: scratch.input(),
        output: vec![scratch.out("out.fastq")],
        working_dir: scratch.dir().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 1,
        // The scratch directory is fresh every iteration, so nothing can be
        // clobbered. `force` only stops the decoder bailing on a leftover output
        // before it has looked at the archive at all.
        force: true,
    };
    let result = qz_lib::compression::decompress(&config);
    // Ok and Err are both fine. Only a panic, an abort or an over-large allocation
    // is a finding, and libFuzzer reports those itself.
    qz_fuzz::trace("qz_decompress", &result);
});
