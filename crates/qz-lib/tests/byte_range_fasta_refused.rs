//! A byte-range compress shard's reader starts MID-FILE with no wrap-width history.
//! It cannot see the width an earlier shard established, so every wrapped record it
//! stages would be sized at width 0 while decode emits at the footer's real width —
//! a ChunkDecodedSizes underestimate, which NUMA direct-write turns into a hard
//! decode failure with no output written.
//!
//! `compress_byte_range` passes `args.fasta` straight into `FastqReader::new`
//! (`range_compress.rs:259`). Nothing in qz-lib stopped it: the only guard lives in
//! qz-cli's NUMA driver, one crate away, where a qz-lib correctness argument must
//! not reach. This test calls the library entry point directly, bypassing that
//! driver entirely — which is exactly the hole it pins shut.

use qz_lib::cli::CompressConfig;
use qz_lib::compression::{ByteRange, compress_byte_range, resolve_plan_override};

#[test]
fn byte_range_compress_refuses_fasta_without_the_cli_drivers_help() {
    let tmp = tempfile::tempdir().unwrap();
    let fa = tmp.path().join("in.fa");
    // Wrapped at 4: record `c` spans three sequence lines. Sized at width 0 it
    // counts as one.
    std::fs::write(&fa, b">a\nACG\n>b\nAC\n>c\nACGT\nACGT\nA\n>d\nACGT\nAC\n").unwrap();

    let mut cfg = CompressConfig {
        input: vec![fa.clone()],
        output: tmp.path().join("out.qz"),
        fasta: true,
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = 2;

    let plan = resolve_plan_override(&cfg).expect("plan resolution should succeed");
    let end = std::fs::metadata(&fa).unwrap().len();
    let err = compress_byte_range(&cfg, &[ByteRange { start: 0, end }], &plan)
        .expect_err("a FASTA byte-range compress must be refused, not silently mis-sized");

    let msg = err.to_string();
    assert!(
        msg.contains("FASTA byte-range compress is not supported"),
        "must refuse by name, got: {msg}"
    );
    assert!(
        msg.contains("ChunkDecodedSizes"),
        "must say WHAT goes wrong, got: {msg}"
    );
    assert!(
        msg.contains("--numa"),
        "must tell the caller what to do instead, got: {msg}"
    );
}
