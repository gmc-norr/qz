//! `ChunkDecodedSizes` is the per-chunk decoded-output-length table. It drives every
//! seek offset, and NUMA direct-write pre-sizes each output region from it and then
//! demands an EXACT write. Encode built it from `plan.layout`, frozen once before the
//! producer streams (`compress_impl.rs:914`), so a wrapped FASTA whose width is first
//! seen in chunk 1 had every chunk sized at wrap width 0 while decode emitted at the
//! footer's real width.
//!
//! Sequential decode never consults the table, so this was invisible: the roundtrip
//! was byte-identical and `qz verify` said OK. Only `--numa` failed, and only in
//! FIXED mode — `--numa auto` falls back to the in-process decode, which ignores the
//! table.

use qz_lib::cli::CompressConfig;

/// Four records, `chunk_records = 2`. Chunk 0 is `a`(3 bases) + `b`(2): both single
/// sequence lines, so NO wrap width is established while chunk 0 is staged. Chunk 1
/// is `c`(9 bases, three lines at width 4) + `d`(6 bases, two lines) — `c` is what
/// establishes width 4.
///
/// Sized at width 0 the table sums to 36; the file is 39 bytes.
const WRAPPED: &[u8] = b">a\nACG\n>b\nAC\n>c\nACGT\nACGT\nA\n>d\nACGT\nAC\n";

fn compress_wrapped_fasta(tmp: &std::path::Path) -> (std::path::PathBuf, u64) {
    let fa = tmp.join("in.fa");
    std::fs::write(&fa, WRAPPED).unwrap();
    let arc = tmp.join("out.qz");
    let mut cfg = CompressConfig {
        input: vec![fa.clone()],
        output: arc.clone(),
        fasta: true,
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = 2;
    qz_lib::compression::compress(&cfg).unwrap();
    (arc, std::fs::metadata(&fa).unwrap().len())
}

#[test]
fn the_size_table_sums_to_the_decoded_length_for_a_late_established_wrap_width() {
    let tmp = tempfile::tempdir().unwrap();
    let (arc, input_len) = compress_wrapped_fasta(tmp.path());
    assert_eq!(input_len, 39, "fixture changed; the arithmetic below assumes 39 bytes");

    let layout = qz_lib::compression::read_chunk_layout(&arc).unwrap();
    assert_eq!(layout.num_chunks, 2, "fixture must produce two chunks");
    assert!(
        !layout.per_chunk_decoded_bytes.is_empty(),
        "a freshly written archive must carry a ChunkDecodedSizes table"
    );

    let table: u64 = layout.per_chunk_decoded_bytes.iter().sum();
    assert_eq!(
        table, input_len,
        "ChunkDecodedSizes sums to {table} for a {input_len}-byte input; \
         at wrap 0 chunk 1 is sized 23 instead of 26"
    );
}

/// The per-chunk split, not just the total — a fix that got the sum right by moving
/// bytes between chunks would still break every seek offset.
#[test]
fn each_chunk_row_matches_the_bytes_that_chunk_emits() {
    let tmp = tempfile::tempdir().unwrap();
    let (arc, _) = compress_wrapped_fasta(tmp.path());

    let layout = qz_lib::compression::read_chunk_layout(&arc).unwrap();
    // Chunk 0: ">a\n"(3) + "ACG\n"(4) + ">b\n"(3) + "AC\n"(3) = 13.
    // Chunk 1: ">c\n"(3) + "ACGT\nACGT\nA\n"(12) + ">d\n"(3) + "ACGT\nAC\n"(8) = 26.
    assert_eq!(
        layout.per_chunk_decoded_bytes,
        vec![13, 26],
        "per-chunk rows must match the emitted bytes, not merely sum to them"
    );

    // The hand-computed rows above are this suite's only INDEPENDENT per-chunk
    // oracle for a wrapped-FASTA archive. Elsewhere, per-chunk checks take their
    // split from the encoder's own table, so an encoder-and-decoder-agree-and-are-
    // both-wrong split would pass there. Run the real row-by-row check (deep
    // `verify`) on this same archive so the wrapped-FASTA layout this fixture
    // exists for is actually exercised by it, not only by the arithmetic above.
    qz_lib::compression::verify(&qz_lib::cli::VerifyConfig {
        input: arc,
        working_dir: tmp.path().to_path_buf(),
        num_threads: 4,
        fast: false,
    })
    .expect("deep verify must SUCCEED on this correct wrapped-FASTA archive");
}
