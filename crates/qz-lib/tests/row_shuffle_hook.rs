//! `QZ_FAKE_ROW_SHUFFLE` produces a table whose ROWS are wrong but whose SUM is
//! correct — the one archive shape that a row-by-row size check rejects and an
//! aggregate check accepts.
//!
//! It has to be a writer hook rather than a patched payload: the ChunkDecodedSizes
//! table carries its own inline CRC at `frame[8..12]`, so editing the payload after
//! the fact makes verify fail as CORRUPTION and the check under test never runs. A
//! real encoder computing every checksum over deliberately wrong numbers is the only
//! way to get a self-consistent bad archive.
//!
//! This mirrors `QZ_NUMA_FAKE_UNDERSIZE`, which sits beside it and shortens the last
//! row (changing the sum). Both are `#[cfg(debug_assertions)]`.

use qz_lib::cli::CompressConfig;
use std::sync::Mutex;

/// Serialises the env-var window. `set_var` is process-global, so a concurrent
/// test's compress would otherwise observe the leaked hook and emit a bad table.
/// Poison-tolerant: a panicking test still leaves the lock usable.
static ENV_LOCK: Mutex<()> = Mutex::new(());

fn compress_with(
    fq: &std::path::Path,
    arc: &std::path::Path,
    chunk_records: usize,
    env: Option<&str>,
) {
    let _g = ENV_LOCK.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(k) = env {
        unsafe { std::env::set_var(k, "1") };
    }
    let mut cfg = CompressConfig {
        input: vec![fq.to_path_buf()],
        output: arc.to_path_buf(),
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = chunk_records;
    let res = qz_lib::compression::compress(&cfg);
    if let Some(k) = env {
        unsafe { std::env::remove_var(k) };
    }
    res.unwrap();
}

fn synth_fastq(path: &std::path::Path, n: usize) {
    use std::io::Write;
    let mut w = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    for i in 0..n {
        writeln!(w, "@r{i}\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII").unwrap();
    }
}

#[cfg_attr(
    not(debug_assertions),
    ignore = "QZ_FAKE_ROW_SHUFFLE is #[cfg(debug_assertions)]; release compiles it out"
)]
#[test]
fn row_shuffle_preserves_the_sum_and_changes_the_rows() {
    let tmp = tempfile::tempdir().unwrap();
    let fq = tmp.path().join("in.fastq");
    synth_fastq(&fq, 30_000);

    let good = tmp.path().join("good.qz");
    compress_with(&fq, &good, 10_000, None);
    let bad = tmp.path().join("bad.qz");
    compress_with(&fq, &bad, 10_000, Some("QZ_FAKE_ROW_SHUFFLE"));

    let g = qz_lib::compression::read_chunk_layout(&good).unwrap();
    let b = qz_lib::compression::read_chunk_layout(&bad).unwrap();

    assert_eq!(g.num_chunks, 3, "fixture must produce three chunks");
    assert_eq!(b.num_chunks, 3);

    let gs: u64 = g.per_chunk_decoded_bytes.iter().sum();
    let bs: u64 = b.per_chunk_decoded_bytes.iter().sum();
    assert_eq!(
        gs, bs,
        "the hook must NOT change the total — that is the whole point; an aggregate \
         check must be unable to tell these apart"
    );
    assert_ne!(
        g.per_chunk_decoded_bytes, b.per_chunk_decoded_bytes,
        "the hook must change the ROWS, or there is nothing for a row check to catch"
    );

    // Exactly one byte moved from the last row to the one before it.
    assert_eq!(b.per_chunk_decoded_bytes[2], g.per_chunk_decoded_bytes[2] - 1);
    assert_eq!(b.per_chunk_decoded_bytes[1], g.per_chunk_decoded_bytes[1] + 1);
    assert_eq!(b.per_chunk_decoded_bytes[0], g.per_chunk_decoded_bytes[0]);

    // And the archive is fully self-consistent: `read_chunk_layout` CRC-checks the
    // table frame, so reaching this line at all proves a real encoder signed it.
}

#[cfg_attr(
    not(debug_assertions),
    ignore = "QZ_FAKE_OMIT_SIZE_TABLE is #[cfg(debug_assertions)]; release compiles it out"
)]
#[test]
fn omit_size_table_produces_a_valid_archive_with_no_table() {
    // The decoder treats a missing ChunkDecodedSizes block as LEGAL, but the encoder
    // always writes one — so that branch has had no reachable fixture and has been
    // untested since the cross-check landed. This hook is the fixture.
    let tmp = tempfile::tempdir().unwrap();
    let fq = tmp.path().join("in.fastq");
    synth_fastq(&fq, 30_000);

    let arc = tmp.path().join("notable.qz");
    compress_with(&fq, &arc, 10_000, Some("QZ_FAKE_OMIT_SIZE_TABLE"));

    let l = qz_lib::compression::read_chunk_layout(&arc).unwrap();
    assert!(
        l.per_chunk_decoded_bytes.is_empty(),
        "the size vector must be EMPTY — that is what the hook omits"
    );
    assert_eq!(
        l.per_chunk_reads,
        vec![10_000, 10_000, 10_000],
        "read counts come from the directory entries and must still be present; only \
         the SIZE vector goes away, and every consumer keys off that distinction"
    );

    // And the archive still decodes. Omitting an optional block must not corrupt it.
    let out = tmp.path().join("rt.fastq");
    qz_lib::compression::decompress(&qz_lib::cli::DecompressConfig {
        input: arc.clone(),
        output: vec![out.clone()],
        working_dir: tmp.path().to_path_buf(),
        num_threads: 4,
        gzipped: false,
        gzip_level: 6,
        force: true,
    })
    .unwrap();
    assert_eq!(std::fs::read(&out).unwrap(), std::fs::read(&fq).unwrap());
}
