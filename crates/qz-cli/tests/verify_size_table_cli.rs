//! `qz verify` deep mode reconstructs every record and reports its byte length, and
//! the archive separately carries a ChunkDecodedSizes table saying what that length
//! should be. Nothing compared them, so a size-table defect stayed invisible until
//! someone ran --numa, where it became a hard failure with no output written.
//!
//! The bad-table fixture comes from the debug-only QZ_NUMA_FAKE_UNDERSIZE writer
//! hook, which subtracts 1 from the last chunk's row BEFORE the table is encoded and
//! CRC'd (compress_impl.rs:1318-1325). A real encoder produces it, so every checksum
//! is self-consistent — which is the whole point. Hand-patching the payload instead
//! would fail verify as CORRUPTION (the table's own inline CRC at frame[8..12]) and
//! the new check would never be reached.

use std::process::Command;

fn qz() -> Command {
    Command::new(env!("CARGO_BIN_EXE_qz"))
}

fn synth_fastq(path: &std::path::Path, n: usize) {
    use std::io::Write;
    let mut w = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    for i in 0..n {
        writeln!(w, "@r{i}\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII").unwrap();
    }
}

/// Compress a multi-chunk archive whose last ChunkDecodedSizes row is one byte short.
fn archive_with_a_bad_table(tmp: &std::path::Path) -> std::path::PathBuf {
    let fq = tmp.join("in.fastq");
    synth_fastq(&fq, 30_000);
    let cfg = tmp.join("cfg.json");
    std::fs::write(&cfg, br#"{"chunk_records": 10000}"#).unwrap();
    let arc = tmp.join("bad.qz");
    assert!(
        qz().args(["compress", "-i"]).arg(&fq).arg("-o").arg(&arc)
            .arg("-w").arg(tmp).arg("--config").arg(&cfg)
            .env("QZ_NO_BANNER", "1")
            .env("QZ_NUMA_FAKE_UNDERSIZE", "1")
            .status().unwrap().success(),
        "compress with the undersize hook must still succeed"
    );
    arc
}

#[cfg_attr(
    not(debug_assertions),
    ignore = "QZ_NUMA_FAKE_UNDERSIZE is #[cfg(debug_assertions)]; release compiles it out"
)]
#[test]
fn deep_verify_fails_when_the_table_disagrees_with_the_reconstruction() {
    let tmp = tempfile::tempdir().unwrap();
    let arc = archive_with_a_bad_table(tmp.path());

    let o = qz().args(["verify", "-i"]).arg(&arc).arg("-w").arg(tmp.path())
        .env("QZ_NO_BANNER", "1")
        .output().unwrap();

    assert!(
        !o.status.success(),
        "deep verify must FAIL on an archive whose table disagrees with its output"
    );
    let err = String::from_utf8_lossy(&o.stderr);
    // Assert on the SIZE-MISMATCH message specifically. Merely asserting that verify
    // errored would be satisfied by a corruption failure, and the test would pass
    // without the new check existing at all.
    assert!(
        err.contains("archive is internally inconsistent"),
        "must fail as an inconsistency, not as corruption: {err}"
    );
    // Pin the specific chunk index, not just the message shape. The undersize hook
    // shortens the LAST row (compress_impl.rs), and this fixture is a 3-chunk
    // archive (30,000 records / 10,000 per chunk), so that is chunk 2 — observed by
    // running this exact fixture and reading the error before pinning it. Without
    // the index a regression that named the WRONG chunk would still pass.
    assert!(
        err.contains("ChunkDecodedSizes says chunk 2"),
        "must name the offending chunk (chunk 2, the last of 3): {err}"
    );
}

#[cfg_attr(
    not(debug_assertions),
    ignore = "QZ_NUMA_FAKE_UNDERSIZE is #[cfg(debug_assertions)]; release compiles it out"
)]
#[test]
fn fast_verify_still_passes_on_the_same_archive() {
    // Fast verify never reconstructs the output, so it has no second number to
    // compare. It must keep passing. This exists because the natural over-fix is to
    // run the check in both modes, where fast mode would compare against zero.
    let tmp = tempfile::tempdir().unwrap();
    let arc = archive_with_a_bad_table(tmp.path());

    let o = qz().args(["verify", "-i"]).arg(&arc).arg("-w").arg(tmp.path())
        .arg("--fast")
        .env("QZ_NO_BANNER", "1")
        .output().unwrap();

    assert!(
        o.status.success(),
        "fast verify has no reconstruction to compare against and must still pass. \
         stderr: {}",
        String::from_utf8_lossy(&o.stderr)
    );
}

/// A CORRECT archive whose input ends without a final newline must PASS.
///
/// This is the test that decides whether the check is safe at all. `stage_one` sizes
/// every record with a FULL line ending, while decode emits the footer's short final
/// terminator on the last record. The writer closes that gap by subtracting
/// `nl_len - final_len` from the last chunk's row (compress_impl.rs:1307-1317).
/// Without that adjustment the new check would reject every correct archive ending
/// unterminated — a false failure, which is worse than the bug it catches.
#[test]
fn deep_verify_passes_on_a_correct_archive_that_ends_unterminated() {
    for (name, bytes) in [
        ("lf terminated", &b"@r0\nACGT\n+\nIIII\n@r1\nACGT\n+\nIIII\n"[..]),
        ("lf unterminated", &b"@r0\nACGT\n+\nIIII\n@r1\nACGT\n+\nIIII"[..]),
        ("crlf terminated", &b"@r0\r\nACGT\r\n+\r\nIIII\r\n@r1\r\nACGT\r\n+\r\nIIII\r\n"[..]),
        ("crlf unterminated", &b"@r0\r\nACGT\r\n+\r\nIIII\r\n@r1\r\nACGT\r\n+\r\nIIII"[..]),
        ("crlf half-terminated", &b"@r0\r\nACGT\r\n+\r\nIIII\r\n@r1\r\nACGT\r\n+\r\nIIII\r"[..]),
    ] {
        let tmp = tempfile::tempdir().unwrap();
        let fq = tmp.path().join("in.fastq");
        std::fs::write(&fq, bytes).unwrap();
        let arc = tmp.path().join("a.qz");
        assert!(
            qz().args(["compress", "-i"]).arg(&fq).arg("-o").arg(&arc)
                .arg("-w").arg(tmp.path())
                .env("QZ_NO_BANNER", "1")
                .status().unwrap().success(),
            "{name}: compress must succeed"
        );

        let o = qz().args(["verify", "-i"]).arg(&arc).arg("-w").arg(tmp.path())
            .env("QZ_NO_BANNER", "1")
            .output().unwrap();
        assert!(
            o.status.success(),
            "{name}: a CORRECT archive must pass the size cross-check. stderr: {}",
            String::from_utf8_lossy(&o.stderr)
        );

        // And the roundtrip must still be exact, so a table that agrees with a WRONG
        // reconstruction cannot satisfy this test.
        let rt = tmp.path().join("rt.fastq");
        assert!(
            qz().args(["decompress", "-i"]).arg(&arc).arg("-o").arg(&rt)
                .arg("-w").arg(tmp.path()).arg("-f")
                .env("QZ_NO_BANNER", "1")
                .status().unwrap().success(),
            "{name}: decompress must succeed"
        );
        assert_eq!(std::fs::read(&rt).unwrap(), bytes, "{name}: roundtrip must be exact");
    }

    // Every case above is a 2-record input at default chunking — a single-chunk
    // archive. The encoder's last-chunk EOF adjustment (which subtracts the
    // terminator shortfall from only the LAST chunk's row) is therefore never
    // exercised across a chunk boundary, which is exactly where the per-chunk row
    // check could disagree with the table by one byte on one row. Build a genuine
    // multi-chunk archive (30,000 records, `chunk_records: 10000` -> 3 chunks) whose
    // input ends unterminated, once with LF and once with CRLF line endings.
    fn synth_unterminated(n: usize, crlf: bool) -> Vec<u8> {
        let nl: &[u8] = if crlf { b"\r\n" } else { b"\n" };
        let mut out = Vec::new();
        for i in 0..n {
            out.extend_from_slice(format!("@r{i}").as_bytes());
            out.extend_from_slice(nl);
            out.extend_from_slice(b"ACGTACGTACGTACGTACGT");
            out.extend_from_slice(nl);
            out.extend_from_slice(b"+");
            out.extend_from_slice(nl);
            out.extend_from_slice(b"IIIIIIIIIIIIIIIIIIII");
            if i + 1 < n {
                out.extend_from_slice(nl);
            }
        }
        out
    }

    for (name, crlf) in [
        ("lf multi-chunk unterminated", false),
        ("crlf multi-chunk unterminated", true),
    ] {
        let bytes = synth_unterminated(30_000, crlf);
        let tmp = tempfile::tempdir().unwrap();
        let fq = tmp.path().join("in.fastq");
        std::fs::write(&fq, &bytes).unwrap();
        let cfg = tmp.path().join("cfg.json");
        std::fs::write(&cfg, br#"{"chunk_records": 10000}"#).unwrap();
        let arc = tmp.path().join("a.qz");
        assert!(
            qz().args(["compress", "-i"]).arg(&fq).arg("-o").arg(&arc)
                .arg("-w").arg(tmp.path()).arg("--config").arg(&cfg)
                .env("QZ_NO_BANNER", "1")
                .status().unwrap().success(),
            "{name}: compress must succeed"
        );

        let o = qz().args(["verify", "-i"]).arg(&arc).arg("-w").arg(tmp.path())
            .env("QZ_NO_BANNER", "1")
            .output().unwrap();
        assert!(
            o.status.success(),
            "{name}: a CORRECT multi-chunk archive must pass the size cross-check. \
             stderr: {}",
            String::from_utf8_lossy(&o.stderr)
        );

        // And the roundtrip must still be exact, so a table that agrees with a WRONG
        // reconstruction cannot satisfy this test.
        let rt = tmp.path().join("rt.fastq");
        assert!(
            qz().args(["decompress", "-i"]).arg(&arc).arg("-o").arg(&rt)
                .arg("-w").arg(tmp.path()).arg("-f")
                .env("QZ_NO_BANNER", "1")
                .status().unwrap().success(),
            "{name}: decompress must succeed"
        );
        assert_eq!(std::fs::read(&rt).unwrap(), bytes, "{name}: roundtrip must be exact");
    }
}

/// Compress the same input with QZ_FAKE_ROW_SHUFFLE: one byte moves from the last row
/// to the previous one, so the table's SUM is still exactly right and only the rows
/// are wrong. This archive PASSED the aggregate check that preceded this one.
fn archive_with_shuffled_rows(tmp: &std::path::Path) -> std::path::PathBuf {
    let fq = tmp.join("in.fastq");
    synth_fastq(&fq, 30_000);
    let cfg = tmp.join("cfg.json");
    std::fs::write(&cfg, br#"{"chunk_records": 10000}"#).unwrap();
    let arc = tmp.join("shuffled.qz");
    assert!(
        qz().args(["compress", "-i"]).arg(&fq).arg("-o").arg(&arc)
            .arg("-w").arg(tmp).arg("--config").arg(&cfg)
            .env("QZ_NO_BANNER", "1")
            .env("QZ_FAKE_ROW_SHUFFLE", "1")
            .status().unwrap().success(),
        "compress with the row-shuffle hook must still succeed"
    );
    arc
}

#[cfg_attr(
    not(debug_assertions),
    ignore = "QZ_FAKE_ROW_SHUFFLE is #[cfg(debug_assertions)]; release compiles it out"
)]
#[test]
fn deep_verify_rejects_a_table_whose_rows_are_wrong_but_whose_sum_is_right() {
    // THE test this change exists for. Under the aggregate check this archive passed:
    // its rows are [a, b+1, c-1] against a correct [a, b, c], and both sum the same.
    // A two-worker direct-write decode would pre-size the wrong region for two chunks.
    let tmp = tempfile::tempdir().unwrap();
    let arc = archive_with_shuffled_rows(tmp.path());

    let o = qz().args(["verify", "-i"]).arg(&arc).arg("-w").arg(tmp.path())
        .env("QZ_NO_BANNER", "1")
        .output().unwrap();

    assert!(
        !o.status.success(),
        "deep verify must reject a table whose rows are wrong even though its sum is right"
    );
    let err = String::from_utf8_lossy(&o.stderr);
    // Assert the PER-CHUNK message specifically. Asserting only that verify errored
    // would have been satisfied by the old aggregate check for the wrong reason on the
    // other fixture, and would stop gating the moment the message changed.
    assert!(
        err.contains("ChunkDecodedSizes says chunk 1"),
        "must name the FIRST mismatching chunk (chunk 1, which gained the byte): {err}"
    );
}

#[cfg_attr(
    not(debug_assertions),
    ignore = "QZ_FAKE_ROW_SHUFFLE is #[cfg(debug_assertions)]; release compiles it out"
)]
#[test]
fn fast_verify_still_passes_on_the_shuffled_archive() {
    // Fast verify never reconstructs the output, so it has no per-chunk figures to
    // compare. It must keep passing on an archive deep verify rejects.
    let tmp = tempfile::tempdir().unwrap();
    let arc = archive_with_shuffled_rows(tmp.path());

    let o = qz().args(["verify", "-i"]).arg(&arc).arg("-w").arg(tmp.path())
        .arg("--fast")
        .env("QZ_NO_BANNER", "1")
        .output().unwrap();

    assert!(
        o.status.success(),
        "fast verify has nothing to compare against and must still pass. stderr: {}",
        String::from_utf8_lossy(&o.stderr)
    );
}

#[cfg_attr(
    not(debug_assertions),
    ignore = "QZ_FAKE_OMIT_SIZE_TABLE is #[cfg(debug_assertions)]; release compiles it out"
)]
#[test]
fn deep_verify_passes_on_an_archive_with_no_size_table() {
    // A missing ChunkDecodedSizes block is LEGAL — validate_single_end_global_entries
    // never requires one. With no table there is nothing to compare against, so the
    // check must SKIP, not fail. Getting this wrong rejects a valid archive by its
    // entire decoded length, which is the failure mode this whole design exists to
    // avoid.
    //
    // Only the SIZE vector goes empty; per_chunk_reads stays populated. A test built
    // from an archive with no chunks at all would pass without exercising that
    // distinction, so this uses a real three-chunk archive.
    let tmp = tempfile::tempdir().unwrap();
    let fq = tmp.path().join("in.fastq");
    synth_fastq(&fq, 30_000);
    let cfg = tmp.path().join("cfg.json");
    std::fs::write(&cfg, br#"{"chunk_records": 10000}"#).unwrap();
    let arc = tmp.path().join("notable.qz");
    assert!(
        qz().args(["compress", "-i"]).arg(&fq).arg("-o").arg(&arc)
            .arg("-w").arg(tmp.path()).arg("--config").arg(&cfg)
            .env("QZ_NO_BANNER", "1")
            .env("QZ_FAKE_OMIT_SIZE_TABLE", "1")
            .status().unwrap().success(),
        "compress with the omit hook must succeed — the block is optional"
    );

    let o = qz().args(["verify", "-i"]).arg(&arc).arg("-w").arg(tmp.path())
        .env("QZ_NO_BANNER", "1")
        .output().unwrap();

    assert!(
        o.status.success(),
        "an archive with no size table has nothing to cross-check and must verify \
         clean. stderr: {}",
        String::from_utf8_lossy(&o.stderr)
    );
}

#[cfg_attr(
    not(debug_assertions),
    ignore = "QZ_FAKE_SHORT_SIZE_TABLE is #[cfg(debug_assertions)]; release compiles it out"
)]
#[test]
fn deep_verify_rejects_a_present_but_degenerate_size_table() {
    // Third shape, and the one that closes a strictness hole this branch opened. The
    // table can be CORRECT, ABSENT (legal, skips the check), or PRESENT AND
    // DEGENERATE — a span too short to hold even one row. The deleted
    // `read_decoded_sizes_table` bailed on a short frame; `read_chunk_layout_impl`
    // replaced it with `Some((off, len)) if len > 12`, so a 12-byte frame fell through
    // to the same arm as a genuinely absent table and SILENTLY DISABLED the row
    // cross-check — on exactly the input most likely to be forged.
    //
    // It must fail as a malformed table, NOT pass like the absent case above.
    let tmp = tempfile::tempdir().unwrap();
    let fq = tmp.path().join("in.fastq");
    synth_fastq(&fq, 30_000);
    let cfg = tmp.path().join("cfg.json");
    std::fs::write(&cfg, br#"{"chunk_records": 10000}"#).unwrap();
    let arc = tmp.path().join("short.qz");
    assert!(
        qz().args(["compress", "-i"]).arg(&fq).arg("-o").arg(&arc)
            .arg("-w").arg(tmp.path()).arg("--config").arg(&cfg)
            .env("QZ_NO_BANNER", "1")
            .env("QZ_FAKE_SHORT_SIZE_TABLE", "1")
            .status().unwrap().success(),
        "compress with the short-table hook must succeed — it only shortens the frame"
    );

    let o = qz().args(["verify", "-i"]).arg(&arc).arg("-w").arg(tmp.path())
        .env("QZ_NO_BANNER", "1")
        .output().unwrap();
    assert!(
        !o.status.success(),
        "deep verify must FAIL on a present-but-degenerate ChunkDecodedSizes span"
    );
    let err = String::from_utf8_lossy(&o.stderr);
    // Pin the specific message. Asserting only that verify errored would be satisfied
    // by any unrelated failure, and this test would pass with the bail removed.
    assert!(
        err.contains("ChunkDecodedSizes frame is 12 bytes"),
        "must name the degenerate frame and its length: {err}"
    );
}
