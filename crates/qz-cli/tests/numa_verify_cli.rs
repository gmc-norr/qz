//! NUMA-sharded `qz verify` E2E via the debug-only `QZ_NUMA_FORCE_WORKERS` hook.
//!
//! A sharded verify writes no output, so there is nothing to diff byte-for-byte. Its
//! ONLY observable is a 32-bit number that a broken shard plan would still produce --
//! plausibly, and wrongly. These tests therefore pin two things: that the sharded
//! checksum equals the in-process one on a real archive (with proof the shard actually
//! happened), and that a worker returning an empty-but-well-formed digest FAILS instead
//! of folding in as the identity element.

use std::path::{Path, PathBuf};
use std::process::Command;

fn qz() -> Command {
    Command::new(env!("CARGO_BIN_EXE_qz"))
}

fn run(args: &[&str], env: &[(&str, &str)]) -> std::process::Output {
    let mut c = qz();
    c.args(args).env("QZ_NO_BANNER", "1");
    for (k, v) in env {
        c.env(k, v);
    }
    c.output().unwrap()
}

/// Deterministic low-repeat ACGT so reads seed reliably against the mapper.
fn ref_seq(n: usize, seed: u64) -> Vec<u8> {
    let mut x = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        v.push(b"ACGT"[((x >> 33) & 3) as usize]);
    }
    v
}

/// Build a MULTI-CHUNK paired-reference archive (`archive_type` 2) — the only type with
/// a range-scoped deep verify. `chunk_records` is lowered through the `--config` JSON so
/// there are enough chunks to hand every worker a non-empty range.
fn compress_paired_reference(dir: &Path, pairs: usize, chunk_records: u64) -> PathBuf {
    let r = ref_seq(4000, 11);
    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">c\n{}\n", std::str::from_utf8(&r).unwrap())).unwrap();

    let comp = |b: u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    let (mut s1, mut s2) = (String::new(), String::new());
    let mut rng = 0xfeed_face_dead_beefu64;
    let mut next = || {
        rng = rng
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (rng >> 33) as usize
    };
    for i in 0..pairs {
        let rlen = 100 + (next() % 21);
        let (a, b) = if i >= pairs - 2 {
            // A couple of unmappable reads so the fallback (verbatim) path is exercised
            // inside at least one shard, not just the reference-diff path.
            (ref_seq(rlen, 7000 + i as u64), ref_seq(rlen, 8000 + i as u64))
        } else {
            let insert = 250usize;
            let st = next() % (r.len() - (insert + rlen) + 1);
            let a = r[st..st + rlen].to_vec();
            let b: Vec<u8> = r[st + insert..st + insert + rlen]
                .iter()
                .rev()
                .map(|&x| comp(x))
                .collect();
            (a, b)
        };
        let q = "I".repeat(rlen);
        s1.push_str(&format!("@p_{i}/1\n{}\n+\n{q}\n", std::str::from_utf8(&a).unwrap()));
        s2.push_str(&format!("@p_{i}/2\n{}\n+\n{q}\n", std::str::from_utf8(&b).unwrap()));
    }
    let (f1, f2) = (dir.join("r1.fastq"), dir.join("r2.fastq"));
    std::fs::write(&f1, &s1).unwrap();
    std::fs::write(&f2, &s2).unwrap();

    let cfg = dir.join("cfg.json");
    std::fs::write(&cfg, format!(r#"{{"chunk_records": {chunk_records}}}"#)).unwrap();

    let arc = dir.join("refp.qz");
    let o = run(
        &[
            "compress", "-i", f1.to_str().unwrap(), "-i", f2.to_str().unwrap(),
            "--reference", fa.to_str().unwrap(), "--build-index",
            "-o", arc.to_str().unwrap(), "-w", dir.to_str().unwrap(),
            "--config", cfg.to_str().unwrap(), "-f",
        ],
        &[],
    );
    assert!(o.status.success(), "reference compress failed: {}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(
        std::fs::read(&arc).unwrap()[3],
        2,
        "fixture must be a PAIRED REFERENCE archive (type 2); nothing else is sharded"
    );
    arc
}

/// Pull the lines a verify prints that depend on the checksum fold.
fn digest_lines(stderr: &str) -> Vec<String> {
    stderr
        .lines()
        .filter(|l| {
            l.starts_with("R1 CRC32:")
                || l.starts_with("R2 CRC32:")
                || l.starts_with("FASTQ size:")
                || l.starts_with("Reads:")
        })
        .map(|l| l.trim().to_string())
        .collect()
}

fn verify(arc: &Path, wd: &Path, numa: &str, env: &[(&str, &str)]) -> std::process::Output {
    run(
        &["verify", "-i", arc.to_str().unwrap(), "-w", wd.to_str().unwrap(), "--numa", numa],
        env,
    )
}

// The forced-shard hook is `#[cfg(debug_assertions)]`-gated (a release binary must never
// honour test env vars), so in release these would silently verify in-process and assert
// nothing. Skipped rather than compiled out, so the reason shows up in the test output.

#[cfg_attr(not(debug_assertions), ignore = "forced-shard verify hook is debug-only; release compiles it out")]
#[test]
fn sharded_verify_reports_the_same_checksum_as_in_process() {
    let td = tempfile::TempDir::new().unwrap();
    let d = td.path();
    let arc = compress_paired_reference(d, 600, 150); // 4 chunks

    let base = verify(&arc, d, "off", &[]);
    assert!(base.status.success(), "in-process verify failed: {}", String::from_utf8_lossy(&base.stderr));
    let expected = digest_lines(&String::from_utf8_lossy(&base.stderr));
    assert_eq!(expected.len(), 4, "verify must print Reads/R1/R2/FASTQ size: {expected:?}");

    let spawn_log = d.join("spawned.txt");
    let sharded = verify(
        &arc,
        d,
        "auto",
        &[
            ("QZ_NUMA_FORCE_WORKERS", "3"),
            ("QZ_NUMA_SPAWN_LOG", spawn_log.to_str().unwrap()),
        ],
    );
    assert!(sharded.status.success(), "sharded verify failed: {}", String::from_utf8_lossy(&sharded.stderr));

    // Anti-vacuity: without this the test would pass just as happily if `--numa auto`
    // had quietly fallen back to the very in-process verify it is being compared to.
    assert_eq!(
        std::fs::read_to_string(&spawn_log).unwrap().trim(),
        "3",
        "the comparison is meaningless unless 3 worker processes actually ran"
    );

    assert_eq!(
        digest_lines(&String::from_utf8_lossy(&sharded.stderr)),
        expected,
        "a 3-way sharded verify must report the identical whole-archive checksum"
    );

    let leftover: Vec<_> = std::fs::read_dir(d)
        .unwrap()
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().into_string().unwrap())
        .filter(|n| n.starts_with(".qz_numa"))
        .collect();
    assert!(leftover.is_empty(), "no verify temp dirs should remain: {leftover:?}");
}

/// The failure mode the plumbing cannot see. `QZ_VERIFY_EMPTY_DIGEST` makes every worker
/// exit 0 having reported a well-formed digest of ZERO bytes with CRC 0 — which is
/// exactly `crc32_combine`'s identity element, so the fold accepts it without complaint
/// and would report a confident checksum over an archive it never read.
///
/// What must catch it is the driver's cross-check of the folded byte totals against the
/// archive's own compress-time `ChunkDecodedSizes` table.
#[cfg_attr(not(debug_assertions), ignore = "forced-shard verify hook is debug-only; release compiles it out")]
#[test]
fn a_shard_that_verifies_nothing_fails_instead_of_reporting_a_plausible_crc() {
    let td = tempfile::TempDir::new().unwrap();
    let d = td.path();
    let arc = compress_paired_reference(d, 600, 150);

    let o = verify(
        &arc,
        d,
        "auto",
        &[("QZ_NUMA_FORCE_WORKERS", "3"), ("QZ_VERIFY_EMPTY_DIGEST", "1")],
    );
    assert!(
        !o.status.success(),
        "a verify whose shards covered NOTHING must fail, not report a checksum"
    );
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("size table"),
        "the failure must name the coverage cross-check that caught it, got: {err}"
    );
    assert!(
        !err.contains("R1 CRC32:"),
        "no checksum may be printed for an archive the shards never read: {err}"
    );
}

/// `--fast` has no range primitive and no fold; `--numa` must leave it alone and still
/// verify correctly rather than erroring or silently reporting a deep CRC.
#[test]
fn fast_verify_ignores_numa_and_still_succeeds() {
    let td = tempfile::TempDir::new().unwrap();
    let d = td.path();
    let arc = compress_paired_reference(d, 200, 100);
    let o = run(
        &["verify", "-i", arc.to_str().unwrap(), "-w", d.to_str().unwrap(), "--fast", "--numa", "2"],
        &[],
    );
    assert!(o.status.success(), "--fast --numa 2 failed: {}", String::from_utf8_lossy(&o.stderr));
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(err.contains("fast (per-block CRC32 only)"), "must stay in fast mode: {err}");
}

/// A non-reference archive has no range-scoped deep verify. `--numa N` must still verify
/// it (correctly, in-process) rather than failing a script that sweeps mixed archives.
#[test]
fn explicit_numa_on_a_non_reference_archive_still_verifies() {
    let td = tempfile::TempDir::new().unwrap();
    let d = td.path();
    let fq = d.join("in.fastq");
    let mut s = String::new();
    for i in 0..2000 {
        s.push_str(&format!("@r{i}\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n"));
    }
    std::fs::write(&fq, s).unwrap();
    let arc = d.join("se.qz");
    assert!(run(&["compress", "-i", fq.to_str().unwrap(), "-o", arc.to_str().unwrap(),
                  "-w", d.to_str().unwrap(), "-f"], &[]).status.success());

    let o = verify(&arc, d, "4", &[]);
    assert!(
        o.status.success(),
        "--numa 4 on a single-end archive must verify in-process, not fail: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(String::from_utf8_lossy(&o.stderr).contains("CRC32:"));
}
