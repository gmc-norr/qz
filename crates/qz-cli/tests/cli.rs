//! Smoke tests for the `qz` binary.
//!
//! These exercise the surface the user actually invokes — flag parsing, exit
//! codes, conflict detection, and output overwrite protection — none of which
//! the library-level integration tests cover.

use assert_cmd::Command;
use predicates::prelude::*;
use std::fs;
use tempfile::TempDir;

/// Returns a `Command` that invokes the compiled `qz` binary.
fn qz() -> Command {
    Command::cargo_bin("qz").expect("qz binary not built")
}

/// Standard 2-record FASTQ for quick roundtrips.
const TINY_FASTQ: &str = "@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nJJJJ\n";

#[test]
fn help_shows_subcommands() {
    qz().arg("--help")
        .assert()
        .success()
        .stdout(predicate::str::contains("compress").and(predicate::str::contains("decompress")));
}

#[test]
fn version_prints_a_version_string() {
    qz().arg("--version")
        .assert()
        .success()
        .stdout(predicate::str::contains(env!("CARGO_PKG_VERSION")));
}

#[test]
fn missing_input_errors_with_helpful_message() {
    qz().args([
        "compress",
        "-i",
        "/nonexistent/path.fastq",
        "-o",
        "/tmp/out.qz",
    ])
    .assert()
    .failure()
    .stderr(predicate::str::contains("Failed to open file"));
}

#[test]
fn refuses_to_overwrite_without_force() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let output = dir.path().join("out.qz");
    fs::write(&input, TINY_FASTQ).unwrap();

    // First compress: succeeds.
    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&output)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    // Second compress to same output without --force: must fail.
    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&output)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("already exists"));

    // With --force: succeeds again.
    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&output)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1", "--force"])
        .assert()
        .success();
}

#[test]
fn fasta_and_lossy_quality_conflict() {
    // --fasta means input has no quality data; a lossy --quality-mode is then
    // nonsensical and must be rejected at flag-parse time.
    qz().args([
        "compress",
        "--fasta",
        "--quality-mode",
        "discard",
        "-i",
        "/tmp/dummy.fastq",
        "-o",
        "/tmp/dummy.qz",
    ])
    .assert()
    .failure()
    .stderr(predicate::str::contains("--fasta is incompatible"));
}

#[test]
fn to_fasta_and_quality_mode_conflict() {
    qz().args([
        "compress",
        "--to-fasta",
        "--quality-mode",
        "illumina-bin",
        "-i",
        "/tmp/dummy.fastq",
        "-o",
        "/tmp/dummy.qz",
    ])
    .assert()
    .failure()
    .stderr(predicate::str::contains("--to-fasta is incompatible"));
}

/// `--no-quality` is kept as an alias so existing invocations keep working; it must
/// reach the same flag, not be silently ignored as an unknown argument.
#[test]
fn no_quality_alias_still_reaches_to_fasta() {
    qz().args([
        "compress",
        "--no-quality",
        "--quality-mode",
        "illumina-bin",
        "-i",
        "/tmp/dummy.fastq",
        "-o",
        "/tmp/dummy.qz",
    ])
    .assert()
    .failure()
    .stderr(predicate::str::contains("--to-fasta is incompatible"));
}

#[test]
fn end_to_end_compress_decompress_roundtrip() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let archive = dir.path().join("out.qz");
    let restored = dir.path().join("restored.fastq");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    qz().args(["decompress", "-i"])
        .arg(&archive)
        .args(["-o"])
        .arg(&restored)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    let original_bytes = fs::read(&input).unwrap();
    let restored_bytes = fs::read(&restored).unwrap();
    assert_eq!(
        original_bytes, restored_bytes,
        "decompressed bytes must match original"
    );
}

#[test]
fn decompress_from_stdin_roundtrips() {
    // Regression: the v5 archive_type probe must short-circuit stdin (`-i -`) to
    // None so dispatch falls through to the single-end stdin-spool path. Without
    // the guard, `File::open("-")` aborted stdin decode with a file-not-found error.
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let archive = dir.path().join("out.qz");
    let restored = dir.path().join("restored.fastq");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    let archive_bytes = fs::read(&archive).unwrap();
    qz().args(["decompress", "-i", "-", "-o"])
        .arg(&restored)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .write_stdin(archive_bytes)
        .assert()
        .success();

    assert_eq!(
        fs::read(&input).unwrap(),
        fs::read(&restored).unwrap(),
        "stdin-decompressed bytes must match original"
    );
}

#[test]
fn verify_from_stdin_reports_ok() {
    // Sibling of `decompress_from_stdin_roundtrips`, for the other stdin entry
    // point. `verify` classifies the archive the same way `decompress` does, so the
    // stdin short-circuit that answers "not a v5 archive by path" has to hold for
    // both -- without it, classification tries `File::open("-")` and aborts a
    // verify that has a perfectly good archive on its stdin.
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let archive = dir.path().join("out.qz");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    qz().args(["verify", "-i", "-", "-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .write_stdin(fs::read(&archive).unwrap())
        .assert()
        .success()
        .stderr(predicate::str::contains("Status:      OK"));
}

#[test]
fn verify_reports_ok_for_valid_archive() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let archive = dir.path().join("out.qz");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    qz().args(["verify", "-i"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success()
        .stderr(predicate::str::contains("Status:      OK"));
}

#[test]
fn decompress_rejects_out_of_range_gzip_level() {
    // clap range-validates --gzip-level, so an out-of-range value is rejected
    // at parse time rather than passing through to the deflate backend (where
    // it would fail with a confusing low-level error).
    qz().args([
        "decompress",
        "-i",
        "nonexistent.qz",
        "-o",
        "out.fastq",
        "--gzip-level",
        "99",
    ])
    .assert()
    .failure()
    .stderr(predicate::str::contains("0..=9"));
}

#[test]
fn fast_flag_roundtrips() {
    // `qz compress --fast` (static QLFC coder) must still produce a
    // byte-exact round-trip.
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let archive = dir.path().join("out.qz");
    let restored = dir.path().join("restored.fastq");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1", "--fast"])
        .assert()
        .success();

    qz().args(["decompress", "-i"])
        .arg(&archive)
        .args(["-o"])
        .arg(&restored)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    assert_eq!(
        fs::read(&input).unwrap(),
        fs::read(&restored).unwrap(),
        "--fast decompressed bytes must match original"
    );
}

// ── `--gpu` control surface ────────────────────────────────────────────────────
//
// The GPU BWT backend is reachable from the DEFAULT (non-`cuda`) binary via the
// optional `libqz_gpu.so` plugin, so the flag that governs it must exist in every
// build — not only in `--features cuda` ones. These tests pin that down, plus the
// `QZ_GPU_PLUGIN=` escape hatch that makes the no-backend path testable on a host
// that does have a plugin installed.

#[test]
fn gpu_flag_is_present_in_every_build() {
    qz().args(["compress", "--help"])
        .assert()
        .success()
        .stdout(predicate::str::contains("--gpu"));
    qz().args(["decompress", "--help"])
        .assert()
        .success()
        .stdout(predicate::str::contains("--gpu"));
}

#[test]
fn gpu_off_is_accepted_and_roundtrips() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let archive = dir.path().join("out.qz");
    let restored = dir.path().join("back.fastq");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1", "--gpu", "off"])
        .assert()
        .success();

    qz().args(["decompress", "-i"])
        .arg(&archive)
        .args(["-o"])
        .arg(&restored)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1", "--gpu", "off"])
        .assert()
        .success();

    assert_eq!(
        fs::read(&input).unwrap(),
        fs::read(&restored).unwrap(),
        "--gpu off must not change the archive contract"
    );
}

#[test]
fn gpu_rejects_an_unknown_mode() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(dir.path().join("out.qz"))
        .args(["--gpu", "turbo"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("turbo"));
}

/// TEETH: proves `apply_gpu_mode` is actually WIRED on the decompress path.
///
/// `gpu_off_is_accepted_and_roundtrips` cannot do this — the GPU gate is documented as
/// never changing archive bytes, so comparing the restored FASTQ passes identically
/// whether `--gpu` works, is inverted, or is a no-op. `require` is the only mode with an
/// observable effect, and `QZ_GPU_PLUGIN=` forces the no-backend state even on a GPU box.
/// Deleting the `apply_gpu_mode` call in the Decompress arm makes this test fail.
#[test]
#[cfg(not(feature = "cuda"))]
fn gpu_require_is_wired_on_decompress_and_verify() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let archive = dir.path().join("out.qz");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    qz().args(["decompress", "-i"])
        .arg(&archive)
        .args(["-o"])
        .arg(dir.path().join("back.fastq"))
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1", "--gpu", "require"])
        .env("QZ_GPU_PLUGIN", "")
        .assert()
        .failure()
        .stderr(predicate::str::contains("--gpu require"));

    // Deep verify runs the same BSC decode, so it must enforce `require` too.
    qz().args(["verify", "-i"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1", "--gpu", "require"])
        .env("QZ_GPU_PLUGIN", "")
        .assert()
        .failure()
        .stderr(predicate::str::contains("--gpu require"));
}

/// In the portable build the plugin is decode-only, so `--gpu require` on COMPRESS can
/// never be satisfied — it must say so plainly instead of passing (a guarantee it did not
/// check) or failing for the wrong reason (a missing plugin it would not have used).
#[test]
#[cfg(not(feature = "cuda"))]
fn gpu_require_on_compress_reports_decode_only_build() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(dir.path().join("out.qz"))
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1", "--gpu", "require"])
        .assert()
        .failure()
        .stderr(predicate::str::contains(
            "never uses the GPU for compression",
        ));
}

/// `--gpu require` must fail loud rather than silently falling back to the CPU.
/// `QZ_GPU_PLUGIN=` (set-but-empty) means "explicitly no plugin", which forces the
/// no-backend state even on this GPU box; in a `cuda` build the statically linked
/// libcubwt is still there, so only assert the portable-build behaviour.
#[test]
#[cfg(not(feature = "cuda"))]
fn gpu_require_fails_loudly_when_no_backend_is_available() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(dir.path().join("out.qz"))
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1", "--gpu", "require"])
        .env("QZ_GPU_PLUGIN", "")
        .assert()
        .failure()
        .stderr(predicate::str::contains("--gpu require"));
}

/// The no-plugin diagnostic must name the actual fix — the missing plugin — not just
/// "no GPU". Exercised on decompress, where a plugin genuinely would have been used.
#[test]
#[cfg(not(feature = "cuda"))]
fn gpu_require_names_the_missing_plugin() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let archive = dir.path().join("out.qz");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    qz().args(["decompress", "-i"])
        .arg(&archive)
        .args(["-o"])
        .arg(dir.path().join("b.fastq"))
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1", "--gpu", "require"])
        .env("QZ_GPU_PLUGIN", "")
        .assert()
        .failure()
        .stderr(
            predicate::str::contains("plugin").and(predicate::str::contains("build-gpu-plugin.sh")),
        );
}

/// `verify` runs the full BSC decode, which is exactly where the GPU inverse BWT pays
/// off, so it carries `--gpu` too — and `--fast` (no BSC at all) must still accept it.
#[test]
fn verify_accepts_gpu_flag() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    let archive = dir.path().join("out.qz");
    fs::write(&input, TINY_FASTQ).unwrap();

    qz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(&archive)
        .args(["-w"])
        .arg(dir.path())
        .args(["-t", "1"])
        .assert()
        .success();

    for extra in [vec!["--gpu", "off"], vec!["--fast", "--gpu", "off"]] {
        qz().args(["verify", "-i"])
            .arg(&archive)
            .args(["-w"])
            .arg(dir.path())
            .args(["-t", "1"])
            .args(&extra)
            .assert()
            .success();
    }
}
