//! Smoke tests for the `bz` binary.
//!
//! BAM I/O end-to-end isn't covered here (synthesising a valid BAM in-test is
//! heavy); these focus on the CLI surface itself: --help, --version, exit
//! codes on missing input, and overwrite refusal without --force.

use assert_cmd::Command;
use predicates::prelude::*;
use std::fs;
use tempfile::TempDir;

fn bz() -> Command {
    Command::cargo_bin("bz").expect("bz binary not built")
}

#[test]
fn help_lists_all_subcommands() {
    bz().arg("--help").assert().success().stdout(
        predicate::str::contains("compress")
            .and(predicate::str::contains("decompress"))
            .and(predicate::str::contains("extract"))
            .and(predicate::str::contains("verify")),
    );
}

#[test]
fn version_prints_a_version_string() {
    bz().arg("--version")
        .assert()
        .success()
        .stdout(predicate::str::contains(env!("CARGO_PKG_VERSION")));
}

#[test]
fn missing_input_errors_out() {
    bz().args(["compress", "-i", "/nonexistent/path.bam", "-o", "/tmp/x.bz"])
        .assert()
        .failure();
}

#[test]
fn refuses_to_overwrite_compress_output_without_force() {
    let dir = TempDir::new().unwrap();
    let dummy_output = dir.path().join("existing.bz");
    fs::write(&dummy_output, b"placeholder").unwrap();

    // Even though compression itself can't proceed (no real BAM input),
    // the existence check fires *before* the library is invoked.
    let dummy_input = dir.path().join("dummy.bam");
    fs::write(&dummy_input, b"placeholder").unwrap();

    bz().args(["compress", "-i"])
        .arg(&dummy_input)
        .args(["-o"])
        .arg(&dummy_output)
        .args(["-w"])
        .arg(dir.path())
        .assert()
        .failure()
        .stderr(predicate::str::contains("already exists"));
}

#[test]
fn refuses_to_overwrite_extract_output_without_force() {
    let dir = TempDir::new().unwrap();
    let prefix = dir.path().join("sample");
    // Pre-create an _R1.qz to trigger the overwrite check.
    let r1 = dir.path().join("sample_R1.qz");
    fs::write(&r1, b"placeholder").unwrap();

    let dummy_input = dir.path().join("dummy.bam");
    fs::write(&dummy_input, b"placeholder").unwrap();

    bz().args(["extract", "-i"])
        .arg(&dummy_input)
        .args(["-o"])
        .arg(&prefix)
        .args(["-w"])
        .arg(dir.path())
        .assert()
        .failure()
        .stderr(predicate::str::contains("already exists"));
}

// ── `--gpu` control surface ────────────────────────────────────────────────────
//
// bz reaches the same BSC backend as qz, and the DEFAULT binary can now pick up a
// GPU at runtime through the optional plugin. bz's GPU default is OFF (the GPU is a
// measured compress regression for bz — many small BSC blocks serialising through
// one device), and that default plus its override must exist in every build, not
// only in `--features cuda` ones.

#[test]
fn gpu_flag_is_present_in_every_build() {
    bz().args(["compress", "--help"])
        .assert()
        .success()
        .stdout(predicate::str::contains("--gpu"));
    bz().args(["decompress", "--help"])
        .assert()
        .success()
        .stdout(predicate::str::contains("--gpu"));
}

/// bz's GPU default is OFF and the help must say so. Deliberately asserts the prose, not
/// a clap `[default: ...]` marker: the flag is an `Option` precisely so that "omitted" can
/// be told apart from an explicit `--gpu off`, which is what lets an exported `QZ_GPU`
/// survive. A clap default would erase that distinction.
#[test]
fn gpu_documents_its_off_default_for_bz() {
    bz().args(["compress", "--help"])
        .assert()
        .success()
        .stdout(predicate::str::contains("off (bz default)"));
}

/// In the portable build the plugin is decode-only, so `--gpu require` on COMPRESS can
/// never be satisfied and must say so, rather than passing (an unchecked guarantee) or
/// failing over a plugin it would not have used.
#[test]
#[cfg(not(feature = "cuda"))]
fn gpu_require_on_compress_reports_decode_only_build() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.bam");
    fs::write(&input, b"placeholder").unwrap();

    bz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(dir.path().join("out.bz"))
        .args(["-w"])
        .arg(dir.path())
        .args(["--gpu", "require"])
        .assert()
        .failure()
        .stderr(predicate::str::contains(
            "never uses the GPU for compression",
        ));
}

/// `--gpu require` must fail loudly rather than silently using the CPU. `QZ_GPU_PLUGIN=`
/// forces the no-backend state even on a host that has a plugin installed.
#[test]
#[cfg(not(feature = "cuda"))]
fn gpu_require_fails_loudly_when_no_backend_is_available() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.bam");
    fs::write(&input, b"placeholder").unwrap();

    bz().args(["decompress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(dir.path().join("out.bam"))
        .args(["-w"])
        .arg(dir.path())
        .args(["--gpu", "require"])
        .env("QZ_GPU_PLUGIN", "")
        .assert()
        .failure()
        .stderr(predicate::str::contains("--gpu require"));
}

#[test]
fn gpu_rejects_an_unknown_mode() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.bam");
    fs::write(&input, b"placeholder").unwrap();

    bz().args(["compress", "-i"])
        .arg(&input)
        .args(["-o"])
        .arg(dir.path().join("out.bz"))
        .args(["--gpu", "turbo"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("turbo"));
}
