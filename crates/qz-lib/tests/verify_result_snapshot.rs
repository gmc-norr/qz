//! Slice D baseline: what `qz verify --fast` REPORTS, per mode.
//!
//! The fast-verify merge must change nothing observable. These expectations are
//! captured before the walker exists and must still hold after it lands.
//!
//! `elapsed_secs` is deliberately NOT compared: it is wall-clock and differs
//! between two runs of the same unchanged binary. Do not derive `PartialEq` on
//! `VerifyResult` and compare wholesale.
use qz_lib::cli::{ClusterOptions, CompressConfig, ReferenceOptions, VerifyConfig};
use qz_lib::compression::VerifyResult;
use std::fs;
use std::path::{Path, PathBuf};
use tempfile::TempDir;
mod common;
use common::{write_fastq, write_pair_fastq, write_reference_and_reads};

/// The twelve deterministic fields of `VerifyResult`, as strings so a mismatch
/// prints readably.
fn deterministic_fields(v: &VerifyResult) -> Vec<(&'static str, String)> {
    vec![
        ("num_reads", format!("{}", v.num_reads)),
        ("encoding_type", format!("{}", v.encoding_type)),
        ("header_compressor", format!("{:?}", v.header_compressor)),
        ("quality_compressor", format!("{:?}", v.quality_compressor)),
        ("headers_compressed_len", format!("{}", v.headers_compressed_len)),
        ("sequences_compressed_len", format!("{}", v.sequences_compressed_len)),
        ("qualities_compressed_len", format!("{}", v.qualities_compressed_len)),
        ("crc32", format!("{:08x}", v.crc32)),
        ("r2_crc32", format!("{:?}", v.r2_crc32)),
        ("total_bytes", format!("{}", v.total_bytes)),
        ("blocks_verified", format!("{}", v.blocks_verified)),
        ("mode", format!("{:?}", v.mode)),
    ]
}

/// Compare two results field by field, skipping `elapsed_secs`.
fn assert_same_report(label: &str, before: &VerifyResult, after: &VerifyResult) {
    for ((n1, a), (_, b)) in deterministic_fields(before).iter().zip(deterministic_fields(after)) {
        assert_eq!(*a, b, "{label}: field `{n1}` moved ({a} -> {b})");
    }
}

/// Compare a live `VerifyResult` against the hardcoded expectation table for
/// `label`. Unlike `assert_same_report` (run-to-run, so a uniformly-applied
/// change to both runs is invisible to it), this checks against numbers
/// captured as DATA and committed in `expected()` below, so it catches a
/// change even when it is applied consistently.
fn assert_verify_result_matches(label: &str, got: &VerifyResult, want: &[(&'static str, String)]) {
    let got_fields = deterministic_fields(got);
    assert_eq!(
        got_fields.len(),
        want.len(),
        "{label}: field count changed ({} -> {}) -- deterministic_fields() and expected() disagree",
        want.len(),
        got_fields.len()
    );
    for ((n1, a), (n2, b)) in got_fields.iter().zip(want.iter()) {
        assert_eq!(n1, n2, "{label}: field order/name changed ({n1} -> {n2})");
        assert_eq!(a, b, "{label}: field `{n1}` moved ({b} -> {a})");
    }
}

/// Captured 2026-09-08 on the pre-merge tree (two independent `cargo nextest`
/// process invocations agreed byte-for-byte; see task-7-report.md for how).
/// These are the numbers Slice D must not move. If a legitimate ENCODER change
/// moves them, update them in the same commit as that change and say so; never
/// update them to make a merge pass.
fn expected(label: &str) -> Vec<(&'static str, String)> {
    let rows: &[(&'static str, &'static str)] = match label {
        "paired" => &[
            ("num_reads", "800"),
            ("encoding_type", "240"),
            ("header_compressor", "Columnar"),
            ("quality_compressor", "Auto"),
            ("headers_compressed_len", "182"),
            ("sequences_compressed_len", "176"),
            ("qualities_compressed_len", "2240"),
            ("crc32", "00000000"),
            ("r2_crc32", "None"),
            ("total_bytes", "2598"),
            ("blocks_verified", "6"),
            ("mode", "Fast"),
        ],
        "cluster_paired" => &[
            ("num_reads", "400"),
            ("encoding_type", "11"),
            ("header_compressor", "Columnar"),
            ("quality_compressor", "Fqzcomp"),
            ("headers_compressed_len", "0"),
            ("sequences_compressed_len", "0"),
            ("qualities_compressed_len", "0"),
            ("crc32", "00000000"),
            ("r2_crc32", "None"),
            ("total_bytes", "7802"),
            ("blocks_verified", "9"),
            ("mode", "Fast"),
        ],
        "reference_single" => &[
            ("num_reads", "500"),
            ("encoding_type", "242"),
            ("header_compressor", "Columnar"),
            ("quality_compressor", "Auto"),
            ("headers_compressed_len", "0"),
            ("sequences_compressed_len", "0"),
            ("qualities_compressed_len", "0"),
            ("crc32", "00000000"),
            ("r2_crc32", "None"),
            ("total_bytes", "7140"),
            ("blocks_verified", "14"),
            ("mode", "Fast"),
        ],
        "reference_paired" => &[
            ("num_reads", "1000"),
            ("encoding_type", "242"),
            ("header_compressor", "Columnar"),
            ("quality_compressor", "Auto"),
            ("headers_compressed_len", "0"),
            ("sequences_compressed_len", "0"),
            ("qualities_compressed_len", "0"),
            ("crc32", "00000000"),
            ("r2_crc32", "None"),
            ("total_bytes", "7682"),
            ("blocks_verified", "23"),
            ("mode", "Fast"),
        ],
        "single_end" => &[
            ("num_reads", "400"),
            ("encoding_type", "0"),
            ("header_compressor", "Columnar"),
            ("quality_compressor", "Bsc"),
            ("headers_compressed_len", "89"),
            ("sequences_compressed_len", "74"),
            ("qualities_compressed_len", "1086"),
            ("crc32", "00000000"),
            ("r2_crc32", "None"),
            ("total_bytes", "1262"),
            ("blocks_verified", "4"),
            ("mode", "Fast"),
        ],
        _ => panic!("no expectation captured for {label}"),
    };
    rows.iter().map(|(k, v)| (*k, v.to_string())).collect()
}

fn verify_fast_of(arc: &Path, work: &Path) -> VerifyResult {
    let vc = VerifyConfig {
        input: arc.to_path_buf(),
        working_dir: work.to_path_buf(),
        num_threads: 1,
        fast: true,
    };
    qz_lib::compression::verify(&vc).expect("fast verify")
}

fn compress(cfg: CompressConfig) -> PathBuf {
    let out = cfg.output.clone();
    qz_lib::compression::compress(&cfg).expect("compress");
    out
}

/// Build one archive per mergeable mode and assert `verify --fast` reports the
/// SAME deterministic fields on two consecutive runs.
///
/// Two runs of an unchanged binary is the honest form of this test: it pins the
/// report as a function of the archive, proves the fields are deterministic
/// (which `elapsed_secs` is not), and does not bake in magic numbers that a
/// legitimate encoder change would invalidate. The merge must keep it green.
#[test]
fn fast_verify_report_is_stable_per_mode() {
    let td = TempDir::new().unwrap();

    // --- paired ---
    let (r1, r2) = (td.path().join("p1.fastq"), td.path().join("p2.fastq"));
    write_pair_fastq(&r1, &r2, 400, 60);
    let paired = compress(CompressConfig {
        input: vec![r1.clone(), r2.clone()],
        output: td.path().join("paired.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    });

    // --- cluster paired ---
    let cluster = compress(CompressConfig {
        input: vec![r1, r2],
        output: td.path().join("cluster.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        cluster: Some(ClusterOptions::default()),
        force: true,
        ..CompressConfig::default()
    });

    // --- reference single + reference paired ---
    let (fa, fq) = (td.path().join("ref.fa"), td.path().join("rr1.fastq"));
    write_reference_and_reads(&fa, &fq, 500);
    let fq2 = td.path().join("rr2.fastq");
    fs::copy(&fq, &fq2).unwrap();
    let ref_opts = || ReferenceOptions {
        reference: fa.clone(),
        reference_index: None,
        reference_fast: false,
        reference_window: 4,
    };
    let refsingle = compress(CompressConfig {
        input: vec![fq.clone()],
        output: td.path().join("refsingle.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        reference: Some(ref_opts()),
        force: true,
        ..CompressConfig::default()
    });
    let refpaired = compress(CompressConfig {
        input: vec![fq, fq2],
        output: td.path().join("refpaired.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        reference: Some(ref_opts()),
        force: true,
        ..CompressConfig::default()
    });

    // --- single-end: NOT merged in Slice D, but pinned anyway so an accidental
    //     change to it is caught by the same test. ---
    let s1 = td.path().join("s1.fastq");
    write_fastq(&s1, 400, 60);
    let single = compress(CompressConfig {
        input: vec![s1],
        output: td.path().join("single.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    });

    for (label, arc) in [
        ("paired", &paired),
        ("cluster_paired", &cluster),
        ("reference_single", &refsingle),
        ("reference_paired", &refpaired),
        ("single_end", &single),
    ] {
        let a = verify_fast_of(arc, td.path());
        let b = verify_fast_of(arc, td.path());
        assert_same_report(label, &a, &b);
        assert!(a.blocks_verified > 0, "{label}: fast verify must verify blocks");
        assert_verify_result_matches(label, &a, &expected(label));
    }
}

/// `elapsed_secs` is NOT deterministic. This documents why the comparison above
/// excludes it — if this ever fails, the exclusion can be revisited, but until
/// then a whole-struct equality assertion is wrong.
#[test]
fn elapsed_secs_is_not_part_of_the_contract() {
    let td = TempDir::new().unwrap();
    let s1 = td.path().join("s1.fastq");
    write_fastq(&s1, 2000, 100);
    let arc = compress(CompressConfig {
        input: vec![s1],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    });
    let a = verify_fast_of(&arc, td.path());
    let b = verify_fast_of(&arc, td.path());
    assert_same_report("single_end", &a, &b);
    // No assertion on elapsed_secs -- both values are legitimate. The point is
    // that assert_same_report passed WITHOUT comparing it.
    assert!(a.elapsed_secs >= 0.0 && b.elapsed_secs >= 0.0);
}
