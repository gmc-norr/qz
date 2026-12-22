//! Slice A: paired cluster carries `archive_type = 5`, and `ClusterMeta` is
//! version 2 with byte 1 reserved.
//!
//! These drive the PUBLIC library API only — this is an external test crate and
//! cannot see `pub(crate)` cluster internals.
use qz_lib::cli::{ClusterOptions, CompressConfig, DecompressConfig, VerifyConfig};
use std::fs;
use std::path::{Path, PathBuf};
use tempfile::TempDir;
mod common;
use common::{write_fastq, write_pair_fastq};

/// `CompressConfig` and `VerifyConfig` have hand-written `Default` impls;
/// `DecompressConfig` does NOT, so it must be constructed field-by-field.
fn cluster_compress(inputs: Vec<PathBuf>, out: &Path, work: &Path) {
    let cfg = CompressConfig {
        input: inputs,
        output: out.to_path_buf(),
        working_dir: work.to_path_buf(),
        threads: 2,
        cluster: Some(ClusterOptions::default()),
        force: true,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&cfg).expect("cluster compress");
}

/// The `archive_type` byte is at offset 3 of the v5 front header.
fn archive_type_byte(p: &Path) -> u8 {
    fs::read(p).unwrap()[3]
}

#[test]
fn paired_cluster_writes_archive_type_5() {
    let td = TempDir::new().unwrap();
    let (r1, r2) = (td.path().join("r1.fastq"), td.path().join("r2.fastq"));
    write_pair_fastq(&r1, &r2, 200, 60);
    let arc = td.path().join("p.qz");
    cluster_compress(vec![r1, r2], &arc, td.path());
    assert_eq!(
        archive_type_byte(&arc),
        5,
        "paired cluster must declare archive_type 5"
    );
}

#[test]
fn single_cluster_still_writes_archive_type_3() {
    let td = TempDir::new().unwrap();
    let r1 = td.path().join("r1.fastq");
    write_fastq(&r1, 200, 60);
    let arc = td.path().join("s.qz");
    cluster_compress(vec![r1], &arc, td.path());
    assert_eq!(
        archive_type_byte(&arc),
        3,
        "single-end cluster stays archive_type 3"
    );
}

/// A REAL pre-change archive, not a constructed struct. A constructed
/// `ClusterMeta` never reaches the 28-byte / version parse that fires first.
#[test]
fn version_1_cluster_archives_are_rejected_by_version() {
    for name in ["single.qz", "paired.qz", "paired_empty.qz"] {
        let p = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/cluster_v1")
            .join(name);
        assert!(p.exists(), "fixture missing: {}", p.display());
        let td = TempDir::new().unwrap();
        let cfg = VerifyConfig {
            input: p.clone(),
            working_dir: td.path().to_path_buf(),
            num_threads: 1,
            fast: false,
        };
        let err = qz_lib::compression::verify(&cfg)
            .expect_err(&format!("{name}: a version-1 cluster archive must be rejected"));
        let msg = format!("{err:#}");
        assert!(
            msg.contains("unsupported version"),
            "{name}: rejection must name the version, got: {msg}"
        );
    }
}

/// A type-5 archive must reach cluster decode, not `unknown v5 archive_type` —
/// and must come back INTACT.
///
/// Checked against the ORIGINAL input with `roundtrip_oracle`, not with
/// `qz verify`: verify shares this decode path and would happily agree with its
/// own bug. Cluster drops record order by design, so the fidelity is
/// `RecordMultiset` (per mate), which is what the oracle documents for this mode.
#[test]
fn type_5_archive_decompresses() {
    let td = TempDir::new().unwrap();
    let (r1, r2) = (td.path().join("r1.fastq"), td.path().join("r2.fastq"));
    write_pair_fastq(&r1, &r2, 200, 60);
    let arc = td.path().join("p.qz");
    cluster_compress(vec![r1.clone(), r2.clone()], &arc, td.path());

    let (o1, o2) = (td.path().join("o1.fastq"), td.path().join("o2.fastq"));
    let cfg = DecompressConfig {
        input: arc,
        output: vec![o1.clone(), o2.clone()],
        working_dir: td.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    qz_lib::compression::decompress(&cfg).expect("type-5 archive must decompress");
    assert!(o1.exists() && o2.exists(), "both mates must be written");

    for (src, out, mate) in [(&r1, &o1, "R1"), (&r2, &o2, "R2")] {
        roundtrip_oracle::assert_roundtrip(
            &format!("qz cluster paired (archive_type 5), {mate}"),
            roundtrip_oracle::Fidelity::RecordMultiset,
            &fs::read(src).unwrap(),
            &fs::read(out).unwrap(),
        );
    }
}

/// A type-5 archive must reach cluster verify, deep and fast.
#[test]
fn type_5_archive_verifies_deep_and_fast() {
    let td = TempDir::new().unwrap();
    let (r1, r2) = (td.path().join("r1.fastq"), td.path().join("r2.fastq"));
    write_pair_fastq(&r1, &r2, 200, 60);
    let arc = td.path().join("p.qz");
    cluster_compress(vec![r1, r2], &arc, td.path());

    for fast in [false, true] {
        let cfg = VerifyConfig {
            input: arc.clone(),
            working_dir: td.path().to_path_buf(),
            num_threads: 1,
            fast,
        };
        qz_lib::compression::verify(&cfg)
            .unwrap_or_else(|e| panic!("type-5 verify (fast={fast}) must pass: {e:#}"));
    }
}

/// `--interleaved` on a type-5 archive must give cluster's own message, not
/// "unknown v5 archive_type". Same for the single-stream writer path.
#[test]
fn type_5_archive_gets_cluster_specific_rejections() {
    let td = TempDir::new().unwrap();
    let (r1, r2) = (td.path().join("r1.fastq"), td.path().join("r2.fastq"));
    write_pair_fastq(&r1, &r2, 200, 60);
    let arc = td.path().join("p.qz");
    cluster_compress(vec![r1, r2], &arc, td.path());

    let cfg = DecompressConfig {
        input: arc.clone(),
        output: vec![td.path().join("il.fastq")],
        working_dir: td.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    let err = qz_lib::compression::decompress_interleaved(&cfg)
        .expect_err("--interleaved must reject a cluster archive");
    let msg = format!("{err:#}");
    assert!(
        msg.contains("cluster"),
        "interleaved rejection must name cluster, not the archive type; got: {msg}"
    );

    let mut sink: Vec<u8> = Vec::new();
    let err = qz_lib::compression::decompress_to_writer(&arc, &mut sink)
        .expect_err("the streaming writer must reject a cluster archive");
    let msg = format!("{err:#}");
    assert!(
        msg.contains("cluster"),
        "writer rejection must name cluster, not the archive type; got: {msg}"
    );
}
