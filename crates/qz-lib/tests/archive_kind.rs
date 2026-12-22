//! Slice B: `ArchiveKind::of` is the one place the archive type is read from disk.
//!
//! One test per variant, plus the two non-v5 answers (`None`) that a six-variant
//! total function could not express: a legacy/garbage file, and stdin.
use qz_lib::cli::{ClusterOptions, CompressConfig};
use qz_lib::compression::ArchiveKind;
use std::fs;
use std::path::{Path, PathBuf};
use tempfile::TempDir;
mod common;
use common::{write_fastq, write_pair_fastq, write_reference_and_reads};

fn compress_with(cfg: CompressConfig) -> PathBuf {
    let out = cfg.output.clone();
    qz_lib::compression::compress(&cfg).expect("compress");
    out
}

#[test]
fn of_classifies_single_end() {
    let td = TempDir::new().unwrap();
    let r1 = td.path().join("r1.fastq");
    write_fastq(&r1, 300, 60);
    let arc = compress_with(CompressConfig {
        input: vec![r1],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    });
    assert_eq!(ArchiveKind::of(&arc).unwrap(), Some(ArchiveKind::SingleEnd));
}

#[test]
fn of_classifies_paired() {
    let td = TempDir::new().unwrap();
    let (r1, r2) = (td.path().join("r1.fastq"), td.path().join("r2.fastq"));
    write_pair_fastq(&r1, &r2, 300, 60);
    let arc = compress_with(CompressConfig {
        input: vec![r1, r2],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    });
    assert_eq!(ArchiveKind::of(&arc).unwrap(), Some(ArchiveKind::Paired));
}

#[test]
fn of_classifies_cluster_single() {
    let td = TempDir::new().unwrap();
    let r1 = td.path().join("r1.fastq");
    write_fastq(&r1, 300, 60);
    let arc = compress_with(CompressConfig {
        input: vec![r1],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        cluster: Some(ClusterOptions::default()),
        force: true,
        ..CompressConfig::default()
    });
    assert_eq!(ArchiveKind::of(&arc).unwrap(), Some(ArchiveKind::ClusterSingle));
}

#[test]
fn of_classifies_cluster_paired() {
    let td = TempDir::new().unwrap();
    let (r1, r2) = (td.path().join("r1.fastq"), td.path().join("r2.fastq"));
    write_pair_fastq(&r1, &r2, 300, 60);
    let arc = compress_with(CompressConfig {
        input: vec![r1, r2],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        cluster: Some(ClusterOptions::default()),
        force: true,
        ..CompressConfig::default()
    });
    assert_eq!(ArchiveKind::of(&arc).unwrap(), Some(ArchiveKind::ClusterPaired));
}

#[test]
fn of_classifies_reference_paired() {
    let td = TempDir::new().unwrap();
    let (fa, r1) = (td.path().join("ref.fa"), td.path().join("r1.fastq"));
    let r2 = td.path().join("r2.fastq");
    write_reference_and_reads(&fa, &r1, 500);
    fs::copy(&r1, &r2).unwrap();
    let arc = compress_with(CompressConfig {
        input: vec![r1, r2],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        // ReferenceOptions has NO Default impl -- construct every field.
        // `require_prebuilt_index` stays false (CompressConfig::default), which
        // is what lets the library auto-build the strobealign index inline.
        reference: Some(qz_lib::cli::ReferenceOptions {
            reference: fa,
            reference_index: None,
            reference_fast: false,
            reference_window: 4,
        }),
        force: true,
        ..CompressConfig::default()
    });
    assert_eq!(ArchiveKind::of(&arc).unwrap(), Some(ArchiveKind::PairedRef));
}

#[test]
fn of_classifies_reference_single() {
    let td = TempDir::new().unwrap();
    let (fa, r1) = (td.path().join("ref.fa"), td.path().join("r1.fastq"));
    write_reference_and_reads(&fa, &r1, 500);
    let arc = compress_with(CompressConfig {
        input: vec![r1],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        // ReferenceOptions has NO Default impl -- construct every field.
        // `require_prebuilt_index` stays false (CompressConfig::default), which
        // is what lets the library auto-build the strobealign index inline.
        reference: Some(qz_lib::cli::ReferenceOptions {
            reference: fa,
            reference_index: None,
            reference_fast: false,
            reference_window: 4,
        }),
        force: true,
        ..CompressConfig::default()
    });
    assert_eq!(ArchiveKind::of(&arc).unwrap(), Some(ArchiveKind::SingleRef));
}

/// A non-v5 file classifies as `None`, not an error and not a wrong variant.
#[test]
fn of_returns_none_for_a_non_v5_file() {
    let td = TempDir::new().unwrap();
    let junk = td.path().join("junk.qz");
    fs::write(&junk, b"not a qz archive at all, just bytes").unwrap();
    assert_eq!(ArchiveKind::of(&junk).unwrap(), None);
}

/// Stdin is not seekable and cannot be re-read by path. `of` must return `None`
/// WITHOUT attempting to open a file called "-", so the caller can fall through
/// to the stdin spool. A total six-variant function has nowhere to put this
/// answer, and substituting one would abort every stdin decode and verify.
#[test]
fn of_returns_none_for_stdin_without_opening_a_file() {
    assert_eq!(ArchiveKind::of(Path::new("-")).unwrap(), None);
}

/// Round-trip every variant through the wire byte.
#[test]
fn wire_round_trips_every_variant() {
    for k in [
        ArchiveKind::SingleEnd,
        ArchiveKind::Paired,
        ArchiveKind::PairedRef,
        ArchiveKind::ClusterSingle,
        ArchiveKind::SingleRef,
        ArchiveKind::ClusterPaired,
    ] {
        assert_eq!(ArchiveKind::from_wire(k.wire()), Some(k), "round-trip {k:?}");
    }
    assert_eq!(ArchiveKind::from_wire(6), None, "6 is not a kind");
}

/// `output_contract()` is total — no escape hatch for cluster.
#[test]
fn output_contract_is_total() {
    use qz_lib::compression::OutputContract;
    let expected = [
        (ArchiveKind::SingleEnd, OutputContract::Single),
        (ArchiveKind::Paired, OutputContract::Prefix),
        (ArchiveKind::PairedRef, OutputContract::Prefix),
        (ArchiveKind::ClusterSingle, OutputContract::Single),
        (ArchiveKind::SingleRef, OutputContract::Single),
        (ArchiveKind::ClusterPaired, OutputContract::TwoExact),
    ];
    for (k, oc) in expected {
        assert_eq!(k.output_contract(), oc, "output_contract() for {k:?}");
    }
}

/// One classification per operation, not two.
///
/// This is the claim the scope table makes ("8 call sites -> 1 read per
/// operation"). Without threading, a caller that classifies and then delegates
/// classifies TWICE. Measure it; do not assert it in prose.
///
/// Gated on `test-probes`: the counter it reads only exists under that feature.
#[cfg(feature = "test-probes")]
#[test]
fn a_decompress_reads_the_archive_type_exactly_once() {
    let td = TempDir::new().unwrap();
    let r1 = td.path().join("r1.fastq");
    write_fastq(&r1, 300, 60);
    let arc = compress_with(CompressConfig {
        input: vec![r1],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    });

    // The caller resolves once, then delegates with what it already knows.
    let kind = ArchiveKind::of(&arc).unwrap();
    qz_lib::compression::reset_archive_type_read_count();
    let cfg = qz_lib::cli::DecompressConfig {
        input: arc,
        output: vec![td.path().join("o.fastq")],
        working_dir: td.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    qz_lib::compression::decompress_with_kind(&cfg, kind).unwrap();
    assert_eq!(
        qz_lib::compression::archive_type_read_count(),
        0,
        "decompress_with_kind must not re-read the archive type the caller already resolved"
    );
}

/// The whole interleaved operation reads the archive type exactly ONCE.
///
/// This is the shape the Python binding uses: classify once with `ArchiveKind::of`,
/// then hand the answer to the `_with_kind` entry point. The binding it replaced
/// chained up to three `is_*_archive` predicates -- one open+read each -- before
/// `decompress_interleaved` opened the file again to classify a fourth time. Its
/// sibling above pins `decompress_with_kind`; this pins the OTHER entry point the
/// binding calls, which had no read-count guard at all.
///
/// Counts 1, not 0, on purpose: the classification itself is the one read, and
/// measuring the whole operation is what makes "one read per operation" a claim
/// about the caller rather than about one function.
///
/// Gated on `test-probes`: the counter it reads only exists under that feature.
/// See ci.yml -- the counter is a lock-free process-global, so this and its
/// sibling must not run beside anything else that classifies.
#[cfg(feature = "test-probes")]
#[test]
fn a_decompress_interleaved_reads_the_archive_type_exactly_once() {
    let td = TempDir::new().unwrap();
    let (r1, r2) = (td.path().join("r1.fastq"), td.path().join("r2.fastq"));
    write_pair_fastq(&r1, &r2, 300, 60);
    let arc = compress_with(CompressConfig {
        input: vec![r1, r2],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    });

    let cfg = qz_lib::cli::DecompressConfig {
        input: arc.clone(),
        output: vec![td.path().join("il.fastq")],
        working_dir: td.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    qz_lib::compression::reset_archive_type_read_count();
    let kind = ArchiveKind::of(&arc).unwrap();
    assert_eq!(kind, Some(ArchiveKind::Paired));
    qz_lib::compression::decompress_interleaved_with_kind(&cfg, kind).unwrap();
    assert_eq!(
        qz_lib::compression::archive_type_read_count(),
        1,
        "classify + interleaved decode must read the archive type once in total"
    );
}

/// A legacy (non-v5) archive is rejected with a recompress hint by EVERY entry
/// point, not just `decompress`.
///
/// `ArchiveKind::of` answers `None` for a legacy file exactly as it does for
/// stdin, so each entry point's `None` arm has to run the `legacy_marker` probe
/// itself. Sabotaging that probe out of `verify`, `decompress_interleaved` and
/// `decompress_to_writer` left the whole suite GREEN -- all three still errored,
/// but with the downstream parser's message instead of the actionable one, and
/// nothing noticed. This pins the hint at all three.
#[test]
fn legacy_archives_are_rejected_with_a_recompress_hint_by_every_entry_point() {
    let td = TempDir::new().unwrap();
    // v4 front header carrying the legacy paired marker at byte 8. Not v5, so
    // `ArchiveKind::of` is None and the `legacy_marker` probe is what must fire.
    let mut hdr = vec![0u8; 18];
    hdr[0..2].copy_from_slice(b"QZ");
    hdr[2] = 4; // ARCHIVE_VERSION (v4, not v5)
    hdr[4..8].copy_from_slice(&18u32.to_le_bytes());
    hdr[8] = 0xF0; // legacy paired marker
    let legacy = td.path().join("legacy.qz");
    fs::write(&legacy, &hdr).unwrap();
    assert_eq!(
        ArchiveKind::of(&legacy).unwrap(),
        None,
        "a v4 archive is not a v5 kind"
    );

    let hint = |e: anyhow::Error, who: &str| {
        let m = format!("{e:#}");
        // The distinctive phrase, not just "legacy" + "recompress" separately: the
        // fallback message at compression/mod.rs:974 already contains "recompress"
        // on its own, so a two-substring conjunction would still pass if that other
        // message were reworded to also mention "legacy" -- pin the exact phrase
        // the four `legacy_marker` bail sites use instead.
        assert!(
            m.contains("legacy archive no longer supported"),
            "{who} must reject a legacy archive with a recompress hint; got: {m}"
        );
    };

    let dc = qz_lib::cli::DecompressConfig {
        input: legacy.clone(),
        output: vec![td.path().join("out.fastq")],
        working_dir: td.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    hint(
        qz_lib::compression::verify(&qz_lib::cli::VerifyConfig {
            input: legacy.clone(),
            working_dir: td.path().to_path_buf(),
            num_threads: 1,
            fast: false,
        })
        .unwrap_err(),
        "verify",
    );
    hint(
        qz_lib::compression::decompress_interleaved(&dc).unwrap_err(),
        "decompress_interleaved",
    );
    let mut sink: Vec<u8> = Vec::new();
    hint(
        qz_lib::compression::decompress_to_writer(&legacy, &mut sink).unwrap_err(),
        "decompress_to_writer",
    );
}

/// A v5 file whose `archive_type` byte names no kind is neither legacy nor
/// stdin, so `of` must say so instead of folding it into `None`. Folded, every
/// entry point ran the legacy probe on it: with byte 8 in `0xF0..=0xF2` the user
/// was told the file was a LEGACY archive, and otherwise the single-end decoder
/// produced the eventual rejection after the `-o` contract had been skipped and
/// the overwrite check had already run. Byte 8 is forced to `0xF0` here so the
/// worst misroute is the one this test would catch.
#[test]
fn of_rejects_a_v5_file_with_an_unknown_archive_type_byte() {
    let td = TempDir::new().unwrap();
    let r1 = td.path().join("r1.fastq");
    write_fastq(&r1, 50, 60);
    let arc = compress_with(CompressConfig {
        input: vec![r1],
        output: td.path().join("a.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    });
    let mut bytes = fs::read(&arc).unwrap();
    assert_eq!(bytes[3], 0, "single-end writes archive_type 0 at byte 3");
    bytes[3] = 6;
    bytes[8] = 0xF0;
    let forged = td.path().join("forged.qz");
    fs::write(&forged, &bytes).unwrap();

    let err = ArchiveKind::of(&forged)
        .expect_err("an unknown v5 archive_type is an error, not the legacy/stdin `None`");
    let m = format!("{err:#}");
    assert!(m.contains("unknown v5 archive_type 6"), "of: got: {m}");

    let dc = qz_lib::cli::DecompressConfig {
        input: forged.clone(),
        output: vec![td.path().join("out.fastq")],
        working_dir: td.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    let vc = qz_lib::cli::VerifyConfig {
        input: forged.clone(),
        working_dir: td.path().to_path_buf(),
        num_threads: 1,
        fast: false,
    };
    let mut sink: Vec<u8> = Vec::new();
    let errors = [
        ("decompress", qz_lib::compression::decompress(&dc).unwrap_err()),
        ("verify", qz_lib::compression::verify(&vc).unwrap_err()),
        (
            "decompress_interleaved",
            qz_lib::compression::decompress_interleaved(&dc).unwrap_err(),
        ),
        (
            "decompress_to_writer",
            qz_lib::compression::decompress_to_writer(&forged, &mut sink).unwrap_err(),
        ),
    ];
    for (who, e) in errors {
        let m = format!("{e:#}");
        assert!(
            m.contains("unknown v5 archive_type 6"),
            "{who} must name the unknown type; got: {m}"
        );
        assert!(
            !m.contains("legacy"),
            "{who} must not call a v5 file legacy; got: {m}"
        );
    }
}

/// Too many `-o` values are refused with the rule for THIS kind's
/// `OutputContract`, not with one sentence for every kind. A single-output
/// archive (here a single-end cluster) must not be told about a prefix rule it
/// does not have; a `Prefix` archive must be told exactly that rule.
#[test]
fn extra_dash_o_is_refused_with_the_kinds_own_output_rule() {
    let td = TempDir::new().unwrap();
    let r1 = td.path().join("r1.fastq");
    write_fastq(&r1, 50, 60);
    let single_cluster = compress_with(CompressConfig {
        input: vec![r1.clone()],
        output: td.path().join("sc.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        cluster: Some(ClusterOptions::default()),
        force: true,
        ..CompressConfig::default()
    });
    let (p1, p2) = (td.path().join("p1.fastq"), td.path().join("p2.fastq"));
    write_pair_fastq(&p1, &p2, 50, 60);
    let paired = compress_with(CompressConfig {
        input: vec![p1, p2],
        output: td.path().join("p.qz"),
        working_dir: td.path().to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    });

    let two_outputs = |arc: &Path| qz_lib::cli::DecompressConfig {
        input: arc.to_path_buf(),
        output: vec![td.path().join("a"), td.path().join("b")],
        working_dir: td.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };

    let m = format!(
        "{:#}",
        qz_lib::compression::decompress(&two_outputs(&single_cluster)).unwrap_err()
    );
    assert!(m.contains("single -o argument"), "Single: got: {m}");
    assert!(
        !m.contains("_R1.fastq"),
        "Single: a one-output kind must not be told the prefix rule; got: {m}"
    );

    let m = format!(
        "{:#}",
        qz_lib::compression::decompress(&two_outputs(&paired)).unwrap_err()
    );
    assert!(m.contains("single -o argument"), "Prefix: got: {m}");
    assert!(
        m.contains("_R1.fastq") && m.to_lowercase().contains("prefix"),
        "Prefix: must explain the prefix rule; got: {m}"
    );
}
