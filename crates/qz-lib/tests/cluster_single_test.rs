/// End-to-end integration tests for the cluster single-end compression mode.
///
/// These tests drive the mode entirely through the PUBLIC library API:
///   qz_lib::compression::compress / decompress / verify
///   qz_lib::cli::{CompressConfig, DecompressConfig, VerifyConfig, ClusterOptions}
///
/// No pub(crate) cluster internals are called here — this compiles as a separate
/// external test crate and can only see the public surface.
use qz_lib::cli::{ClusterOptions, CompressConfig, DecompressConfig, VerifyConfig};
use roundtrip_oracle::{Fidelity, assert_roundtrip};
use std::fs;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

// ─── inline helpers ───────────────────────────────────────────────────────────

/// Write a varied ~2000-read FASTQ to `path`.
///
/// Includes:
/// (a) reads with N bases scattered in,
/// (b) a run of all-identical reads (exercises deterministic tie-break),
/// (c) varied ACGT reads of the standard length,
/// (d) reads of a different length (variable-length support).
/// All quality strings match the length of their sequence.
fn write_fastq_mixed(path: &Path) {
    let mut buf = String::new();

    // (a) 200 reads with N bases interspersed
    let bases_n = b"ACGTNACGTNACGTACGT"; // 18 bp, some N
    for i in 0..200usize {
        let seq: String = bases_n
            .iter()
            .enumerate()
            .map(|(j, &b)| if (i + j) % 7 == 0 { b'N' } else { b } as char)
            .collect();
        let qual = "I".repeat(seq.len());
        buf.push_str(&format!("@read_n_{i} lane:1:2:3:{i}\n{seq}\n+\n{qual}\n"));
    }

    // (b) 200 all-identical reads (deterministic tie-break exercise)
    let identical_seq = "ACGTACGTACGTACGTACGT"; // 20 bp
    let identical_qual = "H".repeat(identical_seq.len());
    for i in 0..200usize {
        buf.push_str(&format!(
            "@read_id_{i} tile:1:1:1:{i}\n{identical_seq}\n+\n{identical_qual}\n"
        ));
    }

    // (c) 1500 varied ACGT reads (standard 100 bp)
    let alphabet = b"ACGT";
    for i in 0..1500usize {
        let seq: String = (0..100)
            .map(|j| alphabet[(i.wrapping_mul(37).wrapping_add(j).wrapping_mul(13)) % 4] as char)
            .collect();
        let qual: String = (0..100u8)
            .map(|j| (b'!' + ((i as u8).wrapping_add(j) % 40)) as char)
            .collect();
        buf.push_str(&format!("@read_varied_{i} rg:1\n{seq}\n+\n{qual}\n"));
    }

    // (d) 100 reads of a different length (50 bp) for variable-length coverage
    for i in 0..100usize {
        let seq: String = (0..50)
            .map(|j| alphabet[(i.wrapping_add(j * 3)) % 4] as char)
            .collect();
        let qual = "B".repeat(50);
        buf.push_str(&format!("@read_short_{i} short\n{seq}\n+\n{qual}\n"));
    }

    fs::write(path, buf.as_bytes()).unwrap();
}

/// Assert the cluster round-trip is set-lossless.
///
/// Cluster (`archive_type` 3) DROPS RECORD ORDER by design, so the shared oracle's
/// `RecordMultiset` is the fidelity this mode is entitled to — and no more: every
/// record must still come back byte-exact, quality and line terminators included,
/// and the multiset comparison catches a dropped OR duplicated record, which a set
/// comparison would not. Because cluster has no byte-identical golden, this
/// assertion IS the safety net, so the oracle parses strictly: a stream that is
/// not a whole number of well-formed 4-line records fails rather than being
/// absorbed.
fn assert_set_lossless(context: &str, input: &Path, output: &Path) {
    assert_roundtrip(
        context,
        Fidelity::RecordMultiset,
        &fs::read(input).unwrap(),
        &fs::read(output).unwrap(),
    );
}

/// Build a CompressConfig with cluster mode enabled, using a dedicated working_dir subdir.
/// Returns the output archive path after calling compress.
#[allow(dead_code)]
fn compress_cluster_to(workdir: &Path, input: &Path, out_name: &str) -> PathBuf {
    let sub = workdir.join(out_name.replace('.', "_") + "_wdir");
    fs::create_dir_all(&sub).unwrap();
    let output = workdir.join(out_name);
    let cfg = CompressConfig {
        input: vec![input.to_path_buf()],
        output: output.clone(),
        working_dir: sub,
        threads: 2,
        cluster: Some(ClusterOptions::default()),
        force: true,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&cfg).unwrap();
    output
}

/// Decompress a cluster archive using DecompressConfig, return the output path.
fn decompress_cluster_to(workdir: &Path, archive: &Path, out_name: &str) -> PathBuf {
    let output = workdir.join(out_name);
    let dc = DecompressConfig {
        input: archive.to_path_buf(),
        output: vec![output.clone()],
        working_dir: workdir.to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    qz_lib::compression::decompress(&dc).unwrap();
    output
}

/// Run verify on an archive; returns true iff it succeeds.
fn verify_ok(archive: &Path, workdir: &Path) -> bool {
    let vc = VerifyConfig {
        input: archive.to_path_buf(),
        working_dir: workdir.to_path_buf(),
        num_threads: 1,
        fast: false,
    };
    qz_lib::compression::verify(&vc).is_ok()
}

// ─── tests ────────────────────────────────────────────────────────────────────

/// Test 1: roundtrip set-lossless; byte-identical determinism (two compressions
/// of the same input must produce byte-identical archives).
#[test]
fn roundtrip_multiset_and_determinism() {
    let temp = TempDir::new().unwrap();
    let tp = temp.path();

    // Write mixed input
    let input = tp.join("input.fastq");
    write_fastq_mixed(&input);

    // Compress TWICE with separate working dirs
    let wdir_a = tp.join("wdir_a");
    fs::create_dir_all(&wdir_a).unwrap();
    let a = tp.join("a.qz");
    {
        let cfg = CompressConfig {
            input: vec![input.clone()],
            output: a.clone(),
            working_dir: wdir_a.clone(),
            threads: 2,
            cluster: Some(ClusterOptions::default()),
            force: true,
            ..CompressConfig::default()
        };
        qz_lib::compression::compress(&cfg).unwrap();
    }

    let wdir_b = tp.join("wdir_b");
    fs::create_dir_all(&wdir_b).unwrap();
    let b = tp.join("b.qz");
    {
        let cfg = CompressConfig {
            input: vec![input.clone()],
            output: b.clone(),
            working_dir: wdir_b.clone(),
            threads: 2,
            cluster: Some(ClusterOptions::default()),
            force: true,
            ..CompressConfig::default()
        };
        qz_lib::compression::compress(&cfg).unwrap();
    }

    let bytes_a = fs::read(&a).unwrap();
    let bytes_b = fs::read(&b).unwrap();
    assert_eq!(
        bytes_a, bytes_b,
        "cluster archive must be byte-identical for identical input (determinism)"
    );

    // Byte 3 must be archive_type 3 (cluster)
    assert_eq!(
        bytes_a[3], 3,
        "archive_type byte must be 3 for cluster archive"
    );

    // Decompress and verify set-lossless
    let wdir_dec = tp.join("wdir_dec");
    fs::create_dir_all(&wdir_dec).unwrap();
    let back = decompress_cluster_to(&wdir_dec, &a, "back.fastq");

    assert_set_lossless("qz cluster single-end, mixed corpus", &input, &back);

    // Verify integrity
    assert!(verify_ok(&a, &wdir_dec), "verify must pass on cluster archive");
}

/// Test 2: variable-length and edge cases.
#[test]
fn variable_length_and_edge_cases() {
    let temp = TempDir::new().unwrap();
    let tp = temp.path();

    // --- sub-case: empty input ---
    {
        let sub = tp.join("empty");
        fs::create_dir_all(&sub).unwrap();
        let fq = sub.join("in.fastq");
        fs::write(&fq, b"").unwrap();

        let wdir = sub.join("wdir");
        fs::create_dir_all(&wdir).unwrap();
        let arc = sub.join("out.qz");
        let cfg = CompressConfig {
            input: vec![fq.clone()],
            output: arc.clone(),
            working_dir: wdir.clone(),
            threads: 1,
            cluster: Some(ClusterOptions::default()),
            force: true,
            ..CompressConfig::default()
        };
        qz_lib::compression::compress(&cfg).unwrap();

        let out_fq = sub.join("back.fastq");
        let dc = DecompressConfig {
            input: arc.clone(),
            output: vec![out_fq.clone()],
            working_dir: wdir.clone(),
            num_threads: 1,
            gzipped: false,
            gzip_level: 6,
            force: true,
        };
        qz_lib::compression::decompress(&dc).unwrap();

        assert_set_lossless("qz cluster single-end, empty input", &fq, &out_fq);
        assert!(verify_ok(&arc, &wdir), "empty: verify ok");
    }

    // --- sub-case: single record ---
    {
        let sub = tp.join("single");
        fs::create_dir_all(&sub).unwrap();
        let fq = sub.join("in.fastq");
        fs::write(&fq, b"@r1 desc\nACGTACGT\n+\nIIIIIIII\n").unwrap();

        let wdir = sub.join("wdir");
        fs::create_dir_all(&wdir).unwrap();
        let arc = sub.join("out.qz");
        let cfg = CompressConfig {
            input: vec![fq.clone()],
            output: arc.clone(),
            working_dir: wdir.clone(),
            threads: 1,
            cluster: Some(ClusterOptions::default()),
            force: true,
            ..CompressConfig::default()
        };
        qz_lib::compression::compress(&cfg).unwrap();

        let out_fq = sub.join("back.fastq");
        let dc = DecompressConfig {
            input: arc.clone(),
            output: vec![out_fq.clone()],
            working_dir: wdir.clone(),
            num_threads: 1,
            gzipped: false,
            gzip_level: 6,
            force: true,
        };
        qz_lib::compression::decompress(&dc).unwrap();

        assert_set_lossless("qz cluster single-end, one record", &fq, &out_fq);
        assert!(verify_ok(&arc, &wdir), "single: verify ok");
    }

    // --- sub-case: variable read lengths (50/100/150 bp mixed) ---
    {
        let sub = tp.join("varlen");
        fs::create_dir_all(&sub).unwrap();
        let fq = sub.join("in.fastq");
        let mut data = String::new();
        for i in 0..10usize {
            let len = [50, 100, 150][i % 3];
            let seq: String = std::iter::repeat_n(b"ACGT"[i % 4] as char, len)
                .collect();
            let qual = "I".repeat(len);
            data.push_str(&format!("@varlen_{i} len={len}\n{seq}\n+\n{qual}\n"));
        }
        fs::write(&fq, data.as_bytes()).unwrap();

        let wdir = sub.join("wdir");
        fs::create_dir_all(&wdir).unwrap();
        let arc = sub.join("out.qz");
        let cfg = CompressConfig {
            input: vec![fq.clone()],
            output: arc.clone(),
            working_dir: wdir.clone(),
            threads: 1,
            cluster: Some(ClusterOptions::default()),
            force: true,
            ..CompressConfig::default()
        };
        qz_lib::compression::compress(&cfg).unwrap();

        let out_fq = sub.join("back.fastq");
        let dc = DecompressConfig {
            input: arc.clone(),
            output: vec![out_fq.clone()],
            working_dir: wdir.clone(),
            num_threads: 1,
            gzipped: false,
            gzip_level: 6,
            force: true,
        };
        qz_lib::compression::decompress(&dc).unwrap();

        assert_set_lossless("qz cluster single-end, variable read lengths", &fq, &out_fq);
        assert!(verify_ok(&arc, &wdir), "varlen: verify ok");
    }
}

/// Test 3: RC-flip path round-trips losslessly.
///
/// `canonical_minimizer_orientation` flips reads whose dominant minimizer k-mers
/// have a smaller RC hash than the forward hash. G=2, T=3 have large 2-bit values
/// while their complements C=1, A=0 are small → a GT-dominant k-mer has a high
/// forward hash and a low RC hash → the RC is "canonical" → flip=true.
/// We use GT-alternating reads to reliably trigger the RC path.
/// The multiset round-trip assertion verifies that flipped reads come back in their
/// ORIGINAL orientation.
#[test]
fn reverse_complement_path_roundtrips() {
    let temp = TempDir::new().unwrap();
    let tp = temp.path();
    let sub = tp.join("rc_flip");
    fs::create_dir_all(&sub).unwrap();

    let fq = sub.join("in.fastq");
    let mut data = String::new();

    // GT-alternating reads of length 100 → all k-mers will be GT-heavy →
    // forward hashes will be large → RC (CA-alternating) has small hashes →
    // canonical = RC → flip = true.
    let gt_base = "GT".repeat(50); // 100 bp, alternating G/T
    for i in 0..100usize {
        // Vary slightly by substituting one position to avoid all-identical
        let mut seq: Vec<u8> = gt_base.as_bytes().to_vec();
        let idx = i % seq.len();
        seq[idx] = b"GT"[i % 2]; // still G or T, keeps the property
        let seq_str = String::from_utf8(seq).unwrap();
        let qual = "I".repeat(seq_str.len());
        data.push_str(&format!("@rcread_{i} rc_test\n{seq_str}\n+\n{qual}\n"));
    }

    // Also include some explicitly all-G reads (guaranteed large forward hashes)
    for i in 0..50usize {
        let seq = "G".repeat(100);
        let qual = "H".repeat(100);
        data.push_str(&format!("@gcread_{i} all_g\n{seq}\n+\n{qual}\n"));
    }

    // And some AC-rich reads that should NOT flip (their forward hash is already small)
    let ac_base = "AC".repeat(50); // 100 bp, alternating A/C
    for i in 0..50usize {
        let mut seq: Vec<u8> = ac_base.as_bytes().to_vec();
        let idx = i % seq.len();
        seq[idx] = b"AC"[i % 2];
        let seq_str = String::from_utf8(seq).unwrap();
        let qual = "J".repeat(seq_str.len());
        data.push_str(&format!("@acread_{i} ac_test\n{seq_str}\n+\n{qual}\n"));
    }

    fs::write(&fq, data.as_bytes()).unwrap();

    let wdir = sub.join("wdir");
    fs::create_dir_all(&wdir).unwrap();
    let arc = sub.join("out.qz");
    let cfg = CompressConfig {
        input: vec![fq.clone()],
        output: arc.clone(),
        working_dir: wdir.clone(),
        threads: 2,
        cluster: Some(ClusterOptions::default()),
        force: true,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&cfg).unwrap();

    let out_fq = sub.join("back.fastq");
    let dc = DecompressConfig {
        input: arc.clone(),
        output: vec![out_fq.clone()],
        working_dir: wdir.clone(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    qz_lib::compression::decompress(&dc).unwrap();

    // Flipped reads must come back in their ORIGINAL orientation.
    assert_set_lossless("qz cluster single-end, RC-flip path", &fq, &out_fq);
    assert!(verify_ok(&arc, &wdir), "RC-flip: verify ok");
}

/// Test 4: real-data smoke test (gated — skips gracefully if file absent).
///
/// If NA12878_exome_50k.fastq is present, compress it with cluster mode,
/// decompress, and assert set-lossless round-trip, printing the compression ratio.
#[test]
fn real_data_smoke() {
    let manifest = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let real_data = manifest.join("../../real_data/NA12878_exome_50k.fastq");

    if !real_data.exists() {
        eprintln!("skipping real_data smoke — file absent: {}", real_data.display());
        return;
    }

    let temp = TempDir::new().unwrap();
    let tp = temp.path();
    let wdir = tp.join("wdir");
    fs::create_dir_all(&wdir).unwrap();

    let arc = tp.join("smoke.qz");
    let cfg = CompressConfig {
        input: vec![real_data.clone()],
        output: arc.clone(),
        working_dir: wdir.clone(),
        threads: 4,
        cluster: Some(ClusterOptions::default()),
        force: true,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&cfg).unwrap();

    let input_len = fs::metadata(&real_data).unwrap().len();
    let archive_len = fs::metadata(&arc).unwrap().len();
    let ratio = input_len as f64 / archive_len as f64;
    eprintln!("real_data_smoke: input={input_len} archive={archive_len} ratio={ratio:.2}x");

    let out_fq = tp.join("smoke.fastq");
    let dc = DecompressConfig {
        input: arc.clone(),
        output: vec![out_fq.clone()],
        working_dir: wdir.clone(),
        num_threads: 2,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    qz_lib::compression::decompress(&dc).unwrap();

    assert_set_lossless("qz cluster single-end, real data", &real_data, &out_fq);

    let verified = verify_ok(&arc, &wdir);
    eprintln!("real_data_smoke: verify={verified}");
    assert!(verified, "real_data: verify must pass");
}

/// Cluster REORDERS reads, so "the last record" differs between input and output.
/// The final terminator is nonetheless a property of the FILE and must survive.
#[test]
fn cluster_preserves_a_missing_final_terminator() {
    let d = TempDir::new().unwrap();
    let input = d.path().join("in.fastq");
    // VARIED sequences, so clustering genuinely reorders. With identical sequences the
    // sort is a no-op and the last record stays last — the test would pass without ever
    // exercising the thing it exists to check.
    let bases = [b'A', b'C', b'G', b'T'];
    let mut s = String::new();
    for i in 0..400usize {
        let seq: String = (0..10)
            .map(|j| bases[(i * 7 + j * 3) % 4] as char)
            .collect();
        s.push_str(&format!("@r{i}\n{seq}\n+\nIIIIIIIIII"));
        if i + 1 < 400 {
            s.push('\n');
        }
    }
    assert!(!s.ends_with('\n'), "fixture must be unterminated");
    fs::write(&input, &s).unwrap();

    let archive = compress_cluster_to(d.path(), &input, "c.qz");
    let out = decompress_cluster_to(d.path(), &archive, "out.fastq");
    let got = fs::read(&out).unwrap();
    assert_eq!(got.len(), s.len(), "output length changed");
    assert_roundtrip(
        "qz cluster, no final terminator",
        Fidelity::RecordMultiset,
        s.as_bytes(),
        &got,
    );
}

/// Cluster used to hardcode LF, so a CRLF input came back with an LF-only separator
/// line. Its checksum could not see that: it hashes header/sequence/quality and never
/// the separator.
#[test]
fn cluster_preserves_crlf() {
    let d = TempDir::new().unwrap();
    let input = d.path().join("in.fastq");
    let mut s = String::new();
    for i in 0..400usize {
        s.push_str(&format!("@r{i}\r\nACGTACGTAC\r\n+\r\nIIIIIIIIII\r\n"));
    }
    fs::write(&input, &s).unwrap();

    let archive = compress_cluster_to(d.path(), &input, "c.qz");
    let out = decompress_cluster_to(d.path(), &archive, "out.fastq");
    let got = fs::read(&out).unwrap();
    assert_eq!(got.len(), s.len(), "output length changed — CRLF lost?");
    assert!(
        got.windows(3).any(|w| w == b"\r\n+"),
        "the separator line must keep its CRLF"
    );
    assert_roundtrip("qz cluster, CRLF", Fidelity::RecordMultiset, s.as_bytes(), &got);
}

/// Cluster does not store the '+' line's content, so a `+id` separator cannot be
/// reproduced. Refuse it rather than silently rewrite it to a bare '+'.
#[test]
fn cluster_refuses_a_plus_line_that_repeats_the_id() {
    let d = TempDir::new().unwrap();
    let input = d.path().join("in.fastq");
    let mut s = String::new();
    for i in 0..400usize {
        s.push_str(&format!("@r{i}\nACGTACGTAC\n+r{i}\nIIIIIIIIII\n"));
    }
    fs::write(&input, &s).unwrap();

    let sub = d.path().join("wdir");
    fs::create_dir_all(&sub).unwrap();
    let cfg = CompressConfig {
        input: vec![input],
        output: d.path().join("c.qz"),
        working_dir: sub,
        threads: 2,
        cluster: Some(ClusterOptions::default()),
        force: true,
        ..CompressConfig::default()
    };
    let err = qz_lib::compression::compress(&cfg)
        .expect_err("a '+id' separator must be refused in cluster mode");
    let msg = err.to_string();
    assert!(msg.contains("separator"), "error must name the separator: {msg}");
    assert!(msg.contains("--cluster"), "error must say which mode: {msg}");
}

/// Review 2026-09-05, finding 2. Cluster's reader returned a terminator's byte COUNT, and
/// `peek_text_layout` only ever reads the FIRST record — so a later record with a different
/// ending was re-emitted at the same length with different bytes. A `\n` in a CRLF file
/// came back as `\r`, and a `\r\r` came back as `\r\n`. Neither the output length nor
/// cluster's deep verify could see it: that checksum hashes header/sequence/quality, not
/// the terminators.
#[test]
fn cluster_refuses_a_late_line_ending_that_differs_from_the_first() {
    let td = TempDir::new().unwrap();
    let d = td.path();
    let first = b"@r0\r\nACGT\r\n+\r\nIIII\r\n";

    let attempt = |name: &str, tail: &[u8]| -> anyhow::Result<()> {
        let input = d.join(format!("{name}.fastq"));
        fs::write(&input, [first.as_slice(), tail].concat()).unwrap();
        let sub = d.join(format!("{name}_wdir"));
        fs::create_dir_all(&sub).unwrap();
        qz_lib::compression::compress(&CompressConfig {
            input: vec![input],
            output: d.join(format!("{name}.qz")),
            working_dir: sub,
            threads: 1,
            cluster: Some(ClusterOptions::default()),
            force: true,
            ..CompressConfig::default()
        })
    };

    // Control: a uniform CRLF file whose LAST record stops at a bare `\r` is SUPPORTED —
    // that half-terminator is exactly what the v5 footer records. Refusing it would make
    // this test pass for the wrong reason.
    attempt("ok_bare_cr", b"@r1\r\nTGCA\r\n+\r\nJJJJ\r").expect("a short final terminator is supported");
    attempt("ok_full", b"@r1\r\nTGCA\r\n+\r\nJJJJ\r\n").expect("a fully terminated CRLF file must compress");

    for (name, tail, why) in [
        ("mixed_lf", b"@r1\r\nTGCA\r\n+\r\nJJJJ\n".as_slice(), "a later LF in a CRLF file"),
        ("double_cr", b"@r1\r\nTGCA\r\n+\r\nJJJJ\r\r".as_slice(), "a malformed CR run"),
    ] {
        let err = attempt(name, tail).expect_err(&format!("{why} must be refused")).to_string();
        assert!(
            err.contains("line ending") || err.contains("line terminator"),
            "{why}: refused for the wrong reason: {err}"
        );
    }
}
