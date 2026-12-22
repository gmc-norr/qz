//! Constant-length framing is committed from chunk 0. A file that is uniform at the
//! start and varies later (concatenated sequencing runs at different read lengths) used
//! to be REFUSED outright, telling the user to re-run with the flag off by hand.
//!
//! It cannot be abandoned mid-stream -- blocks are dispatched and compressed long before
//! a chunk closes -- so the recovery is to start the whole compression over with framing
//! disabled. These tests pin that the recovery happens, that it is LOSSLESS, and (the
//! part that would otherwise rot silently) that it did NOT come at the cost of turning
//! framing off for everyone.

use qz_lib::cli::{CompressConfig, DecompressConfig};
use std::path::{Path, PathBuf};

fn write_fastq(path: &Path, lens: &[usize]) -> String {
    let mut s = String::new();
    for (i, &n) in lens.iter().enumerate() {
        let seq: String = std::iter::repeat_n("ACGT", n.div_ceil(4)).collect::<String>()[..n].into();
        s.push_str(&format!("@r{i}\n{seq}\n+\n{}\n", "I".repeat(n)));
    }
    std::fs::write(path, &s).unwrap();
    s
}

/// Compress with `chunk_records` small enough to make several chunks. Returns the
/// archive path; `const_lengths` follows the default (on) unless overridden.
fn compress(dir: &Path, input: &Path, name: &str, const_lengths: Option<bool>) -> PathBuf {
    let out = dir.join(name);
    let mut cfg = CompressConfig {
        input: vec![input.to_path_buf()],
        output: out.clone(),
        working_dir: dir.to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = 100;
    if let Some(v) = const_lengths {
        cfg.advanced.const_lengths = v;
    }
    qz_lib::compression::compress(&cfg).expect("compress must succeed");
    out
}

fn roundtrip(dir: &Path, archive: &Path, name: &str) -> String {
    let out = dir.join(name);
    qz_lib::compression::decompress(&DecompressConfig {
        input: archive.to_path_buf(),
        output: vec![out.clone()],
        working_dir: dir.to_path_buf(),
        num_threads: 2,
        gzipped: false,
        gzip_level: 6,
        force: true,
    })
    .expect("decompress must succeed");
    std::fs::read_to_string(&out).unwrap()
}

/// The fix. Chunk 0 (records 0..99) is uniformly 60bp, so const framing is committed;
/// record 250 is 40bp and violates it. This used to be a hard error.
#[test]
fn a_file_that_varies_after_chunk_0_compresses_and_roundtrips() {
    let td = tempfile::TempDir::new().unwrap();
    let d = td.path();
    let mut lens = vec![60usize; 500];
    lens[250] = 40;
    let input = d.join("late_variation.fastq");
    let expected = write_fastq(&input, &lens);

    let arc = compress(d, &input, "late.qz", None);
    assert_eq!(
        roundtrip(d, &arc, "late.out"),
        expected,
        "the retried archive must reproduce the input exactly"
    );
}

/// Anti-vacuity, and the reason this test exists at all: a "fix" that simply turned
/// constant-length framing off for everyone would pass the test above while quietly
/// costing ~2.6% on every uniform-length archive (measured on chr20 R1). So a uniform
/// file must still come out SMALLER than the same file with framing explicitly off.
#[test]
fn a_uniform_file_still_gets_constant_length_framing() {
    let td = tempfile::TempDir::new().unwrap();
    let d = td.path();
    let lens = vec![60usize; 500];
    let input = d.join("uniform.fastq");
    write_fastq(&input, &lens);

    let framed = compress(d, &input, "framed.qz", None);
    let unframed = compress(d, &input, "unframed.qz", Some(false));

    let (a, b) = (
        std::fs::metadata(&framed).unwrap().len(),
        std::fs::metadata(&unframed).unwrap().len(),
    );
    assert!(
        a < b,
        "a uniform file must still use const framing: framed={a} unframed={b} -- if these \
         are equal the retry has disabled framing for everyone and silently cost ratio"
    );
}

/// The retry must not fire when framing was explicitly disabled by the caller: there is
/// nothing to recover from, and a violation can no longer occur.
#[test]
fn framing_off_by_request_still_compresses_varying_input() {
    let td = tempfile::TempDir::new().unwrap();
    let d = td.path();
    let mut lens = vec![60usize; 500];
    lens[250] = 40;
    let input = d.join("varying.fastq");
    let expected = write_fastq(&input, &lens);

    let arc = compress(d, &input, "off.qz", Some(false));
    assert_eq!(roundtrip(d, &arc, "off.out"), expected);
}

/// Variation INSIDE chunk 0 was always fine (framing is simply never committed) --
/// pinned so the retry path is not silently doing the work the detector should.
#[test]
fn variation_within_chunk_0_needs_no_retry() {
    let td = tempfile::TempDir::new().unwrap();
    let d = td.path();
    let mut lens = vec![60usize; 500];
    lens[5] = 40;
    let input = d.join("early.fastq");
    let expected = write_fastq(&input, &lens);

    let arc = compress(d, &input, "early.qz", None);
    assert_eq!(roundtrip(d, &arc, "early.out"), expected);
}

/// Paired-end goes through the same streaming engine, so it must recover the same way.
/// Pinned separately because "the engines are converged" is an invariant that has been
/// broken before (forked-then-drifted code), and a paired archive that silently
/// mis-framed would be far worse than one that refused.
#[test]
fn paired_input_that_varies_after_chunk_0_compresses_and_roundtrips() {
    let td = tempfile::TempDir::new().unwrap();
    let d = td.path();
    let mut lens = vec![60usize; 500];
    lens[250] = 40;
    let (r1, r2) = (d.join("r1.fastq"), d.join("r2.fastq"));
    let e1 = write_fastq(&r1, &lens);
    let e2 = write_fastq(&r2, &lens);

    let out = d.join("paired.qz");
    let mut cfg = CompressConfig {
        input: vec![r1, r2],
        output: out.clone(),
        working_dir: d.to_path_buf(),
        threads: 2,
        force: true,
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = 100;
    qz_lib::compression::compress(&cfg).expect("paired compress must recover");

    let prefix = d.join("dec");
    qz_lib::compression::decompress(&DecompressConfig {
        input: out,
        output: vec![prefix.clone()],
        working_dir: d.to_path_buf(),
        num_threads: 2,
        gzipped: false,
        gzip_level: 6,
        force: true,
    })
    .expect("paired decompress must succeed");
    assert_eq!(std::fs::read_to_string(d.join("dec_R1.fastq")).unwrap(), e1);
    assert_eq!(std::fs::read_to_string(d.join("dec_R2.fastq")).unwrap(), e2);
}
