use qz_lib::cli::{
    AdvancedOptions, CompressConfig, DecompressConfig, QualityCompressor, QualityMode,
};
use roundtrip_oracle::{Fidelity, assert_roundtrip};
use std::fs;
use tempfile::TempDir;

/// Standard multi-read test data for roundtrip tests.
const MULTI_READ_DATA: &str = "\
@read1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n\
@read2\nTGCATGCATGCATGCA\n+\nHHHHHHHHHHHHHHHH\n\
@read3\nAAAACCCCGGGGTTTT\n+\nBBBBBBBBBBBBBBBB\n";

/// Roundtrip helper: compress with given config overrides, decompress, and return the
/// (original, decompressed) RAW BYTES. Bytes, not `String`s: the terminator that a
/// `str::lines()` comparison cannot see is exactly what these tests must be able to
/// compare.
fn roundtrip_bytes(
    test_data: &str,
    config_fn: impl FnOnce(&mut CompressConfig),
) -> (Vec<u8>, Vec<u8>) {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let mut compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    config_fn(&mut compress_args);

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let output_fastq = temp_path.join("output.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    let original = fs::read(&input_fastq).unwrap();
    let decompressed = fs::read(&output_fastq).unwrap();
    (original, decompressed)
}

/// Same roundtrip, decoded as UTF-8, for the tests that INSPECT the output
/// (`contains`, header counts) rather than compare it against the input.
fn roundtrip(test_data: &str, config_fn: impl FnOnce(&mut CompressConfig)) -> (String, String) {
    let (original, decompressed) = roundtrip_bytes(test_data, config_fn);
    (
        String::from_utf8(original).expect("input FASTQ is UTF-8"),
        String::from_utf8(decompressed).expect("decoded FASTQ is UTF-8"),
    )
}

/// Roundtrip helper asserting the shared oracle's strongest level: every byte of
/// the decoded stream, line terminators and final newline included.
///
/// (It used to compare `original.lines()` against `decompressed.lines()`, which
/// silently accepts `\r\n` becoming `\n` and a dropped final newline.)
fn roundtrip_exact(test_data: &str, config_fn: impl FnOnce(&mut CompressConfig)) {
    let (original, decompressed) = roundtrip_bytes(test_data, config_fn);
    assert_roundtrip(
        "qz single-end, lossless quality",
        Fidelity::ByteExact,
        &original,
        &decompressed,
    );
}

/// Helper to create default DecompressConfig
fn decompress_args(
    input: std::path::PathBuf,
    output: std::path::PathBuf,
    working_dir: std::path::PathBuf,
) -> DecompressConfig {
    DecompressConfig {
        input,
        output: vec![output],
        working_dir,
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: false,
    }
}

#[test]
fn test_decompress_refuses_to_overwrite_without_force() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("in.fastq");
    fs::write(&input_fastq, "@r1\nACGT\n+\nIIII\n").unwrap();
    let archive = temp_path.join("a.qz");
    let cfg = CompressConfig {
        input: vec![input_fastq],
        output: archive.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&cfg).unwrap();

    let out = temp_path.join("out.fastq");
    fs::write(&out, "existing").unwrap();

    // Without force: refuse and leave the existing file untouched.
    let mut d = decompress_args(archive.clone(), out.clone(), temp_path.clone());
    assert!(qz_lib::compression::decompress(&d).is_err());
    assert_eq!(fs::read_to_string(&out).unwrap(), "existing");

    // With force: overwrite.
    d.force = true;
    qz_lib::compression::decompress(&d).unwrap();
    assert!(fs::read_to_string(&out).unwrap().contains("ACGT"));
}

#[test]
fn test_fast_verify_rejects_tampered_header_size() {
    // The buffered/fast-verify parser used to ignore the stored header_size while
    // the deep/streaming path trusts it as the data offset, so a tampered value
    // could pass fast verify yet fail to decompress. Fast verify must now reject it.
    let temp = TempDir::new().unwrap();
    let tp = temp.path().to_path_buf();
    let input = tp.join("in.fastq");
    fs::write(
        &input,
        "@r1\nACGTACGT\n+\nIIIIIIII\n@r2\nTTTTGGGG\n+\nHHHHHHHH\n",
    )
    .unwrap();
    let archive = tp.join("a.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: tp.clone(),
        threads: 1,
        ..CompressConfig::default()
    })
    .unwrap();

    // Sanity: untampered fast verify succeeds.
    let v_ok = qz_lib::cli::VerifyConfig {
        input: archive.clone(),
        working_dir: tp.clone(),
        num_threads: 1,
        fast: true,
    };
    assert!(qz_lib::compression::verify(&v_ok).is_ok());

    // Tamper the stored header_size (u32 LE at byte offset 4) by +1.
    let mut bytes = fs::read(&archive).unwrap();
    let hs = u32::from_le_bytes(bytes[4..8].try_into().unwrap());
    bytes[4..8].copy_from_slice(&(hs + 1).to_le_bytes());
    let tampered = tp.join("tampered.qz");
    fs::write(&tampered, &bytes).unwrap();

    // Fast verify must now reject, consistent with the deep decode path.
    let v_bad = qz_lib::cli::VerifyConfig {
        input: tampered.clone(),
        working_dir: tp.clone(),
        num_threads: 1,
        fast: true,
    };
    assert!(
        qz_lib::compression::verify(&v_bad).is_err(),
        "fast verify must reject a tampered header_size"
    );
    // And decompression must also fail (no silent fast/deep divergence).
    let d = decompress_args(tampered, tp.join("out.fastq"), tp.clone());
    assert!(qz_lib::compression::decompress(&d).is_err());
}

#[test]
fn test_corrupt_archive_does_not_destroy_existing_output() {
    // Decompress writes to a sibling temp and renames on success, so a corrupt
    // archive must neither leave a partial output nor (with --force) destroy a
    // pre-existing valid file at the target path.
    let temp = TempDir::new().unwrap();
    let tp = temp.path().to_path_buf();
    let input = tp.join("in.fastq");
    fs::write(
        &input,
        "@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n@r2\nTTTTGGGGAAAA\n+\nHHHHHHHHHHHH\n",
    )
    .unwrap();
    let archive = tp.join("a.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: tp.clone(),
        threads: 1,
        ..CompressConfig::default()
    })
    .unwrap();

    // Corrupt a byte deep in the archive body (a compressed stream byte) so decode
    // fails partway, after the output writer would have been opened.
    let mut bytes = fs::read(&archive).unwrap();
    let n = bytes.len();
    bytes[n - 4] ^= 0xFF;
    let corrupt = tp.join("corrupt.qz");
    fs::write(&corrupt, &bytes).unwrap();

    // Case 1: no existing output — a failed decode must leave the target absent.
    let out = tp.join("out.fastq");
    let d = decompress_args(corrupt.clone(), out.clone(), tp.clone());
    assert!(qz_lib::compression::decompress(&d).is_err());
    assert!(
        !out.exists(),
        "corrupt-archive decode left a partial output file"
    );

    // Case 2: a valid existing output with --force must survive a failed decode.
    fs::write(&out, "PRESERVE ME").unwrap();
    let mut d = decompress_args(corrupt, out.clone(), tp.clone());
    d.force = true;
    assert!(qz_lib::compression::decompress(&d).is_err());
    assert_eq!(fs::read_to_string(&out).unwrap(), "PRESERVE ME");
}

/// Wrapped (multi-line) FASTA — the standard form: every reference genome is wrapped at
/// 60 or 70 columns. Decode used to reflow every sequence onto ONE line, so a 62-byte file
/// came back as 59 with compress exiting 0. The v5 footer now carries the wrap width.
///
/// The shapes here are the ones that broke earlier designs:
///   * `short_first` — the first record is SHORTER than the wrap width, so it looks
///     unwrapped. This is why the width cannot live in the front header, which is written
///     before any record is read and can only consult a peek of record 1.
///   * `exact` — the last line is exactly the wrap width, so `div_ceil` must not invent a
///     trailing empty line.
///   * `no_sequence` — a header followed straight by the next header. The header's own
///     terminator ends the record; emitting an empty sequence line added a byte.
///   * `crlf` — the wrap interacts with the two-byte line ending and the size table.
///   * `unterminated` — wrapping plus the final-terminator rule in one file.
#[test]
fn wrapped_fasta_round_trips_byte_identically() {
    for (name, data) in [
        ("wrapped", ">seq1 desc\nACGTACGTAC\nGTACGTACGT\nACGT\n>seq2\nTTTTGGGGCC\nCCAAAA\n"),
        ("flat", ">seq1\nACGTACGTACGTACGTACGT\n>seq2\nTTTTGGGGCCCCAAAA\n"),
        ("short_first", ">short\nACGT\n>long\nAAAAAAAAAA\nCCCCCCCCCC\nGG\n"),
        ("exact", ">a\nAAAAAAAAAA\nCCCCCCCCCC\n"),
        ("no_sequence", ">empty\n>b\nAAAAAAAAAA\nCC\n"),
        ("crlf", ">a\r\nAAAAAAAAAA\r\nCC\r\n"),
        ("unterminated", ">a\nAAAAAAAAAA\nCC"),
    ] {
        let (input, output) = roundtrip_bytes(data, |c| {
            c.fasta = true;
        });
        assert_eq!(
            input, output,
            "[{name}] wrapped FASTA must round-trip byte for byte (in {} bytes, out {})",
            input.len(),
            output.len()
        );
    }
}

/// FASTA qz cannot reproduce is REFUSED, not silently reflowed. One wrap width is stored
/// per archive, so anything that needs more than one is rejected at ingestion.
///
/// The controls above matter as much: a fix that refused everything would pass this test.
#[test]
fn fasta_that_cannot_be_reproduced_is_refused() {
    for (name, data, want) in [
        ("irregular", ">a\nAAAAAAAAAA\nCCCC\nGGGGGGGGGG\n", "not uniformly wrapped"),
        ("mixed_widths", ">a\nAAAAAAAAAA\nCC\n>b\nGGGGG\nTT\n", "mixed wrap widths"),
        ("late_long_line", ">a\nAAAAA\nCC\n>b\nGGGGGGGGGGGG\n", "wrap width"),
        ("blank_sequence_line", ">a\nAAAAA\nCC\n>b\n\nGG\n", "empty sequence line"),
    ] {
        let temp = TempDir::new().unwrap();
        let input = temp.path().join("in.fa");
        fs::write(&input, data).unwrap();
        let mut cfg = CompressConfig {
            input: vec![input],
            output: temp.path().join("out.qz"),
            working_dir: temp.path().to_path_buf(),
            threads: 1,
            force: true,
            ..CompressConfig::default()
        };
        cfg.fasta = true;
        let err = qz_lib::compression::compress(&cfg)
            .expect_err(&format!("[{name}] must be refused, not silently reflowed"))
            .to_string();
        assert!(err.contains(want), "[{name}] wrong refusal: {err}");
    }
}

#[test]
fn test_fasta_roundtrip_byte_exact() {
    // FASTA input must round-trip byte-exact as FASTA (no quality lines).
    // The archive records a FASTA flag so decompress emits FASTA, not FASTQ.
    let data = ">seq1\nACGTACGT\n>seq2 some description\nTTTTGGGG\n>seq3\nAAAACCCC\n";
    roundtrip_exact(data, |c| {
        c.fasta = true;
    });
}

#[test]
fn test_fasta_illumina_shaped_headers_byte_exact() {
    // Regression: a '>'-prefixed FASTA header that is Casava/Illumina-shaped
    // (7 colon fields, numeric lane/tile/x/y) used to be misclassified by the
    // default columnar header path, which strips only '@' and re-adds a literal
    // '@' on decode — corrupting '>id' into '@>id'. Must round-trip byte-exact.
    let data = ">INSTR:RUN:FLOWCELL:1:1000:2000:3000 desc\nACGTACGT\n\
                >INSTR:RUN:FLOWCELL:1:1001:2001:3001 desc\nTTTTGGGG\n";
    roundtrip_exact(data, |c| {
        c.fasta = true;
    });
}

#[test]
fn test_fasta_ultra_roundtrip_byte_exact() {
    // Regression: the ultra/local-reorder path writes its own archive header and
    // used to hardcode the flags byte to 0, dropping FLAG_FASTA. A FASTA archive
    // produced with --ultra then decompressed as FASTQ (with synthesized empty
    // quality / '+' separator lines). FASTA must round-trip as FASTA on every
    // compress path, including ultra.
    let mut data = String::new();
    for i in 0..2000 {
        data.push_str(&format!(">r{i}\nACGTACGTACGTACGT\n"));
    }
    roundtrip_exact(&data, |c| {
        c.fasta = true;
        c.ultra = Some(0);
    });
}

#[test]
fn test_large_fasta_roundtrip() {
    // Regression: `--fasta` on >= MIN_READS_QUALITY_CTX (100k) records used to
    // crash because the Auto quality compressor selected a context-modeled quality
    // codec, which then errored on the empty quality alphabet ("no quality symbols
    // found"). FASTA forces `no_quality` (→ BSC), so it must compress and decompress
    // (as FASTA) without error at any size, with every header and sequence intact.
    const N: u32 = 100_001;
    let mut data = String::with_capacity(N as usize * 12);
    for i in 0..N {
        data.push_str(">r");
        data.push_str(&i.to_string());
        data.push_str("\nACGTACGT\n");
    }
    let (_original, decompressed) = roundtrip(&data, |c| {
        c.fasta = true;
    });
    // Every FASTA header and its sequence must be present after roundtrip.
    let ids: Vec<&str> = decompressed
        .lines()
        .filter(|l| l.starts_with('>'))
        .collect();
    assert_eq!(ids.len(), N as usize, "all FASTA headers must survive");
    assert_eq!(ids[0], ">r0");
    assert_eq!(ids[N as usize - 1], ">r100000");
    assert_eq!(
        decompressed.matches("ACGTACGT").count(),
        N as usize,
        "all sequences must survive"
    );
}

/// Regression: `qz merge` folding `fasta_max_line` across shards.
///
/// A wrapped FASTA archive's `parse` requires `fasta_max_line == fasta_wrap_width` (see
/// the field doc on `ChunkDirectory::fasta_max_line`). `merge_single_core` used to write
/// the merged directory with `fasta_max_line` hardcoded to `0` instead of folded from the
/// shards, so a merge of two wrap-width-4 FASTA shards produced `fasta_wrap_width: 4,
/// fasta_max_line: 0` — an archive `merge` happily wrote (exit 0) that its own `parse`
/// then refused to decode. Both shards below have variable per-record sequence lengths
/// (9 vs 6 bases, 10 vs 7 bases) so const-length framing stays off; if the two shards
/// disagreed on framing instead, merge would refuse earlier for an unrelated reason
/// ("incompatible archive configs (front headers differ)"), which would not exercise
/// this bug at all.
#[test]
fn merging_two_equally_wrapped_fasta_shards_produces_a_decodable_archive() {
    let temp = TempDir::new().unwrap();
    let tp = temp.path().to_path_buf();

    let shard1 = ">a\nACGT\nACGT\nA\n>b\nACGT\nAC\n";
    let shard2 = ">c\nACGT\nACGT\nAC\n>d\nACGT\nACG\n";

    let compress_fasta = |data: &str, name: &str| -> std::path::PathBuf {
        let input = tp.join(format!("{name}.fa"));
        fs::write(&input, data).unwrap();
        let archive = tp.join(format!("{name}.qz"));
        let mut cfg = CompressConfig {
            input: vec![input],
            output: archive.clone(),
            working_dir: tp.clone(),
            threads: 1,
            force: true,
            ..CompressConfig::default()
        };
        cfg.fasta = true;
        qz_lib::compression::compress(&cfg).unwrap();
        archive
    };

    let s1 = compress_fasta(shard1, "s1");
    let s2 = compress_fasta(shard2, "s2");

    let merged = tp.join("merged.qz");
    qz_lib::compression::merge_single_end_archives_to_path(&[s1, s2], &merged, true)
        .expect("merge itself must succeed");

    let output = tp.join("merged_out.fa");
    qz_lib::compression::decompress(&decompress_args(merged, output.clone(), tp.clone()))
        .expect("merged archive must be decodable, not just mergeable");

    let mut expected = shard1.as_bytes().to_vec();
    expected.extend_from_slice(shard2.as_bytes());
    let actual = fs::read(&output).unwrap();
    assert_eq!(
        expected, actual,
        "merged archive must decode to shard1 ++ shard2 byte-for-byte"
    );
}

/// The behaviour this branch exists to add: a zero-width shard (no record in it ever
/// wrapped) adopting a wrapped shard's width, rather than being refused outright — see
/// `common_fasta_layout`'s doc on `ChunkDirectory::fasta_max_line`.
///
/// The sibling test above only covers two shards that already agree on a non-zero width;
/// it cannot exercise the width-0-adopts-W path at all. Both shards below have variable
/// per-record sequence lengths (3 vs 2 bases, 9 vs 6 bases) so const-length framing stays
/// off; if the two shards disagreed on framing instead, merge would refuse earlier for an
/// unrelated reason ("incompatible archive configs (front headers differ)"), which would
/// not exercise this path at all.
#[test]
fn merging_a_flat_shard_into_a_wrapped_one_adopts_the_width_losslessly() {
    let temp = TempDir::new().unwrap();
    let tp = temp.path().to_path_buf();

    let shard1 = ">a\nACG\n>b\nAC\n";
    let shard2 = ">c\nACGT\nACGT\nA\n>d\nACGT\nAC\n";

    let compress_fasta = |data: &str, name: &str| -> std::path::PathBuf {
        let input = tp.join(format!("{name}.fa"));
        fs::write(&input, data).unwrap();
        let archive = tp.join(format!("{name}.qz"));
        let mut cfg = CompressConfig {
            input: vec![input],
            output: archive.clone(),
            working_dir: tp.clone(),
            threads: 1,
            force: true,
            ..CompressConfig::default()
        };
        cfg.fasta = true;
        qz_lib::compression::compress(&cfg).unwrap();
        archive
    };

    let s1 = compress_fasta(shard1, "s1");
    let s2 = compress_fasta(shard2, "s2");

    let merged = tp.join("merged.qz");
    qz_lib::compression::merge_single_end_archives_to_path(&[s1, s2], &merged, true)
        .expect("merge itself must succeed");

    let output = tp.join("merged_out.fa");
    qz_lib::compression::decompress(&decompress_args(merged, output.clone(), tp.clone()))
        .expect("merged archive must be decodable, not just mergeable");

    let mut expected = shard1.as_bytes().to_vec();
    expected.extend_from_slice(shard2.as_bytes());
    let actual = fs::read(&output).unwrap();
    assert_eq!(
        expected, actual,
        "merged archive must decode to shard1 ++ shard2 byte-for-byte"
    );
}

#[test]
fn test_compress_decompress_roundtrip() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("test_input.fastq");
    let test_data = "@read1\nACGTACGT\n+\nIIIIIIII\n@read2\nTGCATGCA\n+\nHHHHHHHH\n";
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let output_fastq = temp_path.join("decompressed.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    assert!(output_fastq.exists());

    assert_roundtrip(
        "qz single-end, default options",
        Fidelity::ByteExact,
        &fs::read(&input_fastq).unwrap(),
        &fs::read(&output_fastq).unwrap(),
    );
}

#[test]
fn test_decompress_gzipped_output() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("test_input.fastq");
    let test_data = "@read1\nACGTACGT\n+\nIIIIIIII\n";
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    let output_fastq = temp_path.join("decompressed.fastq.gz");
    let d_args = DecompressConfig {
        input: archive_path,
        output: vec![output_fastq.clone()],
        working_dir: temp_path,
        num_threads: 1,
        gzipped: true,
        gzip_level: 6,
        force: false,
    };
    qz_lib::compression::decompress(&d_args).unwrap();

    assert!(output_fastq.exists());

    let data = fs::read(&output_fastq).unwrap();
    assert!(data.len() >= 2);
    assert_eq!(data[0], 0x1f);
    assert_eq!(data[1], 0x8b);
}

#[test]
fn test_decompress_no_quality() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("test_input.fastq");
    let test_data = "@read1\nACGTACGT\n+\nIIIIIIII\n";
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        no_quality: true,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    let output_fastq = temp_path.join("decompressed.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    let content = fs::read_to_string(&output_fastq).unwrap();
    // Discarding quality changes the OUTPUT FORMAT: a FASTQ quality line must match
    // its sequence length, so a quality-less record cannot be valid FASTQ. The archive
    // is written as FASTA and decodes to '>id' + sequence, two lines.
    assert_eq!(content, ">read1\nACGTACGT\n");
    assert!(!content.contains("IIIIIIII"));
}

// ========================================
// ERROR HANDLING TESTS
// ========================================

#[test]
fn test_empty_file() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("empty.fastq");
    fs::write(&input_fastq, "").unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };

    // Empty file should either compress successfully to an empty archive,
    // or return a clear error — both are acceptable.
    let result = qz_lib::compression::compress(&compress_args);
    match result {
        Ok(()) => {
            assert!(
                archive_path.exists(),
                "Empty archive should exist after successful compress"
            );
        }
        Err(e) => {
            let msg = e.to_string().to_lowercase();
            assert!(
                msg.contains("empty") || msg.contains("no reads") || msg.contains("0 reads"),
                "Empty file error should mention emptiness, got: {}",
                msg
            );
        }
    }
}

#[test]
fn test_single_read() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("single.fastq");
    fs::write(&input_fastq, "@read1\nACGT\n+\nIIII\n").unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let output_fastq = temp_path.join("output.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    let content = fs::read_to_string(&output_fastq).unwrap();
    assert!(content.contains("read1"));
    assert!(content.contains("ACGT"));
}

#[test]
fn test_long_read() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let long_seq = "ACGT".repeat(250);
    let long_qual = "I".repeat(1000);
    let fastq_data = format!("@long_read\n{}\n+\n{}\n", long_seq, long_qual);

    let input_fastq = temp_path.join("long.fastq");
    fs::write(&input_fastq, fastq_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let output_fastq = temp_path.join("output.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    let content = fs::read_to_string(&output_fastq).unwrap();
    assert!(content.contains(&long_seq));
}

#[test]
fn test_reads_with_n_bases() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let test_data = "@read1\nACGTNNNNACGT\n+\nIIII####IIII\n@read2\nNNNNNNNN\n+\n########\n";
    let input_fastq = temp_path.join("with_n.fastq");
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let output_fastq = temp_path.join("output.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    let content = fs::read_to_string(&output_fastq).unwrap();
    assert!(content.contains("ACGTNNNNA")); // N bases should be preserved
}

// ========================================
// QUALITY MODE TESTS
// ========================================

#[test]
fn test_illumina_binning_roundtrip() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let test_data = "@read1\nACGTACGT\n+\nIIHHGGFF\n";
    let input_fastq = temp_path.join("test.fastq");
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        quality_mode: QualityMode::IlluminaBin,
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let output_fastq = temp_path.join("output.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    assert!(output_fastq.exists());
    // Illumina binning is lossy on QUALITY ONLY: the header, the sequence, the
    // separator and every line terminator still owe byte-exactness, and the
    // binned quality still owes its original length.
    assert_roundtrip(
        "qz single-end, QualityMode::IlluminaBin",
        Fidelity::LossyQuality,
        &fs::read(&input_fastq).unwrap(),
        &fs::read(&output_fastq).unwrap(),
    );
}

#[test]
fn test_binary_quality_roundtrip() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let test_data = "@read1\nACGTACGT\n+\nIIHHGGFF\n";
    let input_fastq = temp_path.join("test.fastq");
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        quality_mode: QualityMode::Binary,
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let output_fastq = temp_path.join("output.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    assert!(output_fastq.exists());
    // Binary quality is lossy on QUALITY ONLY — same contract as IlluminaBin.
    assert_roundtrip(
        "qz single-end, QualityMode::Binary",
        Fidelity::LossyQuality,
        &fs::read(&input_fastq).unwrap(),
        &fs::read(&output_fastq).unwrap(),
    );
}

// ========================================
// MULTI-THREADING TEST
// ========================================

#[test]
fn test_multithreading_deterministic() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let test_data = "@read1\nACGTACGT\n+\nIIIIIIII\n".repeat(100);
    let input_fastq = temp_path.join("test.fastq");
    fs::write(&input_fastq, &test_data).unwrap();

    // Compress with 1 thread
    let archive1 = temp_path.join("test1.qz");
    let compress_args1 = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive1.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args1).unwrap();

    // Compress with 4 threads
    let archive2 = temp_path.join("test2.qz");
    let compress_args2 = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive2.clone(),
        working_dir: temp_path.clone(),
        threads: 4,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args2).unwrap();

    // Decompress both
    let output1 = temp_path.join("output1.fastq");
    let output2 = temp_path.join("output2.fastq");

    qz_lib::compression::decompress(&decompress_args(
        archive1,
        output1.clone(),
        temp_path.clone(),
    ))
    .unwrap();
    qz_lib::compression::decompress(&decompress_args(archive2, output2.clone(), temp_path))
        .unwrap();

    // Both should produce identical output
    let content1 = fs::read_to_string(&output1).unwrap();
    let content2 = fs::read_to_string(&output2).unwrap();
    assert_eq!(
        content1, content2,
        "Multi-threaded compression should produce same output as single-threaded"
    );
}

// ========== ERROR HANDLING TESTS ==========

#[test]
fn test_decompress_truncated_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    // Create a valid archive
    let input_fastq = temp_path.join("test_input.fastq");
    let test_data = "@read1\nACGTACGT\n+\nIIIIIIII\n@read2\nTGCATGCA\n+\nHHHHHHHH\n";
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    // Truncate to half size
    let archive_data = fs::read(&archive_path).unwrap();
    let truncated_path = temp_path.join("truncated.qz");
    fs::write(&truncated_path, &archive_data[..archive_data.len() / 2]).unwrap();

    let output_fastq = temp_path.join("output.fastq");
    let result =
        qz_lib::compression::decompress(&decompress_args(truncated_path, output_fastq, temp_path));
    assert!(
        result.is_err(),
        "Decompressing a truncated archive should fail"
    );
}

#[test]
fn test_decompress_corrupted_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    // Create a valid archive
    let input_fastq = temp_path.join("test_input.fastq");
    let test_data = "@read1\nACGTACGT\n+\nIIIIIIII\n@read2\nTGCATGCA\n+\nHHHHHHHH\n";
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    // Corrupt bytes in the data section
    let mut archive_data = fs::read(&archive_path).unwrap();
    let mid = archive_data.len() / 2;
    for i in mid..std::cmp::min(mid + 32, archive_data.len()) {
        archive_data[i] ^= 0xFF;
    }
    let corrupted_path = temp_path.join("corrupted.qz");
    fs::write(&corrupted_path, &archive_data).unwrap();

    let output_fastq = temp_path.join("output.fastq");
    let result =
        qz_lib::compression::decompress(&decompress_args(corrupted_path, output_fastq, temp_path));
    assert!(
        result.is_err(),
        "Decompressing a corrupted archive should fail"
    );
}

#[test]
fn test_decompress_zero_byte_file() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let empty_archive = temp_path.join("empty.qz");
    fs::write(&empty_archive, b"").unwrap();

    let output_fastq = temp_path.join("output.fastq");
    let result =
        qz_lib::compression::decompress(&decompress_args(empty_archive, output_fastq, temp_path));
    assert!(
        result.is_err(),
        "Decompressing a zero-byte file should fail"
    );
}

#[test]
fn test_fqzcomp_quality_roundtrip() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("test_input.fastq");
    // Multiple reads with varying quality profiles to test mean-quality sorting
    let test_data = "@read1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n\
                     @read2\nTGCATGCATGCATGCA\n+\n!!!!!!!!!!!!!!!!\n\
                     @read3\nAAAACCCCGGGGTTTT\n+\nFFFFFFFFFFFFFFFF\n\
                     @read4\nACGTTGCAACGTTGCA\n+\nHHHHAAAAHHHHAAAA\n\
                     @read5\nGGGGCCCCAAAATTTT\n+\nBBBBBBBBBBBBBBBB\n";
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        advanced: AdvancedOptions {
            quality_compressor: QualityCompressor::Fqzcomp,
            ..Default::default()
        },
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let output_fastq = temp_path.join("decompressed.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    assert!(output_fastq.exists());

    assert_roundtrip(
        "qz single-end, fqzcomp quality codec",
        Fidelity::ByteExact,
        &fs::read(&input_fastq).unwrap(),
        &fs::read(&output_fastq).unwrap(),
    );
}

#[test]
fn test_fqzcomp_quality_record_capped_multiblock_roundtrip() {
    // Force the single-end fqz quality encoder to emit MORE THAN ONE
    // record-capped block by lowering `quality_ctx_block_size` below the read
    // count, then assert byte-identical roundtrip through the real chunked
    // compress/decompress pipeline. This exercises the v4 multi-block decode
    // path over multiple independently-(locally-)sorted fqz blocks.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("test_input.fastq");
    // 50 reads, cap 10 -> 5 blocks. Vary quality per read so the per-block
    // local mean-quality sort actually permutes (and must be unsorted on decode).
    let mut data = String::new();
    for i in 0..50u32 {
        let q = (b'!' + (i % 40) as u8) as char;
        let qline: String = std::iter::repeat_n(q, 24).collect();
        data.push_str(&format!("@read{i}\nACGTACGTACGTACGTACGTACGT\n+\n{qline}\n"));
    }
    fs::write(&input_fastq, &data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        advanced: AdvancedOptions {
            quality_compressor: QualityCompressor::Fqzcomp,
            // Force >1 fqz block from only 50 reads.
            quality_ctx_block_size: 10,
            ..Default::default()
        },
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let output_fastq = temp_path.join("decompressed.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    let original = fs::read_to_string(&input_fastq).unwrap();
    let decompressed = fs::read_to_string(&output_fastq).unwrap();
    assert_eq!(
        original, decompressed,
        "record-capped multi-block fqz roundtrip must be byte-identical"
    );
}

#[test]
fn test_fqzcomp_quality_variable_length_streaming_roundtrip() {
    // Fqzcomp quality now decodes through the BOUNDED-STREAMING path.
    // With VARIABLE read lengths the archive
    // carries no constant-length optimization (const_seq_len == const_qual_len
    // == 0), so both the sequence and the fqz quality streams are decoded via
    // their per-record varint framing. Multi-block (cap < read count) + varying
    // lengths + varying quality exercises the StreamCodec::Fqz producer and the
    // QualityInput::Decoded raw-ASCII emit. Must be byte-identical.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("var_input.fastq");
    let mut data = String::new();
    for i in 0..60u32 {
        // Length varies 20..=49, so no constant-length framing.
        let len = 20 + (i % 30) as usize;
        let seq: String = (0..len)
            .map(|j| b"ACGT"[(j + i as usize) % 4] as char)
            .collect();
        // Quality varies per read AND within the read.
        let qline: String = (0..len)
            .map(|j| (b'!' + ((i as usize + j) % 40) as u8) as char)
            .collect();
        data.push_str(&format!("@read{i} extra\n{seq}\n+\n{qline}\n"));
    }
    fs::write(&input_fastq, &data).unwrap();

    let archive_path = temp_path.join("var.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        advanced: AdvancedOptions {
            quality_compressor: QualityCompressor::Fqzcomp,
            quality_ctx_block_size: 16, // 60 reads -> 4 blocks
            ..Default::default()
        },
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    let output_fastq = temp_path.join("var_out.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    assert_eq!(
        fs::read_to_string(&input_fastq).unwrap(),
        fs::read_to_string(&output_fastq).unwrap(),
        "variable-length multi-block fqz streaming roundtrip must be byte-identical"
    );
}

#[test]
fn test_sequence_hints_roundtrip() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("test_input.fastq");
    // Reads >= 21bp for valid syncmers, plus one short read to test 0xFF fallback
    let test_data = "\
@read1\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n\
@read2\nTGCATGCATGCATGCATGCATGCATGCATGCA\n+\nHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH\n\
@read3\nAAAACCCCGGGGTTTTAAAACCCCGGGGTTTT\n+\nBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBB\n\
@read4\nACGT\n+\nIIII\n";
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        advanced: AdvancedOptions {
            sequence_hints: true,
            ..Default::default()
        },
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    // Verify encoding_type byte is 4 (at offset 8, after v2 prefix)
    let archive_data = fs::read(&archive_path).unwrap();
    assert_eq!(
        archive_data[8], 4,
        "encoding_type should be 4 for sequence hints"
    );

    let output_fastq = temp_path.join("decompressed.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    assert!(output_fastq.exists());

    assert_roundtrip(
        "qz single-end, sequence hints (encoding type 4)",
        Fidelity::ByteExact,
        &fs::read(&input_fastq).unwrap(),
        &fs::read(&output_fastq).unwrap(),
    );
}

#[test]
fn test_rc_canon_roundtrip() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input_fastq = temp_path.join("test.fastq");

    // Create test data with reads that benefit from RC canonicalization
    fs::write(
        &input_fastq,
        "@read1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n\
         @read2\nACGTACGTACGTACGT\n+\nFFFFFFFFFFFFFFFF\n\
         @read3\nTTTTAAAACCCCGGGG\n+\nAAAAAAAAAAAAAAAA\n\
         @read4\nCCCCGGGGTTTTAAAA\n+\nBBBBBBBBBBBBBBBB\n",
    )
    .unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        advanced: AdvancedOptions {
            rc_canon: true,
            ..Default::default()
        },
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    // Verify encoding_type byte is 6 (at offset 8, after v2 prefix)
    let archive_data = fs::read(&archive_path).unwrap();
    assert_eq!(archive_data[8], 6, "encoding_type should be 6 for rc_canon");

    let output_fastq = temp_path.join("decompressed.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();

    assert!(output_fastq.exists());

    assert_roundtrip(
        "qz single-end, rc_canon (encoding type 6)",
        Fidelity::ByteExact,
        &fs::read(&input_fastq).unwrap(),
        &fs::read(&output_fastq).unwrap(),
    );
}

#[test]
fn test_rc_canon_roundtrip_lowercase_and_iupac() {
    // Regression: rc_canon previously used a complement that folded lowercase to
    // uppercase and non-ACGT (IUPAC) to N, silently corrupting soft-masked /
    // ambiguous reads when canonicalization reverse-complemented them. The fix
    // uses a case-preserving involution. Use revcomp-favoring reads (start with
    // T/G) so rc_flag=1 actually fires for the lowercase/IUPAC content.
    let data = "@r1\ntttggggcccaaaa\n+\nIIIIIIIIIIIIII\n\
                @r2\nttttacgtacgtRY\n+\nFFFFFFFFFFFFFF\n\
                @r3\ngggannnnttttac\n+\nAAAAAAAAAAAAAA\n\
                @r4\nNRYSWKMacgtTAC\n+\nBBBBBBBBBBBBBB\n";
    roundtrip_exact(data, |c| {
        c.advanced.rc_canon = true;
    });
}

#[test]
fn test_rc_canon_rejects_sequence_hints() {
    // Regression: rc_canon + sequence_hints was an accepted config that emitted a
    // hint byte the type-6 decoder never strips, silently corrupting every
    // sequence. Must be rejected at config validation.
    let data = "@r1\nACGTACGT\n+\nIIIIIIII\n";
    let temp = TempDir::new().unwrap();
    let tp = temp.path().to_path_buf();
    let input = tp.join("in.fastq");
    fs::write(&input, data).unwrap();
    let cfg = CompressConfig {
        input: vec![input.clone()],
        output: tp.join("out.qz"),
        working_dir: tp.clone(),
        threads: 1,
        advanced: AdvancedOptions {
            rc_canon: true,
            sequence_hints: true,
            ..Default::default()
        },
        ..CompressConfig::default()
    };
    assert!(
        qz_lib::compression::compress(&cfg).is_err(),
        "rc_canon + sequence_hints must be rejected"
    );
}

#[test]
fn test_ultra_roundtrip() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("test_input.fastq");
    let test_data = "\
@read1\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n\
@read2\nTGCATGCATGCATGCATGCATGCATGCATGCA\n+\nHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH\n\
@read3\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n\
@read4\nGGGGCCCCAAAATTTTGGGGCCCCAAAATTTT\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n\
@read5\nACGTACGTACGTACGTACGTACGTACGTACGA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n\
@read6\nTGCATGCATGCATGCATGCATGCATGCATGCT\n+\nHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH\n";
    fs::write(&input_fastq, test_data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ultra: Some(3),
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());

    let archive_data = fs::read(&archive_path).unwrap();
    assert_eq!(
        archive_data[8], 10,
        "encoding_type should be 10 (UltraBigBlock) for ultra"
    );

    let output_fastq = temp_path.join("decompressed.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .unwrap();
    assert!(output_fastq.exists());

    // Ultra preserves original order, so it owes a byte-exact stream.
    assert_roundtrip(
        "qz single-end, ultra (encoding type 10)",
        Fidelity::ByteExact,
        &fs::read(&input_fastq).unwrap(),
        &fs::read(&output_fastq).unwrap(),
    );
}

/// Ultra's reorder-local path stores each chunk's sequence stream in BSC blocks
/// capped at `max_seq_block_mb` (750 MB), so a realistic chunk produces a single
/// sequence block whose *decompressed* size far exceeds 64 MiB. Decompression
/// must accept such blocks. (Regression: the `BSC_MAX_BLOCK_LEN` = 64 MiB DoS
/// guard rejected them, making every ultra archive on non-trivial input
/// undecompressable — compress reported success but decompress failed with
/// "decompressed block size … exceeds maximum … (corrupt header)".)
///
/// We generate ~80 MB of sequence (> 64 MiB) in a single ultra level-1 chunk
/// (chunk_size = 1M reads) using long reads to keep the record count — and thus
/// the test's wall-clock — modest. Content is repetitive so BSC compresses it
/// fast; the block's recorded *decompressed* size is what trips the guard.
#[test]
fn test_ultra_large_sequence_block_roundtrip() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    // 130k reads × 600 bp = 78 MB of sequence in one chunk — comfortably over
    // the 64 MiB (67,112,960 B) BSC block cap.
    const N_READS: usize = 130_000;
    const READ_LEN: usize = 600;
    let bases = [b'A', b'C', b'G', b'T'];
    let mut data = Vec::with_capacity(N_READS * (READ_LEN * 2 + 32));
    for i in 0..N_READS {
        let seq: Vec<u8> = (0..READ_LEN).map(|j| bases[(i + j) % 4]).collect();
        data.extend_from_slice(format!("@read{i}\n").as_bytes());
        data.extend_from_slice(&seq);
        data.extend_from_slice(b"\n+\n");
        data.extend(std::iter::repeat_n(b'I', READ_LEN));
        data.push(b'\n');
    }

    let input_fastq = temp_path.join("big.fastq");
    fs::write(&input_fastq, &data).unwrap();

    let archive_path = temp_path.join("big.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 4,
        ultra: Some(1),
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();
    assert!(archive_path.exists());
    assert_eq!(
        fs::read(&archive_path).unwrap()[8],
        10,
        "encoding_type should be 10 (UltraBigBlock)"
    );

    let output_fastq = temp_path.join("big.out.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .expect("ultra decompress of a >64 MiB sequence block must succeed");

    let original = fs::read(&input_fastq).unwrap();
    let decompressed = fs::read(&output_fastq).unwrap();
    assert_eq!(
        original, decompressed,
        "ultra roundtrip must be byte-identical"
    );
}

#[test]
fn ultra_archive_is_ultra_big_block_encoding() {
    let dir = TempDir::new().unwrap();
    let p = dir.path().to_path_buf();
    let input = p.join("in.fastq");
    fs::write(&input, MULTI_READ_DATA).unwrap();
    let archive = p.join("a.qz");
    let cfg = CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: p,
        threads: 2,
        ultra: Some(1),
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&cfg).unwrap();
    assert_eq!(
        fs::read(&archive).unwrap()[8],
        10,
        "ultra must emit encoding_type 10"
    );
}

// ========================================
// BSC STATIC MODE TEST
// ========================================

#[test]
fn test_bsc_static_roundtrip() {
    roundtrip_exact(MULTI_READ_DATA, |c| {
        c.advanced.bsc_static = true;
    });
}

// ========================================
// CORRUPT ARCHIVE TESTS
// ========================================

#[test]
fn test_decompress_invalid_compressor_codes() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, "@r1\nACGT\n+\nIIII\n").unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    // Byte 11 is quality_compressor code (offset 3 in body, after 8-byte v2 prefix) -- set to invalid 99
    let mut data = fs::read(&archive_path).unwrap();
    data[11] = 99;
    let bad_path = temp_path.join("bad.qz");
    fs::write(&bad_path, &data).unwrap();

    let output = temp_path.join("out.fastq");
    let result = qz_lib::compression::decompress(&decompress_args(bad_path, output, temp_path));
    assert!(result.is_err(), "Invalid compressor code should fail");
}

#[test]
fn test_compress_refuses_to_overwrite_without_force() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, "@r1\nACGT\n+\nIIII\n").unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };

    qz_lib::compression::compress(&compress_args).unwrap();
    let original_size = fs::metadata(&archive_path).unwrap().len();

    // Second compress with the same output must refuse, not overwrite.
    let err = qz_lib::compression::compress(&compress_args).unwrap_err();
    let msg = format!("{err}");
    assert!(msg.contains("already exists"), "unexpected error: {msg}");
    assert_eq!(
        fs::metadata(&archive_path).unwrap().len(),
        original_size,
        "existing archive must be left untouched"
    );

    // With --force, it should overwrite cleanly.
    let mut forced = compress_args.clone();
    forced.force = true;
    qz_lib::compression::compress(&forced).unwrap();
    assert!(archive_path.exists());

    // And no .tmp sibling should be left behind on success.
    let tmp = archive_path.with_file_name("test.qz.tmp");
    assert!(!tmp.exists(), "tmp file should be cleaned up on success");
}

#[test]
fn test_decompress_detects_bit_flip_via_block_crc32() {
    // Flip a byte somewhere in the archive. The v4 per-block CRC32 (or the
    // block-length sanity check for header-field flips) must catch this with
    // a clear error — no silent wrong output and no cryptic block_info failure.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("input.fastq");
    // Need enough data that BSC produces a non-trivial compressed payload.
    let mut data = String::new();
    for i in 0..200 {
        data.push_str(&format!(
            "@r{i}\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
        ));
    }
    fs::write(&input_fastq, &data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    // Sanity check: untouched archive must decompress cleanly.
    let output = temp_path.join("ok.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path.clone(),
        output,
        temp_path.clone(),
    ))
    .unwrap();

    // Flip a single byte two-thirds of the way into the archive — inside
    // a compressed stream region. Depending on which field is flipped, the
    // decoder reports either a CRC32 mismatch (payload flip) or a block-size
    // sanity error (header field flip). Both indicate the corruption was caught.
    let mut bytes = fs::read(&archive_path).unwrap();
    let flip_pos = bytes.len() * 2 / 3;
    bytes[flip_pos] ^= 0xFF;
    let bad_path = temp_path.join("bad.qz");
    fs::write(&bad_path, &bytes).unwrap();

    let bad_output = temp_path.join("out.fastq");
    let result = qz_lib::compression::decompress(&decompress_args(bad_path, bad_output, temp_path));
    let err = result.expect_err("bit-flipped archive must error, not silently succeed");
    let msg = format!("{err:#}");
    // The bounded path may surface corruption as a CRC32 mismatch (payload flip),
    // a block-size sanity error (header-field flip: "extends past stream"), or a
    // BSC decompressor error ("truncated" / "corrupt"). All indicate the corruption
    // was caught — accept any of these diagnostic forms.
    assert!(
        msg.contains("CRC32 mismatch")
            || msg.contains("corrupt")
            || msg.contains("truncated")
            || msg.contains("extends past stream")
            || msg.contains("block"),
        "expected corruption-detection error, got: {msg}"
    );
}

#[test]
fn test_decompress_rejects_v2_archive_with_helpful_message() {
    // Construct a minimal byte buffer claiming to be a v2 archive. qz only reads
    // v5 chunk-major archives now, so any older/legacy version must be refused
    // with a clear recompress hint rather than fail deep inside the parser.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let bad_path = temp_path.join("v2.qz");
    // Magic "QZ", version=2, reserved=0, header_size=60 (enough to look plausible),
    // padded with zeros so the file is large enough to pass the initial size check.
    let mut data = vec![b'Q', b'Z', 2u8, 0u8];
    data.extend_from_slice(&60u32.to_le_bytes());
    data.resize(200, 0); // pad
    fs::write(&bad_path, &data).unwrap();

    let output = temp_path.join("out.fastq");
    let result = qz_lib::compression::decompress(&decompress_args(bad_path, output, temp_path));
    let err = result.expect_err("legacy (non-v5) archive must be rejected");
    let msg = format!("{err:#}");
    assert!(
        msg.contains("no longer supported"),
        "expected a legacy-archive recompress hint, got: {msg}"
    );
}

#[test]
fn test_verify_fast_rc_canon_truncation_fails() {
    // Round-5 fix: verify --fast previously returned OK when an rc_canon
    // (encoding_type=6) archive was truncated exactly before the 8-byte
    // rc_flags length field. That stream is REQUIRED to reconstruct
    // sequences, so missing-or-truncated is corruption, not a legitimate
    // skip-condition. Fast verify must now bail.
    let mut data = String::new();
    for i in 0..50 {
        data.push_str(&format!("@r{i}\nACGTACGTACGTACGT\n+\nIIHHJJBBCCDDEEFF\n"));
    }
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, &data).unwrap();

    let archive_path = temp_path.join("out.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        advanced: AdvancedOptions {
            rc_canon: true,
            ..Default::default()
        },
        ..CompressConfig::default()
    })
    .expect("rc_canon compression should succeed");

    // Truncate the archive just enough that the rc_flags length field is
    // missing. Read the v3 header to compute exactly where qualities end,
    // then truncate to that offset.
    let archive_bytes = fs::read(&archive_path).unwrap();
    // Use the documented v3 layout: prefix(8) + body. Strip enough that the
    // 8-byte rc_flags_len at the end is gone. We don't need a perfect cut —
    // any size where `q_end + 8 > data.len()` triggers the new check, so
    // cutting the trailing 9 bytes guarantees we land in the gap.
    let truncated = &archive_bytes[..archive_bytes.len() - 9];
    fs::write(&archive_path, truncated).unwrap();

    let result = qz_lib::compression::verify(&qz_lib::cli::VerifyConfig {
        input: archive_path,
        working_dir: temp_path,
        num_threads: 1,
        fast: true,
    });
    let err = result.expect_err("truncated rc_canon archive must fail fast verify");
    let msg = format!("{err:#}");
    // v4 archives bail with "rc_canon archive truncated"; v5 chunk-major
    // archives lose their trailing directory locator/footer when the tail is
    // cut, so truncation trips the footer/locator integrity gate instead. Both
    // are corruption — fast verify must bail either way.
    assert!(
        msg.contains("rc_canon archive truncated")
            || msg.contains("rc_flags")
            || msg.contains("footer")
            || msg.contains("locator")
            || msg.contains("too small"),
        "expected rc_canon truncation error, got: {msg}"
    );
}

#[test]
fn test_decompress_too_small_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let small_path = temp_path.join("small.qz");
    fs::write(&small_path, [0u8; 20]).unwrap();

    let output = temp_path.join("out.fastq");
    let result = qz_lib::compression::decompress(&decompress_args(small_path, output, temp_path));
    assert!(result.is_err(), "Archive smaller than header should fail");
}

// ========================================
// EDGE CASE TESTS
// ========================================

#[test]
fn test_all_n_bases() {
    roundtrip_exact(
        "@r1\nNNNNNNNN\n+\nIIIIIIII\n@r2\nNNNNNNNN\n+\nHHHHHHHH\n",
        |_| {},
    );
}

#[test]
fn test_single_base_reads() {
    roundtrip_exact(
        "@r1\nA\n+\nI\n@r2\nC\n+\nH\n@r3\nG\n+\nF\n@r4\nT\n+\nB\n",
        |_| {},
    );
}

#[test]
fn test_mixed_length_reads() {
    roundtrip_exact(
        "@r1\nA\n+\nI\n@r2\nACGT\n+\nIIII\n@r3\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n",
        |_| {},
    );
}

#[test]
fn test_three_input_files_rejected() {
    // Two inputs is now the paired-end happy path; three or more is still rejected.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let f1 = temp_path.join("r1.fastq");
    let f2 = temp_path.join("r2.fastq");
    let f3 = temp_path.join("r3.fastq");
    fs::write(&f1, "@r\nACGT\n+\nIIII\n").unwrap();
    fs::write(&f2, "@r\nACGT\n+\nIIII\n").unwrap();
    fs::write(&f3, "@r\nACGT\n+\nIIII\n").unwrap();

    let compress_args = CompressConfig {
        input: vec![f1, f2, f3],
        output: temp_path.join("test.qz"),
        working_dir: temp_path,
        threads: 1,
        ..CompressConfig::default()
    };

    let result = qz_lib::compression::compress(&compress_args);
    assert!(result.is_err(), "Three input files should be rejected");
}

/// Paired-end compression through the PUBLIC dispatch now produces a v5
/// chunk-major container (archive_type=1), and decompresses both mates
/// byte-identically. Forcing several small chunks also exercises the bounded
/// per-chunk decode path (Task 2.5 Step 7a + 7c: the multi-chunk roundtrip
/// decodes one chunk at a time, which is the bounded-RAM property — a peak-RSS
/// probe would be flaky under parallel test load, so this is the lighter,
/// deterministic assertion).
#[test]
fn test_paired_public_dispatch_is_v5_and_roundtrips() {
    let temp_dir = TempDir::new().unwrap();
    let tp = temp_dir.path().to_path_buf();

    let r1 = tp.join("R1.fastq");
    let r2 = tp.join("R2.fastq");
    let mut s1 = String::new();
    let mut s2 = String::new();
    for i in 0..40 {
        s1.push_str(&format!("@m:{i} 1:N:0:ACGT\nACGTACGTAN\n+\nIIIIIIIIII\n"));
        s2.push_str(&format!("@m:{i} 2:N:0:ACGT\nNTTTTGGGGC\n+\n#IIIIIIIII\n"));
    }
    fs::write(&r1, &s1).unwrap();
    fs::write(&r2, &s2).unwrap();

    let out = tp.join("paired.qz");
    let mut cfg = CompressConfig {
        input: vec![r1, r2],
        output: out.clone(),
        working_dir: tp.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = 8; // 40 pairs / 8 → 5 chunks, multi-chunk decode
    qz_lib::compression::compress(&cfg).unwrap();

    // v5 paired container: "QZ" magic, version 5, archive_type 1, trailing locator.
    let b = fs::read(&out).unwrap();
    assert_eq!(&b[0..2], b"QZ");
    assert_eq!(b[2], 5, "paired archive must be v5");
    assert_eq!(b[3], 1, "v5 archive_type must be 1 (paired)");
    assert_eq!(&b[b.len() - 8..], &qz_lib::compression::v5_layout::FOOTER_MAGIC, "missing v5 footer magic");
    // One classifier, one answer: `Paired` is not `PairedRef`, so this single
    // assertion carries both facts the two predicates used to state separately.
    assert_eq!(
        qz_lib::compression::ArchiveKind::of(&out).unwrap(),
        Some(qz_lib::compression::ArchiveKind::Paired)
    );

    // Decompress to a prefix; both mates must be byte-identical.
    let prefix = tp.join("dec");
    let dc = DecompressConfig {
        input: out,
        output: vec![prefix],
        working_dir: tp.clone(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: true,
    };
    qz_lib::compression::decompress(&dc).unwrap();
    assert_eq!(fs::read_to_string(tp.join("dec_R1.fastq")).unwrap(), s1);
    assert_eq!(fs::read_to_string(tp.join("dec_R2.fastq")).unwrap(), s2);

    // Deep + fast verify both route through verify_paired_v5 via the public API.
    let vc = qz_lib::cli::VerifyConfig {
        input: tp.join("paired.qz"),
        working_dir: tp.clone(),
        num_threads: 1,
        fast: false,
    };
    let deep = qz_lib::compression::verify(&vc).unwrap();
    assert_eq!(deep.num_reads, 80, "40 pairs * 2 mates");
    assert_ne!(deep.crc32, 0);
    let vc_fast = qz_lib::cli::VerifyConfig { fast: true, ..vc };
    let fast = qz_lib::compression::verify(&vc_fast).unwrap();
    assert!(fast.blocks_verified > 0);
}

// ========== VERIFY TESTS ==========

#[test]
fn test_verify_valid_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, MULTI_READ_DATA).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    let verify_config = qz_lib::cli::VerifyConfig {
        input: archive_path,
        working_dir: temp_path,
        num_threads: 1,
        ..Default::default()
    };
    let result = qz_lib::compression::verify(&verify_config).unwrap();
    assert_eq!(result.num_reads, 3);
    assert!(result.total_bytes > 0);
    assert!(result.crc32 != 0);
    assert_eq!(result.mode, qz_lib::compression::VerifyMode::Deep);
    assert_eq!(result.blocks_verified, 0); // deep mode reports 0 (uses codec, not block walker)
}

#[test]
fn test_verify_fast_valid_archive() {
    // Fast verify: walks per-block CRC32s without invoking BSC decompression.
    // Must succeed cleanly on a healthy archive and report block-count metadata.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, MULTI_READ_DATA).unwrap();

    let archive_path = temp_path.join("test.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    })
    .unwrap();

    let verify_config = qz_lib::cli::VerifyConfig {
        input: archive_path,
        working_dir: temp_path,
        num_threads: 1,
        fast: true,
    };
    let result = qz_lib::compression::verify(&verify_config).unwrap();
    assert_eq!(result.mode, qz_lib::compression::VerifyMode::Fast);
    assert_eq!(result.crc32, 0); // not computed in fast mode
    assert!(
        result.blocks_verified > 0,
        "fast verify should report block count"
    );
    assert!(result.total_bytes > 0);
}

#[test]
fn verify_fast_supports_ultra_archive() {
    let dir = TempDir::new().unwrap();
    let p = dir.path().to_path_buf();
    let input = p.join("in.fastq");
    fs::write(&input, MULTI_READ_DATA).unwrap();
    let archive = p.join("a.qz");
    let cfg = CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: p.clone(),
        threads: 2,
        ultra: Some(1),
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&cfg).unwrap();
    let result = qz_lib::compression::verify(&qz_lib::cli::VerifyConfig {
        input: archive,
        working_dir: p,
        num_threads: 2,
        fast: true,
    })
    .expect("fast verify must succeed on an UltraBigBlock archive");
    assert!(result.blocks_verified > 0);
}

#[test]
fn test_verify_fast_covers_rc_canon_flags_stream() {
    // RC canon archives append a v3-framed rc_flags stream after qualities.
    // Fast verify must walk it — otherwise corruption in the RC flags region
    // would silently pass (the worst possible verify-tool failure mode).
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, MULTI_READ_DATA).unwrap();

    let archive_path = temp_path.join("test.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        advanced: AdvancedOptions {
            rc_canon: true,
            ..Default::default()
        },
        ..CompressConfig::default()
    })
    .unwrap();

    // Flip a byte at the very end of the archive — that's inside the RC flags
    // payload region (or its CRC), past all other streams.
    let mut bytes = fs::read(&archive_path).unwrap();
    let flip_pos = bytes.len() - 20; // close to end of file
    bytes[flip_pos] ^= 0xFF;
    let bad_path = temp_path.join("bad.qz");
    fs::write(&bad_path, &bytes).unwrap();

    let verify_config = qz_lib::cli::VerifyConfig {
        input: bad_path,
        working_dir: temp_path,
        num_threads: 1,
        fast: true,
    };
    let err = qz_lib::compression::verify(&verify_config)
        .expect_err("fast verify must catch RC flags corruption");
    let msg = format!("{err:#}");
    // The corruption lands near the end of the file. For v4 archives that's
    // inside the trailing rc_flags payload/CRC; for v5 chunk-major archives the
    // trailing 20 bytes are the directory locator, so flipping there trips the
    // footer integrity gate. Either way fast verify must reject the archive.
    assert!(
        msg.contains("CRC32 mismatch")
            || msg.contains("rc_flags")
            || msg.contains("footer")
            || msg.contains("locator"),
        "expected RC corruption to be caught, got: {msg}"
    );
}

#[test]
fn test_verify_fast_multi_block_stream() {
    // Confirm fast verify handles streams with >1 BSC block (the per-block
    // loop iteration logic). 25 MB of bases ≈ 1 block by default; force
    // smaller blocks via bsc_block_size_mb=1 to guarantee >1 block.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input_fastq = temp_path.join("input.fastq");

    // Generate ~3 MB of FASTQ — split across multiple 1 MB BSC blocks.
    let mut data = String::with_capacity(3 * 1024 * 1024);
    for i in 0..30_000 {
        data.push_str(&format!(
            "@r{i}\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n+\n\
             IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
        ));
    }
    fs::write(&input_fastq, &data).unwrap();

    let archive_path = temp_path.join("test.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        advanced: AdvancedOptions {
            bsc_block_size_mb: 1,
            ..Default::default()
        },
        ..CompressConfig::default()
    })
    .unwrap();

    let verify_config = qz_lib::cli::VerifyConfig {
        input: archive_path,
        working_dir: temp_path,
        num_threads: 1,
        fast: true,
    };
    let result = qz_lib::compression::verify(&verify_config).unwrap();
    assert!(
        result.blocks_verified > 4,
        "expected multiple blocks per stream; got {}",
        result.blocks_verified
    );
}

#[test]
fn test_verify_fast_catches_bit_flip() {
    // The same bit-flip the deep path catches must also be caught by fast verify,
    // and faster (no BSC decompression on the bad block, just CRC check).
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input_fastq = temp_path.join("input.fastq");
    let mut data = String::new();
    for i in 0..100 {
        data.push_str(&format!(
            "@r{i}\nACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
        ));
    }
    fs::write(&input_fastq, &data).unwrap();

    let archive_path = temp_path.join("test.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    })
    .unwrap();

    let mut bytes = fs::read(&archive_path).unwrap();
    // Flip a byte in the first third of the file. Block payloads live at the front
    // (front header → per-chunk blocks → ChunkDecodedSizes global → directory footer →
    // locator), so this lands inside a block payload and is caught by the per-block
    // CRC32 walk — not the footer-CRC check at the tail. (2/3 used to land in a block
    // payload but now lands in the footer region after the small ChunkDecodedSizes
    // global block was added before the footer.)
    let flip_pos = bytes.len() / 3;
    bytes[flip_pos] ^= 0xFF;
    let bad_path = temp_path.join("bad.qz");
    fs::write(&bad_path, &bytes).unwrap();

    let verify_config = qz_lib::cli::VerifyConfig {
        input: bad_path,
        working_dir: temp_path,
        num_threads: 1,
        fast: true,
    };
    let err = qz_lib::compression::verify(&verify_config)
        .expect_err("fast verify must error on bit-flip");
    let msg = format!("{err:#}");
    assert!(
        msg.contains("CRC32 mismatch"),
        "expected CRC32 mismatch, got: {msg}"
    );
}

#[test]
fn test_verify_corrupted_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, MULTI_READ_DATA).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    // Corrupt bytes in the data section
    let mut archive_data = fs::read(&archive_path).unwrap();
    let mid = archive_data.len() / 2;
    for i in mid..std::cmp::min(mid + 32, archive_data.len()) {
        archive_data[i] ^= 0xFF;
    }
    let corrupted_path = temp_path.join("corrupted.qz");
    fs::write(&corrupted_path, &archive_data).unwrap();

    let verify_config = qz_lib::cli::VerifyConfig {
        input: corrupted_path,
        working_dir: temp_path,
        num_threads: 1,
        ..Default::default()
    };
    let result = qz_lib::compression::verify(&verify_config);
    assert!(result.is_err(), "Verifying a corrupted archive should fail");
}

#[test]
fn test_verify_truncated_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, MULTI_READ_DATA).unwrap();

    let archive_path = temp_path.join("test.qz");
    let compress_args = CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    let archive_data = fs::read(&archive_path).unwrap();
    let truncated_path = temp_path.join("truncated.qz");
    fs::write(&truncated_path, &archive_data[..archive_data.len() / 2]).unwrap();

    let verify_config = qz_lib::cli::VerifyConfig {
        input: truncated_path,
        working_dir: temp_path,
        num_threads: 1,
        ..Default::default()
    };
    let result = qz_lib::compression::verify(&verify_config);
    assert!(result.is_err(), "Verifying a truncated archive should fail");
}

#[test]
fn test_bounded_streaming_broken_pipe_returns_ok() {
    use std::io::{Error, ErrorKind, Write};

    /// A writer that returns BrokenPipe after the first 100 bytes written.
    struct EarlyPipeClose {
        written: usize,
    }
    impl Write for EarlyPipeClose {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            self.written += buf.len();
            if self.written > 100 {
                Err(Error::new(ErrorKind::BrokenPipe, "consumer closed"))
            } else {
                Ok(buf.len())
            }
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    // Compress a small archive first.
    let mut data = String::new();
    for i in 0..200 {
        data.push_str(&format!("@r{i}\nACGTACGTACGTACGT\n+\nIIHHJJBBCCDDEEFF\n"));
    }
    let temp = tempfile::TempDir::new().unwrap();
    let input_path = temp.path().join("in.fastq");
    let archive_path = temp.path().join("out.qz");
    std::fs::write(&input_path, &data).unwrap();
    qz_lib::compression::compress(&qz_lib::cli::CompressConfig {
        input: vec![input_path],
        output: archive_path.clone(),
        working_dir: temp.path().to_path_buf(),
        threads: 1,
        ..Default::default()
    })
    .unwrap();

    // Decompress with the EarlyPipeClose sink. Expect Ok(()), not Err.
    let mut writer = EarlyPipeClose { written: 0 };
    qz_lib::compression::decompress_to_writer(&archive_path, &mut writer)
        .expect("BrokenPipe must be swallowed by the library");
}

/// Empty FASTQ input is rejected cleanly at compress time with a diagnostic
/// error message. The implementation currently requires at least one record
/// (compress_impl bails with "Empty input file" before writing any archive).
/// This test verifies no panic occurs and the error is informative.
#[test]
fn test_bounded_streaming_empty_input() {
    let temp = tempfile::TempDir::new().unwrap();
    let input = temp.path().join("in.fastq");
    let archive = temp.path().join("out.qz");
    std::fs::write(&input, "").unwrap();
    let err = qz_lib::compression::compress(&qz_lib::cli::CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: temp.path().to_path_buf(),
        threads: 1,
        ..Default::default()
    })
    .unwrap_err();
    let msg = format!("{err:#}");
    assert!(
        msg.to_lowercase().contains("empty"),
        "expected empty-input error, got: {msg}"
    );
}

#[test]
fn test_bounded_streaming_no_quality() {
    let mut data = String::new();
    for i in 0..200 {
        data.push_str(&format!("@r{i}\nACGTACGTACGTACGT\n+\nIIHHJJBBCCDDEEFF\n"));
    }
    let temp = tempfile::TempDir::new().unwrap();
    let input = temp.path().join("in.fastq");
    let archive = temp.path().join("out.qz");
    std::fs::write(&input, &data).unwrap();
    qz_lib::compression::compress(&qz_lib::cli::CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: temp.path().to_path_buf(),
        threads: 1,
        no_quality: true,
        ..Default::default()
    })
    .unwrap();
    let decoded_path = temp.path().join("decoded.fastq");
    qz_lib::compression::decompress(&qz_lib::cli::DecompressConfig {
        input: archive,
        output: vec![decoded_path.clone()],
        working_dir: temp.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 6,
        force: false,
    })
    .unwrap();
    let decoded = std::fs::read_to_string(decoded_path).unwrap();
    // Quality-less archives decode as FASTA ('>' sigil, no '+'/quality lines).
    for i in 0..200 {
        assert!(
            decoded.contains(&format!(">r{i}\nACGTACGTACGTACGT\n")),
            "missing record {i}"
        );
    }
    assert!(
        !decoded.contains("\n+\n"),
        "FASTA output must carry no '+' line"
    );
}

/// A FASTQ record with a >63 MiB sequence must be rejected at compress time:
/// the bounded streaming decoder's per-block buffer is capped at
/// `BSC_MAX_BLOCK_LEN = 64 MiB + 4 KiB`, and the encoder enforces the cap
/// in `records_to_streams` (chunked path) and the migrated `codecs.rs`
/// helpers (in-memory path).
#[test]
fn test_bounded_streaming_oversized_record_rejected() {
    let huge_seq = vec![b'A'; 64 * 1024 * 1024];
    let huge_qual = vec![b'I'; 64 * 1024 * 1024];
    let data = format!(
        "@big\n{}\n+\n{}\n",
        std::str::from_utf8(&huge_seq).unwrap(),
        std::str::from_utf8(&huge_qual).unwrap()
    );
    let temp = tempfile::TempDir::new().unwrap();
    let input = temp.path().join("in.fastq");
    let archive = temp.path().join("out.qz");
    std::fs::write(&input, &data).unwrap();
    let err = qz_lib::compression::compress(&qz_lib::cli::CompressConfig {
        input: vec![input],
        output: archive,
        working_dir: temp.path().to_path_buf(),
        threads: 1,
        ..Default::default()
    })
    .unwrap_err();
    let msg = format!("{err:#}");
    assert!(
        msg.contains("63") || msg.contains("per-record cap"),
        "expected per-record cap error, got: {msg}"
    );
}

// ---------------------------------------------------------------------------
// Task 21: Memory + first-record latency tests (Linux-only)
// ---------------------------------------------------------------------------

#[test]
#[cfg(target_os = "linux")]
fn test_bounded_streaming_bounded_memory_independent_quality() {
    // Decompress a 100K-record archive in a SUBPROCESS and assert its peak RSS stays
    // well below an O(reads) materialize. Measured via `/usr/bin/time -v` Maximum RSS
    // on an isolated child — NOT in-process sticky VmHWM, which is contaminated by
    // other parallel tests' allocations and by the compress baseline (the streaming
    // compress engine deliberately keeps that baseline low, which an in-process
    // before/after delta would mistake for a decompress regression).
    let qz = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/release/qz");
    if !qz.exists() {
        eprintln!(
            "skipping: {} not built (run `cargo build --release -p qz-cli`)",
            qz.display()
        );
        return;
    }
    let temp = tempfile::TempDir::new().unwrap();
    let p = temp.path();
    let mut data = String::new();
    for i in 0..100_000 {
        data.push_str(&format!(
            "@r{i}\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
        ));
    }
    let input = p.join("in.fastq");
    std::fs::write(&input, &data).unwrap();
    let archive = p.join("out.qz");
    let st = std::process::Command::new(&qz)
        .args(["compress", "-i"])
        .arg(&input)
        .arg("-o")
        .arg(&archive)
        .arg("-w")
        .arg(p)
        .args(["-t", "1", "-f"])
        .status()
        .unwrap();
    assert!(st.success(), "compress failed");

    let decoded = p.join("decoded.fastq");
    let timed = std::process::Command::new("/usr/bin/time")
        .arg("-v")
        .arg(&qz)
        .args(["decompress", "-i"])
        .arg(&archive)
        .arg("-o")
        .arg(&decoded)
        .arg("-w")
        .arg(p)
        .args(["-t", "1", "-f"])
        .output()
        .unwrap();
    assert!(timed.status.success(), "decompress failed");
    let stderr = String::from_utf8_lossy(&timed.stderr);
    let max_rss_kb: u64 = stderr
        .lines()
        .find(|l| l.contains("Maximum resident set size"))
        .and_then(|l| l.rsplit(':').next())
        .and_then(|v| v.trim().parse().ok())
        .expect("parse Max RSS from /usr/bin/time -v");
    // 100K reads of ~32-byte sequences ~= 6 MB input; the bounded decode path should
    // stay well under 500 MB absolute even with the process baseline + mimalloc pool.
    assert!(
        max_rss_kb < 500_000,
        "decompress peak RSS = {max_rss_kb} kB exceeds 500 MB"
    );
    assert_eq!(
        std::fs::read(&decoded).unwrap(),
        data.as_bytes(),
        "decoded content mismatch"
    );
}

#[test]
#[cfg(target_os = "linux")]
fn test_bounded_streaming_first_record_latency() {
    // Smoke test: decompress to a custom writer that records when the first
    // FASTQ record (4 lines) arrives, asserting it shows up in bounded
    // wall-clock time rather than the decoder hanging or doing unbounded work
    // first. This is a coarse latency ceiling, not a streaming-vs-buffering
    // discriminator — the no-buffering guarantee is covered by
    // `test_bounded_streaming_bounded_memory_*`. The threshold is deliberately
    // very generous: the suite now includes several heavy big-block ultra tests
    // that run concurrently, so first-record wall-clock can balloon under
    // full-parallel CPU contention (5 s was no longer enough). 20 s still
    // catches a real regression — the decoder hanging or doing unbounded work
    // before emitting the first record would be far worse than 20 s.
    let mut data = String::new();
    for i in 0..100_000 {
        data.push_str(&format!("@r{i}\nACGTACGTACGTACGT\n+\nIIHHJJBBCCDDEEFF\n"));
    }
    let temp = tempfile::TempDir::new().unwrap();
    let input = temp.path().join("in.fastq");
    let archive = temp.path().join("out.qz");
    std::fs::write(&input, &data).unwrap();
    qz_lib::compression::compress(&qz_lib::cli::CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: temp.path().to_path_buf(),
        threads: 1,
        ..Default::default()
    })
    .unwrap();

    use std::time::Instant;
    struct LatencyWriter {
        start: Instant,
        first_record_at: Option<u128>,
        newlines: usize,
    }
    impl std::io::Write for LatencyWriter {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            self.newlines += buf.iter().filter(|&&b| b == b'\n').count();
            if self.first_record_at.is_none() && self.newlines >= 4 {
                self.first_record_at = Some(self.start.elapsed().as_millis());
            }
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut writer = LatencyWriter {
        start: Instant::now(),
        first_record_at: None,
        newlines: 0,
    };
    qz_lib::compression::decompress_to_writer(&archive, &mut writer).unwrap();
    let latency_ms = writer.first_record_at.expect("never saw first record");
    assert!(
        latency_ms < 20000,
        "first-record latency = {latency_ms} ms > 20000 ms"
    );
}

/// Regression: when chunk 0 has a constant read length but a later chunk
/// dispatched inside the pipeline priming window has a *different* length,
/// the const-length framing optimization (which omits per-record length
/// prefixes) must not silently corrupt the archive. The steady-state loop
/// validates this and bails; the priming loop must do the same.
///
/// Contract under test: compression either refuses (clean Err) or produces a
/// losslessly-decodable archive — never a successfully-written corrupt one.
#[test]
fn test_chunked_priming_window_const_length_mismatch_is_not_silently_corrupt() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    // Chunk 0: 4 reads of 10 bp (constant). Chunk 1: 4 reads of 8 bp (constant
    // but different). With chunk_records=4 and compress_window=2, chunk 1 is
    // dispatched inside the priming loop, bypassing steady-state validation.
    let mut data = String::new();
    for i in 0..4 {
        data.push_str(&format!("@c0r{i}\nACGTACGTAC\n+\nIIIIIIIIII\n"));
    }
    for i in 0..4 {
        data.push_str(&format!("@c1r{i}\nACGTACGT\n+\nIIIIIIII\n"));
    }

    let input_fastq = temp_path.join("input.fastq");
    fs::write(&input_fastq, &data).unwrap();

    let archive_path = temp_path.join("test.qz");
    let mut compress_args = CompressConfig {
        input: vec![input_fastq.clone()],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    compress_args.advanced.chunk_records = 4;
    compress_args.advanced.compress_window = 2;

    match qz_lib::compression::compress(&compress_args) {
        // Acceptable: refused to build a const-length archive it can't honor.
        Err(_) => {}
        // If it claims success, the archive MUST decode losslessly.
        Ok(()) => {
            let output_fastq = temp_path.join("output.fastq");
            qz_lib::compression::decompress(&decompress_args(
                archive_path,
                output_fastq.clone(),
                temp_path,
            ))
            .expect("archive written by compress must be decodable");
            let decompressed = fs::read_to_string(&output_fastq).unwrap();
            assert_eq!(
                data, decompressed,
                "chunked priming-window roundtrip must be lossless (silent corruption)"
            );
        }
    }
}

/// Regression: FASTQ headers contain arbitrary bytes, but the header
/// compressors were String-based and mangled non-UTF-8 bytes to U+FFFD. A
/// header with a non-UTF-8 byte must now round-trip byte-exact under the
/// default config (columnar headers) and under ultra mode.
#[test]
fn test_non_utf8_header_roundtrips_byte_exact_default_and_ultra() {
    fn check(config_fn: impl FnOnce(&mut CompressConfig), label: &str) {
        let temp_dir = TempDir::new().unwrap();
        let temp_path = temp_dir.path().to_path_buf();

        let input_fastq = temp_path.join("input.fastq");
        let mut data: Vec<u8> = Vec::new();
        data.extend_from_slice(b"@read");
        data.push(0xFF); // non-UTF-8 byte in the header ID
        data.extend_from_slice(b"1 some:comment\nACGTACGT\n+\nIIIIIIII\n");
        data.extend_from_slice(b"@read2\nTGCATGCA\n+\nHHHHHHHH\n");
        fs::write(&input_fastq, &data).unwrap();

        let archive_path = temp_path.join("test.qz");
        let mut compress_args = CompressConfig {
            input: vec![input_fastq.clone()],
            output: archive_path.clone(),
            working_dir: temp_path.clone(),
            threads: 1,
            ..CompressConfig::default()
        };
        config_fn(&mut compress_args);

        qz_lib::compression::compress(&compress_args).unwrap();

        let output_fastq = temp_path.join("output.fastq");
        qz_lib::compression::decompress(&decompress_args(
            archive_path,
            output_fastq.clone(),
            temp_path,
        ))
        .unwrap();

        let original = fs::read(&input_fastq).unwrap();
        let decompressed = fs::read(&output_fastq).unwrap();
        assert_eq!(
            original, decompressed,
            "non-UTF-8 header must round-trip byte-exact ({label})"
        );
    }

    check(|_| {}, "default");
    check(|c| c.ultra = Some(1), "ultra");
}

/// `--fast` / `bsc_static` uses libbsc's static QLFC coder for the
/// header/sequence streams (faster encode+decode, small ratio cost). Archives
/// produced this way must still decode byte-exact, with and without N bases.
#[test]
fn test_bsc_static_fast_mode_roundtrips() {
    roundtrip_exact(MULTI_READ_DATA, |c| c.advanced.bsc_static = true);

    let with_n = "\
@r1\nACGTNNNNACGTACGT\n+\nIIIIIIIIIIIIIIII\n\
@r2\nNNNNNNNNNNNNNNNN\n+\nHHHHHHHHHHHHHHHH\n\
@r3\nACGTACGTACGTACGT\n+\nBBBBBBBBBBBBBBBB\n";
    roundtrip_exact(with_n, |c| c.advanced.bsc_static = true);
}

// ---------------------------------------------------------------------------
// Task 22: Property test for random encoder/decoder roundtrip
// ---------------------------------------------------------------------------

proptest::proptest! {
    #[test]
    fn prop_bounded_streaming_roundtrip(
        num_reads in 0usize..500,
        read_length in 1usize..200,
    ) {
        // Skip empty-input case (compress bails — covered by a separate test).
        if num_reads == 0 { return Ok(()); }

        let mut data = String::new();
        for i in 0..num_reads {
            let seq: String = (0..read_length).map(|j| match (i + j) % 4 { 0 => 'A', 1 => 'C', 2 => 'G', _ => 'T' }).collect();
            let qual: String = std::iter::repeat_n('I', read_length).collect();
            data.push_str(&format!("@r{i}\n{seq}\n+\n{qual}\n"));
        }
        let temp = tempfile::TempDir::new().unwrap();
        let input = temp.path().join("in.fastq");
        let archive = temp.path().join("out.qz");
        let decoded = temp.path().join("decoded.fastq");
        std::fs::write(&input, &data).unwrap();
        qz_lib::compression::compress(&qz_lib::cli::CompressConfig {
            input: vec![input],
            output: archive.clone(),
            working_dir: temp.path().to_path_buf(),
            threads: 1,
            ..Default::default()
        }).unwrap();
        qz_lib::compression::decompress(&qz_lib::cli::DecompressConfig {
            input: archive,
            output: vec![decoded.clone()],
            working_dir: temp.path().to_path_buf(),
            num_threads: 1,
            gzipped: false,
            gzip_level: 6,
            force: false,
        }).unwrap();
        let got = std::fs::read_to_string(decoded).unwrap();
        proptest::prop_assert_eq!(got, data);
    }
}

// ---------------------------------------------------------------------------
// Generated FASTQ shapes — the ones that have actually bitten this project
// ---------------------------------------------------------------------------
//
// `prop_bounded_streaming_roundtrip` above is kept: it is the cheap breadth case
// (up to 500 reads x 200 bases). But it emits exactly ONE shape — `(i + j) % 4`
// ACGT with a constant 'I' quality, LF terminators and a final newline — at
// different sizes, so it can only ever catch a defect that lives in that shape.
// It never has.
//
// The generator below walks the shapes that produced real, reproduced defects
// here, and asserts through the shared oracle at `Fidelity::ByteExact` (qz
// single-end with lossless quality owes every byte, terminators included):
//
// * **CRLF vs LF terminators** — a line-based comparison cannot see the
//   difference, which is how CRLF normalizing to LF stayed hidden.
// * **empty reads** — a zero-length read has no fqzcomp representation.
// * **quality above Phred 93** — a non-printable byte in the output QUAL that
//   every CRC still accepts. qz stores 7-bit Phred, so the representable range
//   is ASCII 33..=160; see `quality_bytes_above_the_lossless_ceiling_are_refused_not_clamped`.
// * **read names up to 254 bytes** — the SAM QNAME ceiling, so a FASTQ converted
//   from a BAM sits right at it.
// * **very long reads and a wide length spread inside one file**.
// * **N runs and non-ACGT bases**.
// * **uniform through chunk 0, varying afterwards** — the const-length framing
//   decision is committed from CHUNK 0, and the `Auto` quality codec samples
//   CHUNK 0 ONLY, so this shape only exists in a file spanning several chunks.
//
/// Records per chunk for the generated cases.
///
/// Deliberately tiny: the "uniform through chunk 0, varying afterwards" shape
/// only exists if the file spans more than one chunk, and `records` below starts
/// above `2 * GEN_CHUNK_RECORDS` so every generated file has at least three.
const GEN_CHUNK_RECORDS: usize = 8;

/// Length of the one very long read a shape may carry, in bases.
const GEN_LONG_READ_LEN: usize = 65_536;

/// `length_mode`: every read the same length, so const-length framing stays ON.
const LEN_CONST: u8 = 0;
/// `length_mode`: uniform through chunk 0, varying afterwards — the shape that
/// makes the framing decision taken from chunk 0 wrong for a later chunk.
const LEN_CONST_THEN_VARYING: u8 = 1;
/// `length_mode`: lengths vary from the first record.
const LEN_VARYING: u8 = 2;

/// `alphabet`: plain ACGT.
const ALPHA_ACGT: u8 = 0;
/// `alphabet`: runs of a single base, N included, so N runs and homopolymers both appear.
const ALPHA_RUNS_WITH_N: u8 = 1;
/// `alphabet`: the IUPAC ambiguity codes and lower-case bases.
const ALPHA_IUPAC: u8 = 2;

/// `quality_mode`: constant `'I'` — what the old proptest emitted, kept as the control.
const QUAL_CONST: u8 = 0;
/// `quality_mode`: the printable Phred+33 range, ASCII 33..=126 (Phred 0..=93).
const QUAL_PRINTABLE: u8 = 1;
/// `quality_mode`: ASCII 33..=160 (Phred 0..=127) — everything qz's lossless
/// 7-bit packing accepts, so most symbols are ABOVE Phred 93 and non-printable.
const QUAL_ABOVE_PHRED_93: u8 = 2;

/// The bases `ALPHA_IUPAC` draws from: ambiguity codes and lower case.
const GEN_IUPAC_BASES: &[u8] = b"ACGTNRYKMSWBDHVacgtn";

/// One generated FASTQ file's shape. Each field is a dimension that has cost
/// this project a real defect; `seed` expands into the per-record choices.
#[derive(Clone, Copy, Debug)]
struct FastqShape {
    seed: u64,
    crlf: bool,
    records: usize,
    length_mode: u8,
    alphabet: u8,
    quality_mode: u8,
    empty_read: bool,
    long_read: bool,
    max_header_len: usize,
    /// Terminator bytes after the FINAL quality line: 0, or 1, or the full line
    /// ending. `1` on a CRLF file is a bare `\r` — half a terminator, and the shape
    /// that proves the footer stores a COUNT rather than a boolean.
    final_terminator_len: usize,
}

/// Deterministic xorshift64* — a seeded stand-in for a per-record proptest
/// strategy, so one `u64` expands into every read's length, bases and quality
/// symbols and proptest still has a single value to shrink.
struct ShapeRng(u64);

impl ShapeRng {
    fn new(seed: u64) -> Self {
        // 0 is a fixed point of xorshift; any other state is fine.
        Self(seed | 1)
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    /// A value in `0..n`. `n` must be non-zero.
    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }
}

/// Build the FASTQ bytes for `shape`.
///
/// Returns raw bytes, never a `String`: CRLF terminators and the non-printable
/// quality symbols of `QUAL_ABOVE_PHRED_93` are the whole point, and both are
/// invisible to a `str::lines()`-shaped comparison.
fn build_generated_fastq(shape: FastqShape) -> Vec<u8> {
    let mut rng = ShapeRng::new(shape.seed);
    let terminator: &[u8] = if shape.crlf { b"\r\n" } else { b"\n" };
    let const_len = 1 + rng.below(200);
    let mut out = Vec::new();

    for i in 0..shape.records {
        let mut len = match shape.length_mode {
            LEN_CONST => const_len,
            LEN_CONST_THEN_VARYING if i < GEN_CHUNK_RECORDS => const_len,
            // A wide spread inside one file: a 1-base read next to a 300-base one.
            _ => 1 + rng.below(300),
        };
        // The zero-length and very long reads are PLACED, not waited for. The
        // empty read lands just past the chunk-0 boundary, so the chunk the `Auto`
        // codec sampled did not contain one; the long read lands last. Neither
        // fires in `LEN_CONST`, whose job is to keep const-length framing on.
        if shape.length_mode != LEN_CONST {
            if shape.empty_read && i == GEN_CHUNK_RECORDS {
                len = 0;
            } else if shape.long_read && i + 1 == shape.records {
                len = GEN_LONG_READ_LEN;
            }
        }

        // Read names from 1 byte up to `max_header_len`, with one record sitting
        // exactly at the maximum.
        let name_len = if i == shape.records / 2 {
            shape.max_header_len
        } else {
            1 + rng.below(shape.max_header_len)
        };
        let mut name = format!("r{i}").into_bytes();
        name.truncate(name_len);
        while name.len() < name_len {
            name.push(b'a' + (name.len() % 26) as u8);
        }

        let sequence: Vec<u8> = match shape.alphabet {
            ALPHA_ACGT => (0..len).map(|_| b"ACGT"[rng.below(4)]).collect(),
            ALPHA_RUNS_WITH_N => {
                let mut s = Vec::with_capacity(len);
                while s.len() < len {
                    let base = if rng.below(3) == 0 {
                        b'N'
                    } else {
                        b"ACGT"[rng.below(4)]
                    };
                    let run = (1 + rng.below(30)).min(len - s.len());
                    s.extend(std::iter::repeat_n(base, run));
                }
                s
            }
            _ => (0..len)
                .map(|_| GEN_IUPAC_BASES[rng.below(GEN_IUPAC_BASES.len())])
                .collect(),
        };

        let quality: Vec<u8> = match shape.quality_mode {
            QUAL_CONST => vec![b'I'; len],
            QUAL_PRINTABLE => (0..len).map(|_| 33 + rng.below(94) as u8).collect(),
            // 33..=160 is Phred 0..=127: the top of qz's 7-bit lossless packing.
            // Everything above ASCII 126 is a non-printable byte in the output
            // QUAL, which only a byte-exact comparison can check survived.
            _ => (0..len).map(|_| 33 + rng.below(128) as u8).collect(),
        };

        out.push(b'@');
        out.extend_from_slice(&name);
        out.extend_from_slice(terminator);
        out.extend_from_slice(&sequence);
        out.extend_from_slice(terminator);
        out.push(b'+');
        out.extend_from_slice(terminator);
        out.extend_from_slice(&quality);
        if i + 1 == shape.records {
            out.extend_from_slice(&terminator[..shape.final_terminator_len.min(terminator.len())]);
        } else {
            out.extend_from_slice(terminator);
        }
    }
    out
}

proptest::proptest! {
    // 32 cases keeps the whole generated set inside the debug suite's budget; the
    // expensive breadth belongs in the fuzz targets, not here.
    #![proptest_config(proptest::test_runner::Config {
        cases: 32,
        ..proptest::test_runner::Config::default()
    })]

    #[test]
    fn prop_generated_shapes_round_trip_byte_exact(
        seed in proptest::prelude::any::<u64>(),
        crlf in proptest::prelude::any::<bool>(),
        records in (GEN_CHUNK_RECORDS * 2 + 1)..=(GEN_CHUNK_RECORDS * 5),
        length_mode in LEN_CONST..=LEN_VARYING,
        alphabet in ALPHA_ACGT..=ALPHA_IUPAC,
        quality_mode in QUAL_CONST..=QUAL_ABOVE_PHRED_93,
        empty_read in proptest::prelude::any::<bool>(),
        long_read in proptest::prelude::any::<bool>(),
        // 254 = the SAM QNAME ceiling. `Just(254)` is a branch of its own rather
        // than a point in the uniform range: uniform over 1..=254 puts the ceiling
        // itself in only ~12% of 32-case runs, so most runs would never build the
        // 254-byte name this shape is claimed to cover. With the branch, roughly
        // half the cases pin the longest header at exactly 254 and the rest still
        // sweep the range.
        max_header_len in proptest::prop_oneof![
            proptest::prelude::Just(254usize),
            1usize..=254usize,
        ],
        // 0..=2 covers every ending: none, a bare `\r` on a CRLF file, and the full
        // terminator. `build_generated_fastq` clamps to the line ending's length, so
        // 2 on an LF file is just "fully terminated".
        final_terminator_len in 0usize..=2,
    ) {
        let shape = FastqShape {
            seed,
            crlf,
            records,
            length_mode,
            alphabet,
            quality_mode,
            empty_read,
            long_read,
            max_header_len,
            final_terminator_len,
        };
        let data = build_generated_fastq(shape);

        let temp = tempfile::TempDir::new().unwrap();
        let input = temp.path().join("in.fastq");
        let archive = temp.path().join("out.qz");
        let decoded = temp.path().join("decoded.fastq");
        // Written as BYTES: `roundtrip_exact` still takes `&str`, which would make
        // the non-UTF-8 quality symbols of `QUAL_ABOVE_PHRED_93` unreachable.
        std::fs::write(&input, &data).unwrap();

        let mut config = CompressConfig {
            input: vec![input],
            output: archive.clone(),
            working_dir: temp.path().to_path_buf(),
            threads: 1,
            ..CompressConfig::default()
        };
        config.advanced.chunk_records = GEN_CHUNK_RECORDS;

        // A compress-side REFUSAL of a generated shape is a FAILURE, not a skip.
        // Nothing this generator emits is refused today — every quality symbol it
        // uses is inside the lossless packer's ceiling — so a refusal is by
        // definition a regression. Returning `Ok(())` on `Err` instead would make a
        // run in which every one of the 32 shapes was refused at compress
        // indistinguishable from 32 completed roundtrips, because a passing test's
        // stderr is discarded. The REFUSAL half of the quality ceiling is covered
        // by `quality_bytes_above_the_lossless_ceiling_are_refused_not_clamped`,
        // which asserts on an out-of-range byte deliberately.
        qz_lib::compression::compress(&config)
            .unwrap_or_else(|e| panic!("compress refused {shape:?}: {e:#}"));
        qz_lib::compression::decompress(&decompress_args(
            archive,
            decoded.clone(),
            temp.path().to_path_buf(),
        ))
        .unwrap();

        assert_roundtrip(
            &format!("qz single-end, lossless quality, generated shape {shape:?}"),
            Fidelity::ByteExact,
            &data,
            &std::fs::read(&decoded).unwrap(),
        );
    }
}

/// A quality byte the lossless packer cannot represent must be REFUSED at
/// compress time, never silently clamped into an archive whose CRCs all pass.
///
/// The ceiling is ASCII 160, not 126: qz stores 7-bit Phred, so Phred 94..=127 —
/// non-printable in the output QUAL, and exactly the "Phred > 93" shape that has
/// bitten this project — round-trips byte-exact, while 0xFF (Phred 222) does not
/// fit and is rejected with a message naming the byte. Both halves matter: the
/// generator above leans on the accepted half being lossless, and a silent clamp
/// on the other half would be an archive that verifies clean and decodes to a
/// different file.
#[test]
fn quality_bytes_above_the_lossless_ceiling_are_refused_not_clamped() {
    fn four_records_with_quality_byte(byte: u8) -> Vec<u8> {
        let mut data = Vec::new();
        for i in 0..4 {
            data.extend_from_slice(format!("@r{i}\nACGTACGT\n+\n").as_bytes());
            data.extend(std::iter::repeat_n(if i == 2 { byte } else { b'I' }, 8));
            data.push(b'\n');
        }
        data
    }

    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let compress_bytes = |name: &str, data: &[u8]| {
        let input = temp_path.join(format!("{name}.fastq"));
        fs::write(&input, data).unwrap();
        let archive = temp_path.join(format!("{name}.qz"));
        let config = CompressConfig {
            input: vec![input],
            output: archive.clone(),
            working_dir: temp_path.clone(),
            threads: 1,
            ..CompressConfig::default()
        };
        (archive, qz_lib::compression::compress(&config))
    };

    let at_ceiling = four_records_with_quality_byte(160);
    let (archive, result) = compress_bytes("ceiling", &at_ceiling);
    result.expect("ASCII 160 is Phred 127, the top of the 7-bit lossless range");
    let decoded = temp_path.join("ceiling-decoded.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive,
        decoded.clone(),
        temp_path.clone(),
    ))
    .unwrap();
    assert_roundtrip(
        "qz single-end, quality byte 160 (Phred 127)",
        Fidelity::ByteExact,
        &at_ceiling,
        &fs::read(&decoded).unwrap(),
    );

    for byte in [161u8, 200, 255] {
        let (_, result) = compress_bytes(
            &format!("over{byte}"),
            &four_records_with_quality_byte(byte),
        );
        let err = result.expect_err("a quality byte above Phred 127 must be refused, not clamped");
        let message = format!("{err:#}");
        assert!(
            message.contains(&byte.to_string()),
            "the error must name the offending byte; got: {message}"
        );
        assert!(
            message.contains("not valid Phred+33"),
            "the error must say why the byte cannot be stored; got: {message}"
        );
    }
}

#[test]
fn ultra_decompress_peak_rss_is_bounded() {
    // The qz binary lives in the workspace target dir (qz-cli crate).
    let qz = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/release/qz");
    if !qz.exists() {
        eprintln!(
            "skipping: {} not built (run `cargo build --release -p qz-cli`)",
            qz.display()
        );
        return;
    }
    let dir = TempDir::new().unwrap();
    let p = dir.path();
    // 130k reads x 600 bp => one ~78 MB sequence block (> 64 MiB). Decoding it
    // via the bounded path needs ~block-size RAM, NOT all-records RAM.
    let bases = [b'A', b'C', b'G', b'T'];
    let mut data = Vec::new();
    for i in 0..130_000usize {
        let seq: Vec<u8> = (0..600).map(|j| bases[(i + j) % 4]).collect();
        data.extend_from_slice(format!("@r{i}\n").as_bytes());
        data.extend_from_slice(&seq);
        data.extend_from_slice(b"\n+\n");
        data.extend(std::iter::repeat_n(b'I', 600));
        data.push(b'\n');
    }
    let input = p.join("in.fastq");
    std::fs::write(&input, &data).unwrap();
    let archive = p.join("a.qz");
    let st = std::process::Command::new(&qz)
        .args(["compress", "-i"])
        .arg(&input)
        .arg("-o")
        .arg(&archive)
        .arg("-w")
        .arg(p)
        .args(["-t", "4", "-f", "--ultra", "1"])
        .status()
        .unwrap();
    assert!(st.success(), "ultra compress failed");

    let out = p.join("out.fastq");
    let timed = std::process::Command::new("/usr/bin/time")
        .arg("-v")
        .arg(&qz)
        .args(["decompress", "-i"])
        .arg(&archive)
        .arg("-o")
        .arg(&out)
        .arg("-w")
        .arg(p)
        .args(["-t", "4", "-f"])
        .output()
        .unwrap();
    assert!(timed.status.success(), "ultra decompress failed");
    let stderr = String::from_utf8_lossy(&timed.stderr);
    let max_rss_kb: u64 = stderr
        .lines()
        .find(|l| l.contains("Maximum resident set size"))
        .and_then(|l| l.rsplit(':').next())
        .and_then(|v| v.trim().parse().ok())
        .expect("parse Max RSS from /usr/bin/time -v");
    // Bounded path: a single 78 MB block needs ~block-size RAM, not all-records.
    assert!(
        max_rss_kb < 2_000_000,
        "decompress peak RSS = {max_rss_kb} kB exceeds 2 GB"
    );
    assert_eq!(
        std::fs::read(&out).unwrap(),
        data,
        "ultra roundtrip byte-exact"
    );
}

#[test]
fn ultra_level_validation() {
    use qz_lib::compression;
    let dir = TempDir::new().unwrap();
    let p = dir.path().to_path_buf();
    let input = p.join("in.fastq");
    fs::write(&input, MULTI_READ_DATA).unwrap();
    let mk = |lvl: Option<u8>| CompressConfig {
        input: vec![input.clone()],
        output: p.join("a.qz"),
        working_dir: p.clone(),
        threads: 1,
        ultra: lvl,
        force: true,
        ..CompressConfig::default()
    };
    assert!(
        compression::compress(&mk(Some(4))).is_err(),
        "level 4 must error"
    );
    assert!(
        compression::compress(&mk(Some(0))).is_ok(),
        "0 = auto must work"
    );
    assert!(
        compression::compress(&mk(Some(2))).is_ok(),
        "level 2 must work"
    );
}

#[test]
fn legacy_v4_archive_is_rejected() {
    // Any non-v5 (legacy v4 stream-major) archive is rejected outright now —
    // qz only reads v5 chunk-major. Hand-build a minimal v4 (version byte 4)
    // header and assert the recompress-hint rejection.
    let dir = TempDir::new().unwrap();
    let archive = dir.path().join("old.qz");
    // Minimal v2 header: magic(2) + version(1) + reserved(1) + header_size u32 LE
    // + a 52-byte fixed body (the old v4 body size).
    let mut bytes = vec![b'Q', b'Z']; // ARCHIVE_MAGIC
    bytes.push(4); // legacy v4 version byte
    bytes.push(0); // reserved
    bytes.extend_from_slice(&60u32.to_le_bytes()); // header_size
    let body = [0u8; 52];
    bytes.extend_from_slice(&body);
    std::fs::write(&archive, &bytes).unwrap();
    let out = dir.path().join("out.fastq");
    let err =
        qz_lib::compression::decompress(&decompress_args(archive, out, dir.path().to_path_buf()))
            .unwrap_err();
    assert!(
        err.to_string().contains("no longer supported"),
        "got: {err}"
    );
}

#[test]
fn ultra_const_length_no_hint_byte_roundtrips() {
    // 200k reads, fixed 150 bp (const-length, no hint byte). Single chunk at L1.
    let dir = TempDir::new().unwrap();
    let p = dir.path().to_path_buf();
    let bases = [b'A', b'C', b'G', b'T'];
    let mut data = Vec::new();
    for i in 0..200_000usize {
        let seq: Vec<u8> = (0..150).map(|j| bases[(i + j) % 4]).collect();
        data.extend_from_slice(format!("@r{i}\n").as_bytes());
        data.extend_from_slice(&seq);
        data.extend_from_slice(b"\n+\n");
        data.extend(std::iter::repeat_n(b'I', 150));
        data.push(b'\n');
    }
    let input = p.join("in.fastq");
    fs::write(&input, &data).unwrap();
    let archive = p.join("a.qz");
    let cfg = CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: p.clone(),
        threads: 4,
        ultra: Some(1),
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&cfg).unwrap();
    // Sanity: ultra emits encoding 10.
    assert_eq!(fs::read(&archive).unwrap()[8], 10);
    let out = p.join("out.fastq");
    qz_lib::compression::decompress(&decompress_args(archive, out.clone(), p)).unwrap();
    assert_eq!(
        fs::read(&out).unwrap(),
        data,
        "const-length ultra must roundtrip byte-exact"
    );
}

// ---------------------------------------------------------------------------
// Per-platform generic header codec tests (Task 9)
// ---------------------------------------------------------------------------

/// Build a FASTQ string from header lines, with a fixed 8bp seq/qual each.
fn fastq_from_headers(headers: &[String]) -> String {
    let mut s = String::new();
    for h in headers {
        s.push_str(h);
        s.push_str("\nACGTACGT\n+\nIIIIIIII\n");
    }
    s
}

fn platform_headers() -> Vec<(&'static str, Vec<String>)> {
    let n = 3000;
    vec![
        (
            "nanopore",
            (1..=n)
                .map(|i| {
                    format!(
                        "@d3{:04x}9a read={i} ch={} runid=abcd start_time=2019-09-12T12:00:0{}Z",
                        i % 4096,
                        i % 512,
                        i % 10
                    )
                })
                .collect(),
        ),
        (
            "pacbio",
            (1..=n)
                .map(|i| format!("@m54238_180628/{}/0_{}", 4194300 + i, 900 + i))
                .collect(),
        ),
        (
            "bgi",
            (1..=n)
                .map(|i| format!("@V300047L1C001R{:03}_{}/1", i % 1000, i))
                .collect(),
        ),
        (
            "older_illumina",
            (1..=n)
                .map(|i| format!("@HWUSI-EAS100R:6:73:{}:{}#0/1", 900 + i, 1900 + i))
                .collect(),
        ),
        ("numbered", (1..=n).map(|i| format!("@read{i}")).collect()),
    ]
}

#[test]
fn generic_header_codec_roundtrips_all_platforms_and_emits_0x05() {
    for (name, headers) in platform_headers() {
        let refs: Vec<&str> = headers.iter().map(String::as_str).collect();
        let blob = qz_lib::compression::header_col::compress_headers_columnar(&refs).unwrap();
        assert_eq!(
            blob[0], 0x05,
            "{name}: expected generic tier (0x05), got 0x{:02x}",
            blob[0]
        );
        let dec = qz_lib::compression::header_col::decompress_headers_columnar(&blob, refs.len())
            .unwrap();
        for (i, h) in refs.iter().enumerate() {
            assert_eq!(
                dec[i].as_slice(),
                h.as_bytes(),
                "{name}: header {i} mismatch"
            );
        }
    }
}

#[test]
fn generic_header_codec_end_to_end_byte_identical_all_platforms() {
    for (name, headers) in platform_headers() {
        let input = fastq_from_headers(&headers);
        std::panic::catch_unwind(|| roundtrip_exact(&input, |_| {}))
            .unwrap_or_else(|_| panic!("end-to-end roundtrip failed for platform {name}"));
    }
}

// ---------------------------------------------------------------------------
// Task 1.10 + 1.11: chunk-major v5 archive coverage.
//
// The archive layout (see `old_reorder_local_encoding_is_unsupported`) is:
//   byte[0..2] = magic "QZ"
//   byte[2]    = ARCHIVE_VERSION  (4 = stream-major, 5 = chunk-major)
//   byte[3]    = reserved
//   byte[4..8] = header_size (LE u32)
//   byte[8]    = encoding_type
// v5 chunk-major archives also end with the trailing `v5_layout::FOOTER_MAGIC`.
// ---------------------------------------------------------------------------

// Task 1.10: ultra emits a v5 chunk-major archive and round-trips byte-exact.
#[test]
fn ultra_v5_roundtrips() {
    // Ultra level 1 over a sizeable, VARIED input. The reads are deliberately
    // non-degenerate (per-record sequence + quality variation): libbsc's OpenMP
    // multithreaded BWT (used only by ultra) has a separate, pre-existing
    // intermittent-corruption bug on tiny/degenerate blocks (e.g. tens of
    // thousands of byte-identical short reads) that predates the chunk-major
    // work and reproduces on the v4 ultra binary too — it is NOT a v5 issue.
    // Using varied data exercises the v5 ultra framing/roundtrip reliably while
    // steering clear of that orthogonal MT-BSC edge case.
    let dir = TempDir::new().unwrap();
    let temp_path = dir.path().to_path_buf();
    let input = temp_path.join("in.fastq");
    let mut s = String::new();
    let bases = [b'A', b'C', b'G', b'T'];
    for i in 0..50_000u32 {
        let seq: String = (0..60u32)
            .map(|j| {
                bases[(((i.wrapping_mul(7)).wrapping_add(j.wrapping_mul(3))) % 4) as usize] as char
            })
            .collect();
        let qual: String = (0..60u32)
            .map(|j| {
                (b'!' + (((i.wrapping_mul(13)).wrapping_add(j.wrapping_mul(5))) % 40) as u8) as char
            })
            .collect();
        s.push_str(&format!("@read{i} lane:1:{i}\n{seq}\n+\n{qual}\n"));
    }
    fs::write(&input, &s).unwrap();

    let archive = temp_path.join("out.qz");
    let compress_args = CompressConfig {
        input: vec![input.clone()],
        output: archive.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ultra: Some(1),
        ..CompressConfig::default()
    };
    qz_lib::compression::compress(&compress_args).unwrap();

    // Assert v5 on disk, with the trailing footer magic.
    let bytes = fs::read(&archive).unwrap();
    assert_eq!(bytes[2], 5, "ultra must emit chunk-major v5");
    assert_eq!(
        &bytes[bytes.len() - 8..],
        &qz_lib::compression::v5_layout::FOOTER_MAGIC,
        "missing v5 footer magic"
    );

    // Roundtrip byte-exact.
    let out = temp_path.join("rt.fastq");
    qz_lib::compression::decompress(&decompress_args(archive, out.clone(), temp_path)).unwrap();
    assert_eq!(fs::read(&out).unwrap(), s.into_bytes());
}

/// Shared small-but-multi-record FASTQ body for the v5 semantics matrix.
/// Reads are >= 21bp so syncmer-based sequence hints are exercised.
fn v5_matrix_fastq() -> String {
    let mut s = String::new();
    for i in 0..2_000 {
        s.push_str(&format!(
            "@read{i}\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIHHJJBBCCDDEEFFGGAABBCCDDEEFFGG\n"
        ));
    }
    s
}

/// Compress `data` with `config_fn`, assert the on-disk version byte == `want_version`
/// (and, for v5, the trailing footer magic), then assert a byte-exact roundtrip.
/// Returns the raw archive bytes so callers can make extra assertions (e.g. encoding_type).
fn v5_roundtrip_checked(
    data: &str,
    want_version: u8,
    config_fn: impl FnOnce(&mut CompressConfig),
) -> Vec<u8> {
    let dir = TempDir::new().unwrap();
    let temp_path = dir.path().to_path_buf();
    let input = temp_path.join("in.fastq");
    fs::write(&input, data).unwrap();

    let archive = temp_path.join("out.qz");
    let mut compress_args = CompressConfig {
        input: vec![input.clone()],
        output: archive.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    config_fn(&mut compress_args);
    qz_lib::compression::compress(&compress_args).unwrap();

    let bytes = fs::read(&archive).unwrap();
    assert_eq!(
        bytes[2], want_version,
        "archive version byte mismatch (want {want_version}, got {})",
        bytes[2]
    );
    if want_version == 5 {
        assert_eq!(
            &bytes[bytes.len() - 8..],
            &qz_lib::compression::v5_layout::FOOTER_MAGIC,
            "v5 archive must end with footer magic"
        );
    }

    let out = temp_path.join("rt.fastq");
    qz_lib::compression::decompress(&decompress_args(archive, out.clone(), temp_path)).unwrap();
    assert_eq!(
        fs::read(&out).unwrap(),
        data.as_bytes(),
        "v{want_version} roundtrip must be byte-exact"
    );
    bytes
}

// Task 1.11: semantics matrix + quality-codec roundtrips.

#[test]
fn v5_raw_with_hints_roundtrips() {
    // sequence_hints -> RawWithHints (encoding_type 4) -> chunk-major v5.
    let bytes = v5_roundtrip_checked(&v5_matrix_fastq(), 5, |c| {
        c.advanced.sequence_hints = true;
    });
    assert_eq!(
        bytes[8], 4,
        "sequence_hints must produce encoding_type 4 (RawWithHints)"
    );
}

#[test]
fn v5_rc_canon_roundtrips() {
    // rc_canon -> RcCanon (encoding_type 6) -> chunk-major v5.
    let bytes = v5_roundtrip_checked(&v5_matrix_fastq(), 5, |c| {
        c.advanced.rc_canon = true;
    });
    assert_eq!(
        bytes[8], 6,
        "rc_canon must produce encoding_type 6 (RcCanon)"
    );
}

#[test]
fn v5_no_quality_roundtrips() {
    // no_quality discards qualities; the FASTQ shape is preserved (empty quality
    // lines) and the archive is chunk-major v5.
    //
    // When no_quality is set, the decompressed FASTQ has the '+' line followed by
    // an empty quality line, so it is NOT byte-identical to the input. Assert the
    // version + footer here, then check the structural roundtrip separately.
    let dir = TempDir::new().unwrap();
    let temp_path = dir.path().to_path_buf();
    let input = temp_path.join("in.fastq");
    let data = v5_matrix_fastq();
    fs::write(&input, &data).unwrap();

    let archive = temp_path.join("out.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input.clone()],
        output: archive.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        no_quality: true,
        ..CompressConfig::default()
    })
    .unwrap();

    let bytes = fs::read(&archive).unwrap();
    assert_eq!(bytes[2], 5, "no_quality archive must be chunk-major v5");
    assert_eq!(&bytes[bytes.len() - 8..], &qz_lib::compression::v5_layout::FOOTER_MAGIC);

    let out = temp_path.join("rt.fastq");
    qz_lib::compression::decompress(&decompress_args(archive, out.clone(), temp_path)).unwrap();
    let decoded = fs::read_to_string(&out).unwrap();
    // Headers + sequences are preserved; the archive decodes as FASTA, so ids carry
    // the '>' sigil and there are no '+'/quality lines.
    for i in 0..2_000 {
        assert!(
            decoded.contains(&format!(">read{i}\nACGTACGTACGTACGTACGTACGTACGTACGT\n")),
            "no_quality roundtrip missing record {i}"
        );
    }
    assert!(
        !decoded.contains("\n+\n"),
        "FASTA output must carry no '+' line"
    );
}

#[test]
fn v5_fasta_roundtrips() {
    // FASTA input must round-trip byte-exact as FASTA and emit a chunk-major v5
    // archive (FASTA reuses the bounded-streamable Raw encoding).
    let data = {
        let mut s = String::new();
        for i in 0..2_000 {
            s.push_str(&format!(
                ">seq{i} desc {i}\nACGTACGTACGTACGTACGTACGTACGTACGT\n"
            ));
        }
        s
    };
    v5_roundtrip_checked(&data, 5, |c| {
        c.fasta = true;
    });
}

#[test]
fn v5_fqzcomp_quality_roundtrips() {
    // Fqzcomp is the post-streaming-fqz default quality codec.
    v5_roundtrip_checked(&v5_matrix_fastq(), 5, |c| {
        c.advanced.quality_compressor = QualityCompressor::Fqzcomp;
    });
}

#[test]
fn v5_bsc_quality_roundtrips() {
    v5_roundtrip_checked(&v5_matrix_fastq(), 5, |c| {
        c.advanced.quality_compressor = QualityCompressor::Bsc;
    });
}

#[test]
fn v5_decompress_to_writer_roundtrips() {
    // Exercise the public `decompress_to_writer` entry (the path Python / pipe
    // consumers use) on a v5 archive; the written FASTQ bytes must equal the input.
    let dir = TempDir::new().unwrap();
    let temp_path = dir.path().to_path_buf();
    let input = temp_path.join("in.fastq");
    let data = v5_matrix_fastq();
    fs::write(&input, &data).unwrap();

    let archive = temp_path.join("out.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input.clone()],
        output: archive.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    })
    .unwrap();

    let bytes = fs::read(&archive).unwrap();
    assert_eq!(bytes[2], 5, "default archive must be chunk-major v5");

    let mut writer: Vec<u8> = Vec::new();
    qz_lib::compression::decompress_to_writer(&archive, &mut writer).unwrap();
    assert_eq!(
        writer,
        data.into_bytes(),
        "decompress_to_writer must be byte-exact"
    );
}

// ---------------------------------------------------------------------------
// Task 1.12: adversarial footer / integrity tests.
//
// The v5 archive ends with a 20-byte locator:
//   [footer_len: u64 LE][footer_crc32: u32 LE][`v5_layout::FOOTER_MAGIC`: 8B]
// so for an archive of length `len`:
//   footer_len   = bytes[len-20 .. len-12]
//   footer_crc32 = bytes[len-12 .. len-8]
//   magic        = bytes[len-8  .. len]
//   footer_start = len - 20 - footer_len
// The footer BODY occupies [footer_start .. len-20] and is:
//   num_reads(8) | num_chunks(4) | n_entries(4)   (16-byte prefix)
//   then n_entries × 31-byte ChunkDirEntry:
//     chunk_index u32(4) | role u8(1) | mate u8(1) | codec u8(1) | offset u64(8)
//     | length u64(8) | record_count u64(8)
// Entry i begins at `v5_layout::entry_offset(footer_start, i)`.  Field offsets within an entry:
//   chunk_index +0 | role +4 | mate +5 | codec +6 | offset +7 | length +15 | record_count +23 (8 bytes)
//
// The decoder (build_indices_from_footer) validates: locator magic, footer_len
// cap / underflow, footer CRC32, per-entry frame span + offset/length overflow,
// inline-v4-header cross-check (record_count / block_len), global non-overlap,
// and the role/chunk pairing contract (incl. rejecting Nmask frames). Tests that
// mutate the footer BODY and need to reach a DEEPER check than the CRC gate must
// recompute the CRC32 over the mutated body and rewrite [len-12 .. len-8].
// `chunk_directory` is pub(crate), so we recompute inline with `flate2::Crc`.
// ---------------------------------------------------------------------------

/// Compress ~300 records with a small chunk size (chunk_records ≈ 100 → ≥3
/// chunks → multiple directory entries per role) into a v5 archive. Asserts the
/// archive is chunk-major v5 and returns its path. The returned `TempDir` keeps
/// the directory alive for the caller.
fn make_v5(dir: &std::path::Path) -> std::path::PathBuf {
    let input = dir.join("mk.fastq");
    let mut s = String::new();
    for i in 0..300 {
        s.push_str(&format!(
            "@read{i}\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIHHJJBBCCDDEEFFGGAABBCCDDEEFFGG\n"
        ));
    }
    fs::write(&input, &s).unwrap();

    let archive = dir.join("mk.qz");
    let mut compress_args = CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: dir.to_path_buf(),
        threads: 1,
        ..CompressConfig::default()
    };
    // Small chunks → ≥3 chunks → multiple directory entries per role.
    compress_args.advanced.chunk_records = 100;
    qz_lib::compression::compress(&compress_args).unwrap();

    let bytes = fs::read(&archive).unwrap();
    assert_eq!(bytes[2], 5, "make_v5 must produce a chunk-major v5 archive");
    assert_eq!(
        &bytes[bytes.len() - 8..],
        &qz_lib::compression::v5_layout::FOOTER_MAGIC,
        "make_v5 archive must end with the footer magic"
    );
    archive
}

/// Read the locator's `footer_len` (u64 LE at [len-20 .. len-12]) and derive the
/// footer-body start offset.
fn v5_footer_start(bytes: &[u8]) -> usize {
    let len = bytes.len();
    let footer_len = u64::from_le_bytes(bytes[len - 20..len - 12].try_into().unwrap()) as usize;
    len - 20 - footer_len
}

/// Recompute the footer CRC32 over the mutated body [footer_start .. len-20] and
/// rewrite the 4-byte CRC field at [len-12 .. len-8] so the body passes the CRC
/// gate and the decoder reaches the deeper validation.
fn v5_refresh_footer_crc(bytes: &mut [u8]) {
    let len = bytes.len();
    let footer_start = v5_footer_start(bytes);
    let mut c = flate2::Crc::new();
    c.update(&bytes[footer_start..len - 20]);
    let crc = c.sum();
    bytes[len - 12..len - 8].copy_from_slice(&crc.to_le_bytes());
}

/// Byte offset of entry `i` inside the footer body, given the body start.
///
/// Delegates rather than restating 20 and 31: a stale copy here failed as a nonsense
/// assertion about unrelated fields, not as an offset error.
fn v5_entry_offset(footer_start: usize, i: usize) -> usize {
    qz_lib::compression::v5_layout::entry_offset(footer_start, i)
}

/// Write `bytes` to a fresh path in `dir` and attempt to `decompress` it,
/// returning the result (the caller asserts it is an Err).
fn v5_decompress_mutated(dir: &std::path::Path, bytes: &[u8]) -> anyhow::Result<()> {
    let bad = dir.join("bad.qz");
    fs::write(&bad, bytes).unwrap();
    let out = dir.join("bad_out.fastq");
    qz_lib::compression::decompress(&decompress_args(bad, out, dir.to_path_buf()))
}

#[test]
fn v5_truncated_locator_rejected() {
    // Drop the last 8 bytes (the magic) → the locator is short/missing its magic.
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let bytes = fs::read(&archive).unwrap();
    let truncated = &bytes[..bytes.len() - 8];
    let res = v5_decompress_mutated(dir.path(), truncated);
    assert!(
        res.is_err(),
        "truncated locator must be rejected, got Ok: {res:?}"
    );
}

#[test]
fn v5_bad_footer_magic_rejected() {
    // Flip a byte in the trailing magic [len-8 .. len] → "bad footer magic".
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let len = bytes.len();
    bytes[len - 4] ^= 0xFF; // inside the 8-byte magic.
    let res = v5_decompress_mutated(dir.path(), &bytes);
    let err = res.unwrap_err().to_string();
    assert!(
        err.contains("bad footer magic"),
        "expected bad-footer-magic rejection, got: {err}"
    );
}

#[test]
fn v5_corrupt_footer_crc_rejected() {
    // Flip a byte in the footer body and do NOT refresh the CRC → the footer CRC
    // gate must fire ("footer CRC mismatch").
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let footer_start = v5_footer_start(&bytes);
    // Flip a byte inside the body (num_reads region of the prefix).
    bytes[footer_start] ^= 0xFF;
    let res = v5_decompress_mutated(dir.path(), &bytes);
    let err = res.unwrap_err().to_string();
    assert!(
        err.contains("footer CRC mismatch"),
        "expected footer-CRC-mismatch rejection, got: {err}"
    );
}

#[test]
fn v5_footer_record_count_mismatch_rejected() {
    // Change an entry's record_count in the footer (REFRESH the CRC so it passes
    // the CRC gate) → the inline-v4-header cross-check must reject it as
    // "inline record_count != footer".
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let footer_start = v5_footer_start(&bytes);
    // record_count of entry 0 lives at +23 within the 31-byte entry (8 bytes).
    let rc_off = v5_entry_offset(footer_start, 0) + 23;
    let orig = u64::from_le_bytes(bytes[rc_off..rc_off + 8].try_into().unwrap());
    bytes[rc_off..rc_off + 8].copy_from_slice(&orig.wrapping_add(1).to_le_bytes());
    v5_refresh_footer_crc(&mut bytes);
    let res = v5_decompress_mutated(dir.path(), &bytes);
    let err = res.unwrap_err().to_string();
    assert!(
        err.contains("record_count") && err.contains("!= footer"),
        "expected inline-vs-footer record_count mismatch, got: {err}"
    );
}

#[test]
fn v5_block_crc_corruption_rejected() {
    // Flip a byte in a block PAYLOAD in the data region (before footer_start).
    // The inline 12-byte v4 header [block_len|record_count|crc32] is left intact,
    // so the entry passes the span / inline cross-check / overlap gates and the
    // corruption surfaces only as a per-block CRC mismatch during decode.
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let header_end = u32::from_le_bytes(bytes[4..8].try_into().unwrap()) as usize;
    // First block frame starts at header_end: 12-byte header then payload. Flip a
    // byte inside the payload of the first block.
    let payload_byte = header_end + 12;
    assert!(
        payload_byte < v5_footer_start(&bytes),
        "payload offset sanity"
    );
    bytes[payload_byte] ^= 0xFF;
    let res = v5_decompress_mutated(dir.path(), &bytes);
    assert!(
        res.is_err(),
        "block payload corruption must be rejected (per-block CRC), got Ok: {res:?}"
    );
    let err = res.unwrap_err().to_string();
    assert!(
        err.to_lowercase().contains("crc"),
        "expected a CRC-related error for block payload corruption, got: {err}"
    );
}

#[test]
fn v5_overlapping_spans_rejected() {
    // Make two frame spans overlap. The per-entry inline cross-check (which seeks
    // to each entry's `offset` and demands the inline v4 header's block_len /
    // record_count equal the footer's) runs BEFORE the global non-overlap gate,
    // so a span edit that breaks an entry's own inline match would trip the
    // inline check first. To isolate the overlap gate we duplicate entry 0 into
    // entry 1 (same offset, length, record_count): entry 1 then reads entry 0's
    // real inline header — which matches its (now identical) footer fields — so
    // both entries pass the inline cross-check, and the two identical spans
    // collide → "overlapping frame spans".
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let footer_start = v5_footer_start(&bytes);
    let e0 = v5_entry_offset(footer_start, 0);
    let e1 = v5_entry_offset(footer_start, 1);
    // Copy entry 0's offset(+7,8) + length(+15,8) + record_count(+23,8) onto
    // entry 1, leaving entry 1's chunk_index/role/mate/codec (+0..+7) intact so the
    // role/chunk-pairing contract is not what trips first.
    let e0_off = bytes[e0 + 7..e0 + 15].to_vec();
    let e0_len = bytes[e0 + 15..e0 + 23].to_vec();
    let e0_rc = bytes[e0 + 23..e0 + 31].to_vec();
    bytes[e1 + 7..e1 + 15].copy_from_slice(&e0_off);
    bytes[e1 + 15..e1 + 23].copy_from_slice(&e0_len);
    bytes[e1 + 23..e1 + 31].copy_from_slice(&e0_rc);
    v5_refresh_footer_crc(&mut bytes);
    let res = v5_decompress_mutated(dir.path(), &bytes);
    let err = res.unwrap_err().to_string();
    assert!(
        err.contains("overlapping frame spans"),
        "expected the overlap gate to fire, got: {err}"
    );
}

#[test]
fn v5_offset_overflow_rejected() {
    // Set an entry's length to u64::MAX so offset+length overflows. Refresh CRC →
    // the overflow guard must fire ("offset+length overflow").
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let footer_start = v5_footer_start(&bytes);
    // length of entry 0 lives at +15 within the 31-byte entry.
    let len_off = v5_entry_offset(footer_start, 0) + 15;
    bytes[len_off..len_off + 8].copy_from_slice(&u64::MAX.to_le_bytes());
    v5_refresh_footer_crc(&mut bytes);
    let res = v5_decompress_mutated(dir.path(), &bytes);
    let err = res.unwrap_err().to_string();
    assert!(
        err.contains("offset+length overflow"),
        "expected offset+length overflow rejection, got: {err}"
    );
}

#[test]
fn v5_role_corruption_rejected() {
    // Change an entry's role byte to Nmask (2), which single-end v5 never emits.
    // Refresh CRC → the decoder must reject the unexpected Nmask frame.
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let footer_start = v5_footer_start(&bytes);
    // role byte of entry 0 lives at +4 within the entry.
    let role_off = v5_entry_offset(footer_start, 0) + 4;
    bytes[role_off] = 2; // StreamRole::Nmask
    v5_refresh_footer_crc(&mut bytes);
    let res = v5_decompress_mutated(dir.path(), &bytes);
    let err = res.unwrap_err().to_string();
    assert!(
        err.contains("Nmask")
            || err.contains("unknown role byte")
            || err.contains("record counts disagree")
            || err.contains("!= footer"),
        "expected a role-corruption rejection (Nmask / unknown role / count disagreement), got: {err}"
    );

    // Also exercise an entirely out-of-range role byte (not a defined variant) →
    // ChunkDirectory::parse must reject "unknown role byte".
    let mut bytes2 = fs::read(&archive).unwrap();
    let fs2 = v5_footer_start(&bytes2);
    let role_off2 = v5_entry_offset(fs2, 0) + 4;
    bytes2[role_off2] = 99; // not a valid StreamRole
    v5_refresh_footer_crc(&mut bytes2);
    let res2 = v5_decompress_mutated(dir.path(), &bytes2);
    let err2 = res2.unwrap_err().to_string();
    assert!(
        err2.contains("unknown role byte"),
        "expected unknown-role-byte rejection, got: {err2}"
    );
}

#[test]
fn v5_single_end_rejects_nonzero_mate() {
    // Single-end v5 never emits mate != 0. Set entry 0's mate byte (+5) to 1 and
    // refresh the footer CRC → the single-end validator must reject it.
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let footer_start = v5_footer_start(&bytes);
    let mate_off = v5_entry_offset(footer_start, 0) + 5;
    bytes[mate_off] = 1;
    v5_refresh_footer_crc(&mut bytes);
    let res = v5_decompress_mutated(dir.path(), &bytes);
    let err = res.unwrap_err().to_string();
    assert!(
        err.contains("mate"),
        "expected a mate-rejection error, got: {err}"
    );
}

#[test]
fn v5_single_end_rejects_headerdelta_role() {
    // Single-end v5 never emits HeaderDelta (role 5). Set entry 0's role byte (+4)
    // to 5 and refresh the footer CRC → the single-end validator must reject it.
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let footer_start = v5_footer_start(&bytes);
    let role_off = v5_entry_offset(footer_start, 0) + 4;
    bytes[role_off] = 5; // StreamRole::HeaderDelta
    v5_refresh_footer_crc(&mut bytes);
    let res = v5_decompress_mutated(dir.path(), &bytes);
    let err = res.unwrap_err().to_string();
    assert!(
        err.contains("HeaderDelta"),
        "expected a HeaderDelta-rejection error, got: {err}"
    );
}

#[test]
fn v5_single_end_rejects_paired_archive_type() {
    // archive_type is byte 3 of the front header. Flipping a single-end v5 archive's
    // type to 1 (paired) is now caught by the header CRC32 before any dispatch
    // happens — a strictly earlier and stronger gate than the paired directory
    // validator that used to catch it (which only fired after routing to the paired
    // decoder). The invariant under test is unchanged: a mistyped archive can never
    // be mis-decoded.
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    bytes[3] = 1;
    let err = v5_decompress_mutated(dir.path(), &bytes)
        .expect_err("a mistyped archive must not decode")
        .to_string();
    assert!(
        err.contains("CRC32"),
        "expected the front-header CRC to reject the flipped archive_type, got: {err}"
    );
}

#[test]
fn v5_overlarge_footer_len_rejected() {
    // Rewrite the locator's footer_len ([len-20 .. len-12]) to a huge value → the
    // MAX_FOOTER_BYTES cap (or the underflow guard) must reject it before the
    // footer is allocated/read. We do NOT refresh the CRC; the size gate fires
    // first.
    let dir = TempDir::new().unwrap();
    let archive = make_v5(dir.path());
    let mut bytes = fs::read(&archive).unwrap();
    let len = bytes.len();
    // A value far above MAX_FOOTER_BYTES (256 MiB) but below u64::MAX so it is the
    // cap check, not the underflow guard, that fires.
    bytes[len - 20..len - 12].copy_from_slice(&(1u64 << 40).to_le_bytes());
    let res = v5_decompress_mutated(dir.path(), &bytes);
    let err = res.unwrap_err().to_string();
    assert!(
        err.contains("footer_len") && err.contains("exceeds cap"),
        "expected footer_len cap rejection, got: {err}"
    );
}

// Regression: libbsc's OpenMP multithreaded BWT (used by ultra's big-block path)
// intermittently produced a CORRUPT, non-decodable block on SMALL, highly
// repetitive inputs (~2/3 of runs on 20000 byte-identical short reads → a ~320KB
// degenerate block). Root cause: the MT gate keyed on the configured block-size
// *target* (188 MiB for ultra), not the *actual* block size, so a tiny block was
// still routed through MT. The fix routes small actual blocks through
// single-thread BSC. Loop several times — every run must roundtrip losslessly.
#[test]
fn ultra_degenerate_small_input_roundtrips() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("degen.fastq");
    let mut s = String::new();
    for i in 0..20_000 {
        s.push_str(&format!("@r{i}\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n"));
    }
    fs::write(&input, &s).unwrap();
    for iter in 0..8 {
        let archive = dir.path().join(format!("degen{iter}.qz"));
        let out = dir.path().join(format!("degen{iter}.out"));
        let cfg = CompressConfig {
            input: vec![input.clone()],
            output: archive.clone(),
            working_dir: dir.path().to_path_buf(),
            threads: 1,
            ultra: Some(1),
            ..CompressConfig::default()
        };
        qz_lib::compression::compress(&cfg).unwrap();
        qz_lib::compression::decompress(&decompress_args(
            archive,
            out.clone(),
            dir.path().to_path_buf(),
        ))
        .unwrap();
        assert_eq!(
            fs::read(&out).unwrap(),
            s.as_bytes(),
            "ultra degenerate roundtrip failed on iteration {iter}"
        );
    }
}

/// The README promises byte-identical output, and line terminators are the part a
/// line-based comparison cannot see — which is exactly why CRLF being normalized
/// to LF went unnoticed for so long. These go through the oracle at `ByteExact`.
#[test]
fn crlf_input_round_trips_byte_identically() {
    let crlf = MULTI_READ_DATA.replace('\n', "\r\n");
    let (original, decompressed) = roundtrip_bytes(&crlf, |_| {});
    assert!(
        original.windows(2).any(|w| w == b"\r\n"),
        "fixture lost its CRLF before compress"
    );
    assert_roundtrip(
        "qz single-end, CRLF input",
        Fidelity::ByteExact,
        &original,
        &decompressed,
    );
}

#[test]
fn lf_input_still_round_trips_byte_identically() {
    // The other half of the flag: an LF archive must not gain carriage returns.
    let (original, decompressed) = roundtrip_bytes(MULTI_READ_DATA, |_| {});
    assert!(!decompressed.contains(&b'\r'), "LF input gained a CR");
    assert_roundtrip(
        "qz single-end, LF input",
        Fidelity::ByteExact,
        &original,
        &decompressed,
    );
}

#[test]
fn crlf_fasta_round_trips_byte_identically() {
    // FASTA takes a different assembly branch (no '+'/quality lines), so the
    // terminator has to reach that branch too.
    let fasta = ">seq1\r\nACGTACGTACGTACGT\r\n>seq2\r\nTGCATGCATGCATGCA\r\n";
    let (original, decompressed) = roundtrip_bytes(fasta, |c| c.fasta = true);
    assert_roundtrip(
        "qz single-end FASTA, CRLF input",
        Fidelity::ByteExact,
        &original,
        &decompressed,
    );
}

#[test]
fn mixed_line_endings_fail_the_compress_with_an_actionable_message() {
    // One flag cannot describe a mixed file. Refusing beats silently rewriting.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input = temp_path.join("mixed.fastq");
    fs::write(&input, "@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\nACGT\n+\nIIII\n").unwrap();
    let err = qz_lib::compression::compress(&CompressConfig {
        input: vec![input],
        output: temp_path.join("mixed.qz"),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    })
    .expect_err("a file mixing CRLF and LF must be refused");
    let msg = format!("{err:#}");
    assert!(msg.contains("line ending"), "got: {msg}");
    assert!(msg.contains("dos2unix"), "must say what to do; got: {msg}");
}

#[test]
fn crlf_paired_round_trips_byte_identically() {
    // Paired takes a different producer and a different assembly call, and the ONE
    // archive flag has to cover both mates.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let r1_text = "@r1/1\r\nACGTACGT\r\n+\r\nIIIIIIII\r\n@r2/1\r\nTGCATGCA\r\n+\r\nHHHHHHHH\r\n";
    let r2_text = "@r1/2\r\nGGGGCCCC\r\n+\r\nJJJJJJJJ\r\n@r2/2\r\nAAAATTTT\r\n+\r\nKKKKKKKK\r\n";
    let r1 = temp_path.join("r1.fastq");
    let r2 = temp_path.join("r2.fastq");
    fs::write(&r1, r1_text).unwrap();
    fs::write(&r2, r2_text).unwrap();
    let archive = temp_path.join("p.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![r1.clone(), r2.clone()],
        output: archive.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    })
    .unwrap();
    // Paired decompress takes ONE -o and uses it as a prefix (_R1/_R2).
    let prefix = temp_path.join("out");
    qz_lib::compression::decompress(&decompress_args(archive, prefix, temp_path.clone())).unwrap();
    assert_roundtrip(
        "qz paired R1, CRLF input",
        Fidelity::ByteExact,
        r1_text.as_bytes(),
        &fs::read(temp_path.join("out_R1.fastq")).unwrap(),
    );
    assert_roundtrip(
        "qz paired R2, CRLF input",
        Fidelity::ByteExact,
        r2_text.as_bytes(),
        &fs::read(temp_path.join("out_R2.fastq")).unwrap(),
    );
}

#[test]
fn paired_mates_with_different_line_endings_are_refused() {
    // One flag covers both mates, so rewriting one to match the other would be a
    // silent byte change in exactly the file the user did not ask to convert.
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let r1 = temp_path.join("r1.fastq");
    let r2 = temp_path.join("r2.fastq");
    fs::write(&r1, "@r1/1\r\nACGT\r\n+\r\nIIII\r\n").unwrap();
    fs::write(&r2, "@r1/2\nACGT\n+\nIIII\n").unwrap();
    let err = qz_lib::compression::compress(&CompressConfig {
        input: vec![r1, r2],
        output: temp_path.join("p.qz"),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    })
    .expect_err("mates with different line endings must be refused");
    let msg = format!("{err:#}");
    assert!(msg.contains("line ending"), "got: {msg}");
}

/// A FASTQ whose first chunk is all one length but which varies later is VALID input.
/// Constant-length framing is committed from chunk 0 and used to hard-fail it, with an
/// error naming the manual way out.
///
/// It is now recovered automatically: the attempt is discarded and the whole
/// compression restarts with framing disabled. Per-chunk framing would be better still
/// (a varying chunk would cost only itself) but is not reachable in this engine —
/// blocks are dispatched and compressed long before a chunk closes, so by the time a
/// violating record appears most of the chunk is already framed without varints.
const VARIABLE_LATER_DATA: &str = "\
@r1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n\
@r2\nTGCATGCATGCATGCA\n+\nHHHHHHHHHHHHHHHH\n\
@r3\nAAAACCCCGGGGTTTTAAAA\n+\nBBBBBBBBBBBBBBBBBBBB\n";

#[test]
fn variable_lengths_after_chunk_zero_are_recovered_automatically() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input = temp_path.join("var.fastq");
    fs::write(&input, VARIABLE_LATER_DATA).unwrap();
    let archive = temp_path.join("var.qz");
    let mut cfg = CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    // Force a chunk boundary after the first two (equal-length) records so chunk 0
    // establishes a constant length that record 3 then breaks.
    cfg.advanced.chunk_records = 2;
    qz_lib::compression::compress(&cfg).expect("the violation must be recovered, not refused");

    // Recovering into a corrupt archive would be worse than the refusal it replaced,
    // so the roundtrip is the assertion that matters here.
    let out = temp_path.join("var.out.fastq");
    qz_lib::compression::decompress(&decompress_args(archive, out.clone(), temp_path))
        .expect("the recovered archive must decode");
    assert_eq!(
        fs::read_to_string(&out).unwrap(),
        VARIABLE_LATER_DATA,
        "the recovered archive must reproduce the input exactly"
    );
}

#[test]
fn const_lengths_off_compresses_a_file_that_changes_length_later() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input = temp_path.join("var.fastq");
    fs::write(&input, VARIABLE_LATER_DATA).unwrap();
    let archive = temp_path.join("var.qz");
    let mut cfg = CompressConfig {
        input: vec![input.clone()],
        output: archive.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = 2;
    cfg.advanced.const_lengths = false;
    qz_lib::compression::compress(&cfg).unwrap();
    let out = temp_path.join("out.fastq");
    qz_lib::compression::decompress(&decompress_args(archive, out.clone(), temp_path)).unwrap();
    assert_eq!(fs::read_to_string(&out).unwrap(), VARIABLE_LATER_DATA);
}

/// The '+' separator line may repeat the record id (the canonical SRA form). qz read
/// the line only to check it starts with '+', then discarded the rest — so the output
/// was not byte-identical, and deep verify could not see it because its CRC is taken
/// over the RECONSTRUCTED bytes, not the original.
const PLUS_ID_DATA: &str = "\
@SRR001666.1 071112_SLXA-EAS1_s_7:5:1:817:345 length=36\n\
GGGTGATGGCCGCTGCCGATGGCGTCAAATCCCACC\n\
+SRR001666.1 071112_SLXA-EAS1_s_7:5:1:817:345 length=36\n\
IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n\
@SRR001666.2 071112_SLXA-EAS1_s_7:5:1:801:338 length=36\n\
GTTCAGGGATACGACGTTTGTATTTTAAGAATCTGA\n\
+SRR001666.2 071112_SLXA-EAS1_s_7:5:1:801:338 length=36\n\
IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n";

#[test]
fn plus_line_repeating_the_id_round_trips_byte_identically() {
    let (original, decompressed) = roundtrip(PLUS_ID_DATA, |_| {});
    assert_eq!(
        original, decompressed,
        "a '+' line that repeats the id must be re-emitted, not replaced with a bare '+'"
    );
}

#[test]
fn bare_plus_line_still_round_trips_byte_identically() {
    // The other half: a plain '+' must not gain the id.
    let (original, decompressed) = roundtrip(MULTI_READ_DATA, |_| {});
    assert!(!decompressed.contains("+read"), "bare '+' gained an id");
    assert_eq!(original, decompressed);
}

/// `--to-fasta` (the flag formerly spelled `--no-quality`) drops the quality stream.
/// It must emit valid FASTA — `>id` + sequence, two lines — NOT a 4-line FASTQ record
/// with an empty quality line, which is what it used to write and which qz's own
/// reader rejects (it enforces seq.len() == qual.len()).
///
/// The oracle is qz's own FASTA reader: if qz cannot re-read what qz just wrote, the
/// output is not FASTA.
#[test]
fn to_fasta_output_is_readable_fasta() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();
    let input = temp_path.join("in.fastq");
    fs::write(&input, MULTI_READ_DATA).unwrap();
    let archive = temp_path.join("nq.qz");
    qz_lib::compression::compress(&CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        no_quality: true,
        ..CompressConfig::default()
    })
    .unwrap();
    let out = temp_path.join("out.fasta");
    qz_lib::compression::decompress(&decompress_args(archive, out.clone(), temp_path.clone()))
        .unwrap();

    let text = fs::read_to_string(&out).unwrap();
    assert!(
        text.starts_with('>'),
        "quality-less output must be FASTA (leading '>'), got:\n{text}"
    );
    assert!(
        !text.contains("\n+\n"),
        "quality-less output must not carry a FASTQ '+' line:\n{text}"
    );

    let f = fs::File::open(&out).unwrap();
    let mut r = qz_lib::io::FastqReader::new(std::io::BufReader::new(f), true);
    let mut n = 0;
    while let Some(rec) = r.next().unwrap_or_else(|e| {
        panic!(
            "qz cannot re-read its own quality-less output: {e}\n{}",
            fs::read_to_string(&out).unwrap()
        )
    }) {
        assert!(
            rec.quality.is_none() || rec.quality.as_ref().map_or(0, |q| q.len()) == 0,
            "FASTA records carry no quality"
        );
        assert!(!rec.sequence.is_empty(), "sequence must survive");
        n += 1;
    }
    assert_eq!(n, 3);
}

/// Regression: a zero-length read that appears AFTER chunk 0.
///
/// `Auto` resolves the quality codec from chunk 0 only (`chunk_has_empty_quality`
/// samples that one chunk), and the choice is committed to the front header, so an
/// empty read further into the file still reaches the fqzcomp encoder — which cannot
/// represent one. Round-1 fixed the chunk-0 case; this is the tail the sampling misses.
///
/// The compressor is allowed to refuse, but the remedy its error names MUST work. This
/// pins that contract: the BSC quality backend (`quality_compressor = Bsc`, the
/// `--config` discriminant 1) round-trips the same input byte-identically.
#[test]
fn zero_length_read_after_chunk_zero_is_compressible_via_the_named_remedy() {
    use qz_lib::cli::QualityCompressor;

    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path().to_path_buf();

    // Chunk 0 must be big enough that `Auto` actually picks fqzcomp, or the test is a
    // tautology: below `MIN_READS_QUALITY_CTX` (100_000) Auto resolves to Bsc anyway and
    // the fqz path is never taken. Verified by sabotage — at 240 records, dropping the
    // remedy below still passed. So: 100_001 clean records in chunk 0, then the empty
    // read in chunk 1, past the chunk the codec was resolved and committed from.
    const CHUNK0: usize = 100_001;
    let mut data = String::with_capacity(CHUNK0 * 40);
    for i in 0..CHUNK0 {
        data.push_str(&format!("@r{i}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n"));
    }
    data.push_str("@empty\n\n+\n\n");
    for i in 0..8 {
        data.push_str(&format!("@t{i}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n"));
    }
    let input_fastq = temp_path.join("late_empty.fastq");
    fs::write(&input_fastq, &data).unwrap();

    let archive_path = temp_path.join("late_empty.qz");
    let mut args = CompressConfig {
        input: vec![input_fastq],
        output: archive_path.clone(),
        working_dir: temp_path.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    args.advanced.chunk_records = CHUNK0;
    // The two knobs the error message names. `const_lengths` must go too: the empty
    // read breaks the constant-length framing committed from chunk 0.
    args.advanced.quality_compressor = QualityCompressor::Bsc;
    args.advanced.const_lengths = false;

    qz_lib::compression::compress(&args)
        .expect("the remedy named in the empty-quality error must actually compress");

    let output_fastq = temp_path.join("late_empty.out.fastq");
    qz_lib::compression::decompress(&decompress_args(
        archive_path,
        output_fastq.clone(),
        temp_path,
    ))
    .expect("archive must decode");
    assert_eq!(
        data,
        fs::read_to_string(&output_fastq).unwrap(),
        "a FASTQ with a zero-length read past chunk 0 must round-trip byte-identically"
    );
}

/// The defect this whole change exists for: qz appended a line terminator the input
/// never had. Measured before the fix: a 569-byte LF file came back 570 bytes, and a
/// 649-byte file ending in a bare `\r` came back 650.
///
/// The third case is the one a boolean could not have fixed. `\r` at EOF is HALF a
/// CRLF terminator, so "did it end with a terminator?" has no correct answer; the
/// footer stores a byte COUNT and decode emits `&nl[..count]`.
#[test]
fn inputs_with_a_short_final_terminator_round_trip_byte_identically() {
    for (name, data) in [
        ("lf, unterminated", "@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\nJJJJ"),
        ("crlf, unterminated", "@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\r\nTTTT\r\n+\r\nJJJJ"),
        ("crlf, bare cr", "@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\r\nTTTT\r\n+\r\nJJJJ\r"),
        // Controls: a normally terminated file must be untouched by all of this.
        ("lf, terminated", "@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\nJJJJ\n"),
        ("crlf, terminated", "@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\r\nTTTT\r\n+\r\nJJJJ\r\n"),
    ] {
        let (original, decompressed) = roundtrip_bytes(data, |_| {});
        assert_roundtrip(name, Fidelity::ByteExact, &original, &decompressed);
    }
}

/// The v5 footer stores ONE `fasta_wrap_width` and ONE `fasta_max_line`, while
/// `final_terminator_len` is per-mate. That asymmetry is only sound because FASTA is
/// single-end: `reject_unsupported_common` refuses `--fasta` in paired and reference
/// modes. Three outside reviewers independently read the asymmetry as a paired-FASTA
/// data-loss bug, so pin the assumption rather than leave it to a comment.
///
/// If paired FASTA is ever implemented, this test fails — and the fix is to make those
/// two footer fields per-mate, exactly like `final_terminator_len`.
#[test]
fn paired_fasta_is_refused_so_one_wrap_width_suffices() {
    let dir = TempDir::new().unwrap(); // already imported at the top of this file
    let r1 = dir.path().join("r1.fa");
    let r2 = dir.path().join("r2.fa");
    std::fs::write(&r1, b">a/1\nACGT\nAC\n").unwrap();
    std::fs::write(&r2, b">a/2\nACGT\nACGT\n").unwrap();

    let cfg = qz_lib::cli::CompressConfig {
        input: vec![r1, r2],
        output: dir.path().join("out.qz"),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        fasta: true,
        ..qz_lib::cli::CompressConfig::default()
    };
    let err = qz_lib::compression::compress(&cfg)
        .expect_err("paired FASTA must be refused; if it is now supported, fasta_wrap_width and fasta_max_line must become per-mate")
        .to_string();
    assert!(
        err.contains("FASTA not supported"),
        "the refusal must name FASTA, got: {err}"
    );
}

#[test]
fn paired_crlf_survives_a_mixed_r2_header_codec_archive() {
    // Paired decode has TWO decoders. The streaming one honours the archive's line
    // ending; the serial "legacy" one (`paired/mod.rs`) exists only for archives whose
    // R2 header codec DIFFERS between chunks, which the streaming engine cannot
    // express. That second decoder hardcoded `\n` and `\n+\n`, so a CRLF archive
    // routed to it came back with every CR stripped — 160 bytes lost on 40 records,
    // with compress, decompress AND deep verify all exiting 0.
    //
    // The fixture forces the mixed-codec shape rather than hoping for it: chunk 0's R2
    // ids mirror R1 (delta wins), chunk 1's are unrelated (columnar wins). That is the
    // ONLY way to reach the second decoder, and if it stops working this test passes
    // vacuously through the streaming path — which is why it must be seen to FAIL
    // before the fix.
    let temp_dir = TempDir::new().unwrap();
    let tp = temp_dir.path().to_path_buf();
    let n = 40usize;
    let mut s1 = String::new();
    let mut s2 = String::new();
    for i in 0..n {
        let q = "IIIIIIIIII";
        s1.push_str(&format!("@read{i}/1\r\nACGTACGTAC\r\n+\r\n{q}\r\n"));
        if i < 20 {
            s2.push_str(&format!("@read{i}/2\r\nACGTACGTAC\r\n+\r\n{q}\r\n"));
        } else {
            // High-entropy, unrelated to R1 -> delta loses, columnar wins for chunk 1.
            s2.push_str(&format!(
                "@x{}z{}q{}\r\nACGTACGTAC\r\n+\r\n{q}\r\n",
                i * 7919,
                i * 104729,
                i * 15485863
            ));
        }
    }
    let r1 = tp.join("r1.fastq");
    let r2 = tp.join("r2.fastq");
    fs::write(&r1, &s1).unwrap();
    fs::write(&r2, &s2).unwrap();

    let archive = tp.join("p.qz");
    let mut c = CompressConfig {
        input: vec![r1, r2],
        output: archive.clone(),
        working_dir: tp.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    c.advanced.chunk_records = 20; // two chunks, so the codec choice can differ
    qz_lib::compression::compress(&c).expect("paired compress");

    let prefix = tp.join("out");
    qz_lib::compression::decompress(&decompress_args(archive, prefix, tp.clone())).unwrap();
    assert_roundtrip(
        "qz paired R1, CRLF, mixed R2 header codec",
        Fidelity::ByteExact,
        s1.as_bytes(),
        &fs::read(tp.join("out_R1.fastq")).unwrap(),
    );
    assert_roundtrip(
        "qz paired R2, CRLF, mixed R2 header codec",
        Fidelity::ByteExact,
        s2.as_bytes(),
        &fs::read(tp.join("out_R2.fastq")).unwrap(),
    );
}

#[test]
fn interleaved_crlf_survives_a_mixed_r2_header_codec_archive() {
    // Sibling of `paired_crlf_survives_a_mixed_r2_header_codec_archive`, for the OTHER
    // legacy formatter. `emit_records_interleaved` is a separate function serving
    // `decompress_interleaved`, and it carried the same hardcoded `\n` / `\n+\n`.
    // Fixing only the two-file path would have left this one corrupting CRLF archives,
    // which is precisely the copy-paste failure this whole change exists to end.
    let temp_dir = TempDir::new().unwrap();
    let tp = temp_dir.path().to_path_buf();
    let n = 40usize;
    let mut s1 = String::new();
    let mut s2 = String::new();
    let mut want = String::new();
    for i in 0..n {
        let q = "IIIIIIIIII";
        let a = format!("@read{i}/1\r\nACGTACGTAC\r\n+\r\n{q}\r\n");
        let b = if i < 20 {
            format!("@read{i}/2\r\nACGTACGTAC\r\n+\r\n{q}\r\n")
        } else {
            format!(
                "@x{}z{}q{}\r\nACGTACGTAC\r\n+\r\n{q}\r\n",
                i * 7919,
                i * 104729,
                i * 15485863
            )
        };
        s1.push_str(&a);
        s2.push_str(&b);
        // Interleaved output is r0/1, r0/2, r1/1, r1/2, ...
        want.push_str(&a);
        want.push_str(&b);
    }
    let r1 = tp.join("r1.fastq");
    let r2 = tp.join("r2.fastq");
    fs::write(&r1, &s1).unwrap();
    fs::write(&r2, &s2).unwrap();

    let archive = tp.join("p.qz");
    let mut c = CompressConfig {
        input: vec![r1, r2],
        output: archive.clone(),
        working_dir: tp.clone(),
        threads: 1,
        ..CompressConfig::default()
    };
    c.advanced.chunk_records = 20;
    qz_lib::compression::compress(&c).expect("paired compress");

    let out = tp.join("inter.fastq");
    qz_lib::compression::decompress_interleaved(&decompress_args(
        archive,
        out.clone(),
        tp.clone(),
    ))
    .unwrap();
    assert_roundtrip(
        "qz interleaved, CRLF, mixed R2 header codec",
        Fidelity::ByteExact,
        want.as_bytes(),
        &fs::read(&out).unwrap(),
    );
}
