//! In-crate streaming-compress golden + roundtrip matrix. The single-end compress
//! engine is now block-granular streaming only (the legacy engine and the Legacy-vs-
//! Streaming A/B seam were removed). These tests pin the public `compress()` output
//! to FNV-1a/64 goldens — the byte-identical legacy fingerprints captured before the
//! deletion — and exercise the full decode roundtrip + clean-abort contract.
//!
//! Every fqz-quality golden here was regenerated when the fqz blob frame gained a
//! per-sub-chunk uncompressed-byte count (`+8` bytes per sub-chunk): the decoder
//! needs that figure to bound `fqz_decompress`'s internal allocation, because the
//! previous `reads x 64 KiB` heuristic rejected valid long reads. The deltas are
//! exactly `8 x sub-chunks`, which is what makes the regeneration checkable.
//!
//! They were regenerated a second time when the v5 front header gained a CRC32 in
//! four of its reserved-zero body bytes (block frames and the footer were already
//! CRC'd; the header was not, so one flipped bit there silently changed decode
//! semantics). That change alters header CONTENT only — every archive length is
//! unchanged, which is what makes THAT regeneration checkable.
//!
//! They were regenerated a third time when the v5 footer gained
//! `final_terminator_len: [u8; 2]` (`FOOTER_MAGIC` `QZFOOTR1` -> `QZFOOTR2`), so qz
//! stops appending a line terminator the input never had. The footer prefix widened
//! 16 -> 18 and nothing else moved, so every archive here is exactly `+2` bytes —
//! verified for all 23, and the regeneration script REFUSED any golden whose delta
//! was not 2, so a real regression could not ride along in the bulk update.
//!
//! The five `m_ref_*` goldens pinned only a hash at the time and could not
//! participate in that check: a moved hash is equally consistent with "+2 footer
//! bytes" and "reference mode corrupted the archive". Their `+2` was established by
//! measuring the archive lengths at the parent commit, and they now pin
//! `(len, hash)` like the rest so the next format change is checkable without that
//! detour.
//!
//! They were regenerated a FOURTH time when the v5 footer gained `fasta_wrap_width:
//! u16` (`QZFOOTR2` -> `QZFOOTR3`), so qz stops reflowing wrapped FASTA onto one
//! line. The footer prefix widened 18 -> 20 and nothing else moved, so every archive
//! here is again exactly `+2` bytes. All 23 were checked and the update REFUSED any
//! golden whose delta was not 2 — this time including the `m_ref_*` five, which is
//! what pinning `(len, hash)` last time bought.
//!
//! They were regenerated a FIFTH time when the v5 footer gained `fasta_max_line: u32`
//! (`QZFOOTR3` -> `QZFOOTR4`), which records the longest FASTA sequence line so `qz
//! merge` can prove adopting another shard's wrap width is lossless. The footer prefix
//! widened 20 -> 24 and nothing else moved, so every archive here is exactly `+4` bytes
//! — the width of the new `u32`. All 23 were checked and the update REFUSED any golden
//! whose delta was not 4, so a real regression could not ride along in the bulk update.
use crate::cli::{CompressConfig, QualityCompressor, QualityMode, ReferenceOptions};
use std::fs;
use std::path::PathBuf;
use tempfile::TempDir;

/// FNV-1a/64 over the whole archive — stable, dependency-free; any byte drift flips it.
fn archive_fingerprint(bytes: &[u8]) -> (usize, u64) {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01B3);
    }
    (bytes.len(), h)
}

/// Compress `data` through the PUBLIC `compress()` entry with `cfg_fn` overrides;
/// return the archive bytes. For ultra cases the cfg_fn sets `c.ultra = Some(level)`.
fn compress_archive(data: &[u8], cfg_fn: impl FnOnce(&mut CompressConfig)) -> Vec<u8> {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, data).unwrap();
    let out = dir.path().join("out.qz");
    let mut cfg = CompressConfig {
        input: vec![input],
        output: out.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        ..CompressConfig::default()
    };
    cfg_fn(&mut cfg);
    crate::compression::compress(&cfg).unwrap();
    fs::read(&out).unwrap()
}

/// Assert the public `compress()` archive matches the captured FNV golden. A drift
/// means the on-disk format changed: if that was deliberate, regenerate the constant.
fn assert_golden(data: &[u8], want: (usize, u64), cfg_fn: impl FnOnce(&mut CompressConfig)) {
    let got = archive_fingerprint(&compress_archive(data, cfg_fn));
    assert_eq!(
        got, want,
        "archive fingerprint drift — got (len {}, 0x{:016x}), want (len {}, 0x{:016x}); \
         regenerate intentionally if a deliberate format change landed",
        got.0, got.1, want.0, want.1
    );
}

/// Paired analog of `compress_archive`: writes R1/R2 to two files and drives the
/// public `compress()` with TWO inputs (`input.len()==2` ⇒ paired routing), returning
/// the archive bytes. Mirrors `compress_archive` exactly otherwise (threads:1 for
/// determinism).
fn compress_archive_paired(r1: &[u8], r2: &[u8], cfg_fn: impl FnOnce(&mut CompressConfig)) -> Vec<u8> {
    let dir = TempDir::new().unwrap();
    let in1 = dir.path().join("r1.fastq");
    let in2 = dir.path().join("r2.fastq");
    fs::write(&in1, r1).unwrap();
    fs::write(&in2, r2).unwrap();
    let out = dir.path().join("out.qz");
    let mut cfg = CompressConfig {
        input: vec![in1, in2],
        output: out.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        ..CompressConfig::default()
    };
    cfg_fn(&mut cfg);
    crate::compression::compress(&cfg).unwrap();
    fs::read(&out).unwrap()
}

fn assert_golden_paired(r1: &[u8], r2: &[u8], want: (usize, u64), cfg_fn: impl FnOnce(&mut CompressConfig)) {
    let got = archive_fingerprint(&compress_archive_paired(r1, r2, cfg_fn));
    assert_eq!(
        got, want,
        "paired archive fingerprint drift — got (len {}, 0x{:016x}), want (len {}, 0x{:016x}); \
         regenerate intentionally if a deliberate format change landed",
        got.0, got.1, want.0, want.1
    );
}

/// Two mates with shared read names and independent sequence/quality content. `q_kind`
/// selects the quality regime so a golden can exercise fqz (≥100K reads) vs BSC quality.
/// R2 ids equal R1 ids except the mate flag (so the R2 header-delta path is exercised).
fn gen_paired(n: usize, seq_len: usize, vary: bool) -> (Vec<u8>, Vec<u8>) {
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    for i in 0..n {
        let l1 = if vary { seq_len + i % 7 } else { seq_len };
        let l2 = if vary { seq_len + (i + 3) % 7 } else { seq_len };
        // R1/R2 ids share the stem; differ only in the trailing mate flag (delta-friendly).
        r1.extend_from_slice(format!("@SRR{i:09}.{i} 1:N:0:ACGT\n").as_bytes());
        r1.extend((0..l1).map(|j| b"ACGT"[(i + j) % 4]));
        r1.extend_from_slice(b"\n+\n");
        r1.extend((0..l1).map(|j| b'!' + ((i + j) % 40) as u8));
        r1.push(b'\n');
        r2.extend_from_slice(format!("@SRR{i:09}.{i} 2:N:0:ACGT\n").as_bytes());
        r2.extend((0..l2).map(|j| b"ACGT"[(i + j + 1) % 4]));
        r2.extend_from_slice(b"\n+\n");
        r2.extend((0..l2).map(|j| b'!' + ((i + j + 7) % 40) as u8));
        r2.push(b'\n');
    }
    (r1, r2)
}

// Paired byte-identity goldens. Originally captured on master c305888 (compress_paired_v5)
// as the streaming-rewrite migration oracle; REGENERATED when paired archives gained the
// `ChunkDecodedSizes(n_mates=2)` global (feeding paired NUMA direct-write decode). The size
// bump over the old goldens is exactly that global (a directory entry + a small per-chunk
// table frame), so these now pin the current paired format and catch any further drift.
#[test]
fn m_paired_default_bsc_quality() {
    // 5K pairs < 100K ⇒ Auto resolves to BSC quality for both mates.
    let (r1, r2) = gen_paired(5_000, 80, false);
    assert_golden_paired(&r1, &r2, (9093, 0x7449df36a55243d8), |c| { c.advanced.chunk_records = 2_000; });
}

#[test]
fn m_paired_fqz_quality() {
    // Explicit fqzcomp quality (codec 6), multi-chunk.
    let (r1, r2) = gen_paired(8_000, 60, false);
    assert_golden_paired(&r1, &r2, (59702, 0xf1a9d58f938386a3), |c| {
        c.advanced.chunk_records = 2_000;
        c.advanced.quality_compressor = QualityCompressor::Fqzcomp;
    });
}

#[test]
fn m_paired_variable_length() {
    let (r1, r2) = gen_paired(6_000, 50, true);
    assert_golden_paired(&r1, &r2, (20100, 0xbdfec62c4c9e7213), |c| { c.advanced.chunk_records = 1_500; });
}

// NOTE: paired REJECTS `header_compressor=Bsc` (see `paired_integration.rs::
// rejected_options_matrix`), so there is no BSC-headers paired golden — `compress()`
// would return Err and `compress_archive_paired`'s `.unwrap()` would panic.

#[test]
fn m_paired_single_chunk() {
    // One chunk (chunk_records ≥ n) — exercises the first-chunk-only path.
    let (r1, r2) = gen_paired(3_000, 100, false);
    assert_golden_paired(&r1, &r2, (3879, 0xe574a08e712436db), |c| { c.advanced.chunk_records = 5_000; });
}

/// `gen_paired` makes R2 ids differ from R1 by ONE byte (the mate flag), so the R2-header
/// delta is tiny and the `PairedHeaders` smaller-of decision ALWAYS picks `HeaderDelta`.
/// To also pin the INDEPENDENT-COLUMNAR branch, this generator gives R2 a completely
/// different (but structured) read-name scheme, so the R1→R2 delta is literal-heavy and
/// LARGER than R2's own columnar blob → mate-2 header = `Headers`/`CODEC_COLUMNAR`.
fn gen_paired_independent_r2(n: usize, seq_len: usize) -> (Vec<u8>, Vec<u8>) {
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    for i in 0..n {
        r1.extend_from_slice(format!("@SRR{i:09}.{i} 1:N:0:ACGT\n").as_bytes());
        r1.extend((0..seq_len).map(|j| b"ACGT"[(i + j) % 4]));
        r1.extend_from_slice(b"\n+\n");
        r1.extend((0..seq_len).map(|j| b'!' + ((i + j) % 40) as u8));
        r1.push(b'\n');
        // Unrelated, still-structured R2 names → big delta, small columnar.
        r2.extend_from_slice(format!("@LANE7:TILE{:05}:X{}:Y{}\n", n - i, (i * 31) % 9973, (i * 17) % 8101).as_bytes());
        r2.extend((0..seq_len).map(|j| b"ACGT"[(i + j + 1) % 4]));
        r2.extend_from_slice(b"\n+\n");
        r2.extend((0..seq_len).map(|j| b'!' + ((i + j + 7) % 40) as u8));
        r2.push(b'\n');
    }
    (r1, r2)
}

#[test]
fn m_paired_independent_columnar_r2_header() {
    // Forces the R2-header INDEPENDENT-COLUMNAR branch (the other goldens force delta).
    let (r1, r2) = gen_paired_independent_r2(5_000, 80);
    assert_golden_paired(&r1, &r2, (11093, 0xafc1a2e505b0de5d), |c| { c.advanced.chunk_records = 2_000; });
}

/// Synthetic FASTQ generator. `vary` makes per-record lengths differ (variable-length
/// framing exercises the per-record varint path); otherwise lengths are constant.
fn gen_fastq(n: usize, seq_len: usize, vary: bool) -> Vec<u8> {
    let mut s = Vec::new();
    for i in 0..n {
        let l = if vary { seq_len + (i % 7) } else { seq_len };
        s.extend_from_slice(format!("@SRR{:09}.{} read/1\n", i, i).as_bytes());
        s.extend(std::iter::repeat_n(b"ACGT"[i % 4], l));
        s.push(b'\n');
        s.extend_from_slice(b"+\n");
        s.extend(std::iter::repeat_n(b'!' + (i % 40) as u8, l));
        s.push(b'\n');
    }
    s
}

#[test]
fn m_default_fqz() {
    // ≥100K → Auto resolves quality to fqzcomp.
    let d = gen_fastq(120_000, 100, false);
    assert_golden(&d, (20124, 0x544cf96bc832d590), |_| {});
}

#[test]
fn m_default_fqz_multichunk() {
    let d = gen_fastq(120_000, 100, false);
    assert_golden(&d, (21611, 0x934cdbbd4748ae8c), |c| {
        c.advanced.chunk_records = 40_000;
    });
}

#[test]
fn m_bsc_quality() {
    let d = gen_fastq(5_000, 80, false);
    assert_golden(&d, (2045, 0x84cf8e1916cb754f), |c| {
        c.advanced.quality_compressor = QualityCompressor::Bsc;
    });
}

#[test]
fn m_variable_length() {
    let d = gen_fastq(8_000, 60, true);
    assert_golden(&d, (9934, 0xb5a6ec5ffc2dee64), |c| {
        c.advanced.chunk_records = 2_000;
    });
}

#[test]
fn m_bsc_headers() {
    let d = gen_fastq(8_000, 80, false);
    assert_golden(&d, (8776, 0xedf9aa0e4de73c0f), |c| {
        c.advanced.header_compressor = crate::cli::HeaderCompressor::Bsc;
        c.advanced.chunk_records = 2_000;
    });
}

#[test]
fn m_no_quality() {
    // Golden regenerated 2026-09-03: a quality-less archive now sets FLAG_FASTA, so it
    // decodes to valid FASTA instead of a 4-line FASTQ record with an empty quality
    // line. Only the flags byte and the header CRC moved — the archive LENGTH is
    // unchanged at 3698, and byte 9 goes 0x02 -> 0x06 (CONST_LENGTHS | FASTA).
    //
    // Golden regenerated again 2026-09-06: `--no-quality` now also sets the new
    // FLAG_HEADERS_ARE_FASTQ, so decode knows to swap the stored '@' for '>' instead of
    // doing so unconditionally. Again only the flags byte and header CRC moved — the
    // LENGTH is unchanged at 3702, and the flags byte goes 0x06 -> 0x26
    // (CONST_LENGTHS | FASTA | HEADERS_ARE_FASTQ).
    //
    // The literal below reads 3706, not 3702: a later commit on this same branch widened
    // the v5 footer by 4 bytes (`fasta_max_line: u32`, `QZFOOTR3` -> `QZFOOTR4`), which
    // moved every archive's length regardless of either flag change recorded above.
    let d = gen_fastq(8_000, 80, false);
    assert_golden(&d, (3706, 0x1a3eadf9df0f3f2a), |c| {
        c.no_quality = true;
        c.advanced.chunk_records = 2_000;
    });
}

#[test]
fn m_fasta() {
    let mut s = Vec::new();
    for i in 0..6_000 {
        s.extend_from_slice(format!(">seq{i}\n").as_bytes());
        s.extend(std::iter::repeat_n(b'A', 50));
        s.push(b'\n');
    }
    assert_golden(&s, (1190, 0x726c08d177e94aaa), |c| {
        c.fasta = true;
        c.advanced.chunk_records = 1_500;
    });
}

#[test]
fn m_const_length() {
    let d = gen_fastq(8_000, 100, false); // constant lengths
    assert_golden(&d, (6494, 0xcf9fe502c81fcd5f), |c| {
        c.advanced.chunk_records = 2_000;
    });
}

#[test]
fn m_rc_canon() {
    let d = gen_fastq(8_000, 80, false);
    assert_golden(&d, (6642, 0xcc9b1b418f15ddc2), |c| {
        c.advanced.rc_canon = true;
        c.advanced.sequence_hints = false; // rc_canon + hints is rejected by config guard
        c.advanced.chunk_records = 2_000;
    });
}

#[test]
fn m_sequence_hints() {
    let d = gen_fastq(8_000, 80, false);
    assert_golden(&d, (6374, 0xc4eb7eda65ef7e2d), |c| {
        c.advanced.sequence_hints = true;
        c.advanced.chunk_records = 2_000;
    });
}

#[test]
fn m_quality_binning() {
    // Regenerated when the duplicate Illumina binning table was deleted: scores are
    // now binned ONCE, so the stored values are the true Illumina 8-level ones
    // (previously every score was pushed a bin or two lower, which happened to
    // compress marginally smaller). See `mod.rs`'s `quality_binning_tests`.
    let d = gen_fastq(8_000, 80, false);
    assert_golden(&d, (1629, 0xe9be3d4952e31616), |c| {
        c.quality_mode = QualityMode::IlluminaBin;
    });
}

/// End-to-end guard for `-q illumina-bin`: compress then decompress through the
/// public entry points and assert the DECODED quality bytes are exactly the
/// Illumina 8-level representative values. A fingerprint golden alone cannot catch
/// a binning-table bug (it only says "the bytes changed"), and the encoder and the
/// decoder each apply the table, so only a decoded-value assertion pins both ends.
#[test]
fn illumina_bin_decodes_to_illumina_8_level_values() {
    use std::io::Write;
    // One record covering Phred 0..=41 so every Illumina bin boundary is exercised.
    let quals: Vec<u8> = (0u8..=41).map(|p| 33 + p).collect();
    let seq = vec![b'A'; quals.len()];
    let mut fastq = Vec::new();
    writeln!(fastq, "@r0").unwrap();
    fastq.extend_from_slice(&seq);
    fastq.extend_from_slice(b"\n+\n");
    fastq.extend_from_slice(&quals);
    fastq.push(b'\n');

    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, &fastq).unwrap();
    let archive = dir.path().join("out.qz");
    let cfg = CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        quality_mode: QualityMode::IlluminaBin,
        ..CompressConfig::default()
    };
    crate::compression::compress(&cfg).unwrap();

    let restored = dir.path().join("out.fastq");
    crate::compression::decompress(&crate::cli::DecompressConfig {
        input: archive,
        output: vec![restored.clone()],
        working_dir: dir.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 0,
        force: true,
    })
    .unwrap();

    let got = fs::read(&restored).unwrap();
    let qual_line = got.split(|&b| b == b'\n').nth(3).expect("quality line");
    let expected: Vec<u8> = (0u8..=41)
        .map(|phred| {
            33 + match phred {
                0..=9 => 6,
                10..=19 => 15,
                20..=24 => 22,
                25..=29 => 27,
                30..=34 => 33,
                35..=39 => 37,
                _ => 40,
            }
        })
        .collect();
    assert_eq!(
        qual_line, &expected[..],
        "illumina-bin decoded to the wrong representative values"
    );
}

/// Original small multi-chunk case (BSC quality, columnar headers) — kept as a
/// fast smoke test of the engine.
#[test]
fn m_default_multichunk_small() {
    // Distinct ids, constant 16bp seq AND 16-char qual.
    const SMALL: &str = "\
@SRR1.1 a\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n\
@SRR1.2 b\nTGCATGCATGCATGCA\n+\nHHHHHHHHHHHHHHHH\n\
@SRR1.3 c\nAAAACCCCGGGGTTTT\n+\nBBBBBBBBBBBBBBBB\n\
@SRR1.4 d\nGGGGTTTTAAAACCCC\n+\n????????????????\n";
    assert_golden(SMALL.as_bytes(), (746, 0xc90fe43eaa75448c), |c| {
        c.advanced.chunk_records = 2;
    });
}

/// A valid FASTQ containing an empty (zero-length) read must compress and round-trip.
///
/// `resolve_quality_compressor` picked fqzcomp purely from the RECORD COUNT, and
/// htscodecs' fqz encoder rejects any record with len <= 0, so a single empty read in
/// an otherwise ordinary file failed the whole compress after the codec was already
/// committed. The only escape was an undocumented `--config '{"quality_compressor":1}'`.
/// The codec choice must consider whether the data can actually be encoded.
#[test]
fn empty_read_falls_back_to_a_codec_that_can_encode_it() {
    let mut data = Vec::new();
    for i in 0..120_000 {
        if i == 50_000 {
            // A zero-length read: header, empty seq, '+', empty qual. The reader
            // accepts it and it is legal FASTQ.
            data.extend_from_slice(b"@empty\n\n+\n\n");
        } else {
            data.extend_from_slice(format!("@r{i}\n").as_bytes());
            data.extend(std::iter::repeat_n(b"ACGT"[i % 4], 60));
            data.extend_from_slice(b"\n+\n");
            data.extend(std::iter::repeat_n(b'!' + (i % 40) as u8, 60));
            data.push(b'\n');
        }
    }

    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, &data).unwrap();
    let archive = dir.path().join("out.qz");
    let cfg = CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        ..CompressConfig::default()
    };
    crate::compression::compress(&cfg)
        .expect("a FASTQ with an empty read must compress under the default (Auto) codec");

    let restored = dir.path().join("out.fastq");
    crate::compression::decompress(&crate::cli::DecompressConfig {
        input: archive,
        output: vec![restored.clone()],
        working_dir: dir.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 0,
        force: true,
    })
    .unwrap();
    assert_eq!(fs::read(&restored).unwrap(), data, "must round-trip byte-identically");
}

/// An archive from a NEWER format version must say so.
///
/// The dispatcher lumped "version != 5" into one message about v4/legacy archives,
/// so a v6 file produced by a future build was reported as an obsolete one and the
/// suggested remedy ("recompress with current qz") was exactly backwards.
#[test]
fn newer_archive_version_is_reported_as_newer_not_legacy() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, gen_fastq(500, 40, true)).unwrap();
    let archive = dir.path().join("out.qz");
    let cfg = CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        ..CompressConfig::default()
    };
    crate::compression::compress(&cfg).unwrap();

    let mut bytes = fs::read(&archive).unwrap();
    bytes[2] = 6; // a version this build does not know
    fs::write(&archive, &bytes).unwrap();

    let dcfg = crate::cli::DecompressConfig {
        input: archive.clone(),
        output: vec![dir.path().join("out.fastq")],
        working_dir: dir.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 0,
        force: true,
    };
    let err = crate::compression::decompress(&dcfg)
        .expect_err("an unknown archive version must be rejected")
        .to_string();
    assert!(
        err.contains('6') && (err.contains("newer") || err.contains("not supported")),
        "expected a message naming version 6, got: {err}"
    );
    assert!(
        !err.contains("v4/legacy"),
        "a newer-version archive must not be reported as a legacy one, got: {err}"
    );
}

/// `verify` must refuse a single-end archive whose front header was modified.
///
/// The top-level dispatcher routed on the raw `archive_type` byte without ever
/// parsing the header, so each per-mode verifier was free to skip that check —
/// and they did. Validating the header once, before routing, gives every mode the
/// same guarantee.
#[test]
fn verify_rejects_a_tampered_single_end_front_header() {
    for (byte, mask, what) in [
        (9usize, 0x04u8, "flags/FLAG_FASTA"),
        (8, 0x02, "encoding_type"),
        (10, 0x01, "quality_binning_code"),
    ] {
        let dir = TempDir::new().unwrap();
        let input = dir.path().join("in.fastq");
        fs::write(&input, gen_fastq(2_000, 60, true)).unwrap();
        let archive = dir.path().join("out.qz");
        let cfg = CompressConfig {
            input: vec![input],
            output: archive.clone(),
            working_dir: dir.path().to_path_buf(),
            threads: 1,
            ..CompressConfig::default()
        };
        crate::compression::compress(&cfg).unwrap();

        let mut bytes = fs::read(&archive).unwrap();
        bytes[byte] ^= mask;
        fs::write(&archive, &bytes).unwrap();

        for fast in [false, true] {
            let vcfg = crate::cli::VerifyConfig {
                input: archive.clone(),
                working_dir: dir.path().to_path_buf(),
                num_threads: 1,
                fast,
            };
            assert!(
                crate::compression::verify(&vcfg).is_err(),
                "verify(fast={fast}) accepted an archive with a flipped {what} byte"
            );
        }
    }
}

/// The guard above must not have been bought by rejecting everything.
#[test]
fn verify_accepts_an_intact_single_end_archive() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, gen_fastq(2_000, 60, true)).unwrap();
    let archive = dir.path().join("out.qz");
    let cfg = CompressConfig {
        input: vec![input],
        output: archive.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        ..CompressConfig::default()
    };
    crate::compression::compress(&cfg).unwrap();
    for fast in [false, true] {
        let vcfg = crate::cli::VerifyConfig {
            input: archive.clone(),
            working_dir: dir.path().to_path_buf(),
            num_threads: 1,
            fast,
        };
        crate::compression::verify(&vcfg)
            .unwrap_or_else(|e| panic!("verify(fast={fast}) rejected an intact archive: {e}"));
    }
}

/// A Streaming archive must decode (roundtrip) to the original FASTQ content.
/// Compresses through the public `compress()`, then `decompress`es and asserts equality.
#[test]
fn streaming_roundtrip_decodes() {
    // A multi-chunk, fqz-eligible input plus a small BSC-quality input, to cover both
    // quality backends through the full decode path.
    for (label, data, threshold_small) in [
        ("fqz-multichunk", gen_fastq(120_000, 100, false), false),
        ("bsc-small", gen_fastq(3_000, 60, true), true),
    ] {
        let dir = TempDir::new().unwrap();
        let input = dir.path().join("in.fastq");
        fs::write(&input, &data).unwrap();
        let arc = dir.path().join("out.qz");
        let mut cfg = CompressConfig {
            input: vec![input],
            output: arc.clone(),
            working_dir: dir.path().to_path_buf(),
            threads: 1,
            ..CompressConfig::default()
        };
        if threshold_small {
            cfg.advanced.chunk_records = 1_000;
        } else {
            cfg.advanced.chunk_records = 40_000;
        }
        crate::compression::compress(&cfg).unwrap();

        let out_fq = dir.path().join("decoded.fastq");
        let dcfg = crate::cli::DecompressConfig {
            input: arc,
            output: vec![out_fq.clone()],
            working_dir: dir.path().to_path_buf(),
            num_threads: 1,
            gzipped: false,
            gzip_level: 0,
            force: true,
        };
        crate::compression::decompress(&dcfg).unwrap();
        let decoded = fs::read(&out_fq).unwrap();
        assert_eq!(
            decoded, data,
            "streaming archive must decode byte-identically for case '{label}'"
        );
    }
}

/// Cleanup contract: a producer error mid-stream (AFTER the front header is written to
/// the temp) must return Err, leave NO archive at the final path, and leave NO sibling
/// `.tmp` behind (the drop guard fired). Cheap deterministic trigger — no 128 MB
/// oversize record needed.
///
/// The trigger used to be a const-length mismatch, which is no longer an error: it is
/// now recovered by restarting with framing disabled. A malformed record (quality
/// shorter than sequence) is the replacement — genuinely unrecoverable, and still
/// raised by the producer in chunk 1 rather than up-front.
#[test]
fn streaming_aborts_clean_on_producer_error() {
    // chunk 0 is 2 well-formed records; r3 (chunk 1) has 10 bases but 4 quality
    // characters, which the producer rejects mid-stream.
    let data = "\
@r1\nACGTACGTAC\n+\nIIIIIIIIII\n\
@r2\nACGTACGTAC\n+\nIIIIIIIIII\n\
@r3\nACGTACGTAC\n+\nIIII\n";
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, data).unwrap();
    let out = dir.path().join("out.qz");
    let mut cfg = CompressConfig {
        input: vec![input],
        output: out.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = 2;

    let r = crate::compression::compress(&cfg);
    assert!(r.is_err(), "a malformed record must error");
    assert!(!out.exists(), "no partial archive may remain at the final path");
    let leftover: Vec<_> = fs::read_dir(dir.path())
        .unwrap()
        .filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_string_lossy().contains(".tmp"))
        .collect();
    assert!(
        leftover.is_empty(),
        "the sibling temp must be cleaned up, found {leftover:?}"
    );
}

/// The retry's cleanup contract. A const-length violation now restarts the whole
/// compression with framing disabled, so there are TWO temp files over the job's life
/// and the discarded first one must not survive. A leaked `.tmp` here would be a
/// silent per-run disk leak on exactly the inputs the recovery exists for.
#[test]
fn the_const_length_retry_leaves_no_temp_from_the_discarded_attempt() {
    // chunk 0 (2 records, len 10) commits const_seq_len=10; r3 (len 11) violates it.
    let data = "\
@r1\nACGTACGTAC\n+\nIIIIIIIIII\n\
@r2\nACGTACGTAC\n+\nIIIIIIIIII\n\
@r3\nACGTACGTACG\n+\nIIIIIIIIIII\n";
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, data).unwrap();
    let out = dir.path().join("out.qz");
    let mut cfg = CompressConfig {
        input: vec![input],
        output: out.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = 2;

    crate::compression::compress(&cfg).expect("the const-length violation must be recovered");
    assert!(out.exists(), "the retry must publish an archive");
    let leftover: Vec<_> = fs::read_dir(dir.path())
        .unwrap()
        .filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_string_lossy().contains(".tmp"))
        .collect();
    assert!(
        leftover.is_empty(),
        "the abandoned first attempt's temp must be gone, found {leftover:?}"
    );
}

/// Ultra L1 (big blocks) golden. 120K reads ⇒ fqz quality, so this also exercises
/// fqz-through-ultra (not just BSC big blocks).
#[test]
fn m_ultra_identical() {
    let d = gen_fastq(120_000, 100, false);
    assert_golden(&d, (20124, 0x7ad5aa28b4702fc0), |c| {
        c.ultra = Some(1);
    });
}

/// Degenerate tiny input through ultra (the MT-BSC degenerate-corruption guard,
/// finding_ultra_mtbsc_degenerate_corruption): compresses via the public ultra path
/// AND decodes losslessly.
#[test]
fn m_ultra_degenerate_tiny_identical() {
    let d = gen_fastq(50, 40, true); // tiny, variable-length
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fastq");
    fs::write(&input, &d).unwrap();
    let arc = dir.path().join("ud.qz");
    let mut cfg = CompressConfig {
        input: vec![input],
        output: arc.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        ..CompressConfig::default()
    };
    cfg.ultra = Some(1);
    crate::compression::compress(&cfg).unwrap();

    // The ultra archive must decode losslessly.
    let out_fq = dir.path().join("ud.fastq");
    let dcfg = crate::cli::DecompressConfig {
        input: arc,
        output: vec![out_fq.clone()],
        working_dir: dir.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 0,
        force: true,
    };
    crate::compression::decompress(&dcfg).unwrap();
    assert_eq!(
        fs::read(&out_fq).unwrap(),
        d,
        "tiny ultra archive must decode losslessly"
    );
}

// ===========================================================================
// Reference byte-identity goldens (Increment 3 gate).
//
// These pin `compress_reference`'s archive bytes on the current (unmodified)
// master code, so the upcoming reference-compress convergence onto shared
// concurrency machinery is gated on byte-identity. Mirrors the single-end `m_*`
// and paired `m_paired_*` goldens above. Deterministic — index arithmetic only,
// no `rand` — so the goldens are stable across runs. The generators below produce
// reads that strobealign actually maps (sliced from the reference, R2 reverse-
// complemented), with optional unmapped (literal-fallback) pairs and edits.
// ===========================================================================

/// Deterministic LCG base at `(contig, pos)`. Mirrors the proven `make_seq`
/// generator the reference integration tests use (low-repeat ACGT that
/// strobealign seeds reliably), keyed so each contig is a distinct sequence.
fn ref_base(contig: usize, pos: usize) -> u8 {
    let mut x = (contig as u64)
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .wrapping_add(pos as u64)
        .wrapping_add(0x1234_5678_9ABC_DEF0);
    // One LCG step decorrelates adjacent positions (a single multiply alone
    // leaves low-bit structure that maps poorly).
    x = x
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    b"ACGT"[((x >> 33) & 3) as usize]
}

/// Reverse-complement an ACGT slice (non-ACGT passes through).
fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            o => o,
        })
        .collect()
}

/// Write a FASTA of `n_contigs` contigs × `len` bp (bases from `ref_base`).
/// Returns its path. The whole reference is also returned via `read_reference`.
fn gen_reference(dir: &std::path::Path, n_contigs: usize, len: usize) -> PathBuf {
    let mut s = String::new();
    for c in 0..n_contigs {
        s.push_str(&format!(">contig{c}\n"));
        let line: Vec<u8> = (0..len).map(|p| ref_base(c, p)).collect();
        s.push_str(std::str::from_utf8(&line).unwrap());
        s.push('\n');
    }
    let p = dir.join("ref.fa");
    fs::write(&p, &s).unwrap();
    p
}

/// Re-read a `gen_reference` FASTA back into per-contig byte vectors (so reads are
/// sliced from EXACTLY the stored bytes).
fn read_reference(reference: &std::path::Path) -> Vec<Vec<u8>> {
    let txt = fs::read_to_string(reference).unwrap();
    let mut contigs: Vec<Vec<u8>> = Vec::new();
    for line in txt.lines() {
        if line.starts_with('>') {
            contigs.push(Vec::new());
        } else if let Some(last) = contigs.last_mut() {
            last.extend_from_slice(line.as_bytes());
        }
    }
    contigs
}

/// Generate a paired FASTQ pair against `reference`. For pair `i`: pick a contig +
/// start by `i`-arithmetic, slice `read_len` bp for R1 (forward); slice a downstream
/// window for R2 and store it reverse-complemented (so the placer's RC path fires).
/// `unmapped_every>0` makes every k-th pair fixed non-mapping literals (NOT sampled
/// from the reference → strobealign won't map → FallbackPool). `edit_every>0` injects
/// a substitution every k bases of the mapped reads (→ EditCount/EditPos/EditBase).
/// A fixed quality string is used. Returns `(r1.fastq, r2.fastq)`.
fn gen_ref_reads(
    dir: &std::path::Path,
    reference: &std::path::Path,
    n_pairs: usize,
    read_len: usize,
    unmapped_every: usize,
    edit_every: usize,
) -> (PathBuf, PathBuf) {
    let contigs = read_reference(reference);
    let n_contigs = contigs.len();
    let q: String = "I".repeat(read_len);
    let mut s1 = String::new();
    let mut s2 = String::new();
    // R2 sits `insert` bp downstream of R1; both must fit inside the contig.
    let insert = read_len / 2;
    for i in 0..n_pairs {
        let unmapped = unmapped_every > 0 && i % unmapped_every == 0;
        let (r1bytes, r2bytes): (Vec<u8>, Vec<u8>) = if unmapped {
            // Deterministic non-reference literals: a different keyspace
            // (huge contig index) than any real contig, so strobealign can't
            // seed these against the reference → literal fallback.
            let r1: Vec<u8> = (0..read_len)
                .map(|p| ref_base(1_000_000 + i, p))
                .collect();
            let r2: Vec<u8> = (0..read_len)
                .map(|p| ref_base(2_000_000 + i, p))
                .collect();
            (r1, r2)
        } else {
            let c = i % n_contigs;
            let contig = &contigs[c];
            let span = read_len + insert; // R1 + downstream offset + R2 footprint
            // Invariant for any future case: the contig must hold a full R1+insert+R2
            // window. Turns a cryptic subtraction underflow into an actionable message.
            assert!(
                contig.len() >= span,
                "contig {c} too short ({} bp) for read_len {read_len} + insert {insert}",
                contig.len()
            );
            let max_start = contig.len() - span;
            // Spread starts deterministically across the mappable range.
            let st1 = (i.wrapping_mul(37)) % (max_start + 1);
            let mut r1 = contig[st1..st1 + read_len].to_vec();
            let st2 = st1 + insert;
            let r2_fwd = contig[st2..st2 + read_len].to_vec();
            let mut r2 = revcomp(&r2_fwd);
            if edit_every > 0 {
                // Inject a substitution every `edit_every` bases of each mate
                // (deterministic positions; flip to a guaranteed-different base).
                let mut p = edit_every.min(read_len.saturating_sub(1));
                while p < read_len {
                    r1[p] = flip_base(r1[p]);
                    p += edit_every;
                }
                let mut p = edit_every.min(read_len.saturating_sub(1));
                while p < read_len {
                    r2[p] = flip_base(r2[p]);
                    p += edit_every;
                }
            }
            (r1, r2)
        };
        s1.push_str(&format!(
            "@read_{i}/1\n{}\n+\n{q}\n",
            std::str::from_utf8(&r1bytes).unwrap()
        ));
        s2.push_str(&format!(
            "@read_{i}/2\n{}\n+\n{q}\n",
            std::str::from_utf8(&r2bytes).unwrap()
        ));
    }
    let r1p = dir.join("r1.fastq");
    let r2p = dir.join("r2.fastq");
    fs::write(&r1p, &s1).unwrap();
    fs::write(&r2p, &s2).unwrap();
    (r1p, r2p)
}

/// Flip an ACGT base to a guaranteed-different ACGT base (deterministic).
fn flip_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'A',
        b'G' => b'T',
        _ => b'G',
    }
}

/// Reference analog of `compress_archive`: drives the public `compress()` with the
/// reference block set (two inputs R1/R2 + a `ReferenceOptions`), returning the
/// archive bytes. `threads:1`, `reference_window:2` for determinism (output is
/// byte-identical across both anyway, but pin them so the golden is reproducible).
fn compress_archive_reference(
    reference: &std::path::Path,
    r1: &std::path::Path,
    r2: &std::path::Path,
    chunk_records: usize,
) -> Vec<u8> {
    let dir = TempDir::new().unwrap();
    let out = dir.path().join("out.qz");
    let mut cfg = CompressConfig {
        input: vec![r1.to_path_buf(), r2.to_path_buf()],
        output: out.clone(),
        working_dir: dir.path().to_path_buf(),
        threads: 1,
        force: true,
        reference: Some(ReferenceOptions {
            reference: reference.to_path_buf(),
            reference_index: None,
            reference_fast: false,
            reference_window: 2,
        }),
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = chunk_records;
    crate::compression::compress(&cfg).unwrap();
    fs::read(&out).unwrap()
}

/// Pin BOTH the length and the hash, like `assert_golden`.
///
/// Hash alone is what these five goldens used to pin, and it cost real verification:
/// when the footer gained two bytes, the other 18 goldens each reported a length
/// delta of exactly +2 — the invariant that makes a bulk regeneration checkable —
/// while these five could only say "the hash moved", which is equally consistent with
/// a genuine reference-mode regression. A hash proves inequality; only the length
/// says HOW it changed.
fn assert_golden_reference(name: &str, bytes: &[u8], want: (usize, u64)) {
    let got = archive_fingerprint(bytes);
    assert_eq!(
        got, want,
        "reference golden '{name}' drift — got (len {}, 0x{:016x}), want (len {}, 0x{:016x}); \
         regenerate intentionally if a deliberate format change landed",
        got.0, got.1, want.0, want.1
    );
}

#[test]
fn m_ref_default_single_chunk() {
    // ~3000 pairs, 100bp, 2 contigs × 20_000bp, one chunk (chunk_records ≥ n).
    // No unmapped, no edits → all reads map, no FallbackPool, no edits.
    let dir = TempDir::new().unwrap();
    let reference = gen_reference(dir.path(), 2, 20_000);
    let (r1, r2) = gen_ref_reads(dir.path(), &reference, 3_000, 100, 0, 0);
    let bytes = compress_archive_reference(&reference, &r1, &r2, 1_000_000);
    assert_golden_reference("m_ref_default_single_chunk", &bytes, (9515, 0x35674a55e0463770));
}

#[test]
fn m_ref_default_multichunk() {
    // Same shape but chunk_records=1_000 (≈3 chunks).
    let dir = TempDir::new().unwrap();
    let reference = gen_reference(dir.path(), 2, 20_000);
    let (r1, r2) = gen_ref_reads(dir.path(), &reference, 3_000, 100, 0, 0);
    let bytes = compress_archive_reference(&reference, &r1, &r2, 1_000);
    assert_golden_reference("m_ref_default_multichunk", &bytes, (16865, 0x6982124b2d094a57));
}

#[test]
fn m_ref_with_unmapped_fallback_pool() {
    // unmapped_every=7 ⇒ FallbackPool present (F>0), multi-chunk.
    let dir = TempDir::new().unwrap();
    let reference = gen_reference(dir.path(), 2, 20_000);
    let (r1, r2) = gen_ref_reads(dir.path(), &reference, 3_000, 100, 7, 0);
    let bytes = compress_archive_reference(&reference, &r1, &r2, 1_000);
    assert_golden_reference("m_ref_with_unmapped_fallback_pool", &bytes, (18861, 0x01714cfb716dbb01));
}

#[test]
fn m_ref_all_mapped_no_fallback() {
    // unmapped_every=0 + a longer reference (40k vs 20k) so mappability is high enough that
    // EVERY read seeds and maps → FallbackPool absent (F==0). Shrinking it can re-introduce
    // fallbacks and silently flip this branch.
    let dir = TempDir::new().unwrap();
    let reference = gen_reference(dir.path(), 2, 40_000);
    let (r1, r2) = gen_ref_reads(dir.path(), &reference, 3_000, 100, 0, 0);
    let bytes = compress_archive_reference(&reference, &r1, &r2, 1_000);
    assert_golden_reference("m_ref_all_mapped_no_fallback", &bytes, (17258, 0xd0ff4134e0854b26));
}

#[test]
fn m_ref_with_edits() {
    // edit_every=25 (substitutions) ⇒ non-empty EditPos. Keep edits-per-read below the
    // placer's exact-anchor k so edited reads still MAP (→ EditPos), not fall to FallbackPool.
    let dir = TempDir::new().unwrap();
    let reference = gen_reference(dir.path(), 2, 20_000);
    let (r1, r2) = gen_ref_reads(dir.path(), &reference, 3_000, 100, 0, 25);
    let bytes = compress_archive_reference(&reference, &r1, &r2, 1_000);
    assert_golden_reference("m_ref_with_edits", &bytes, (33797, 0xcf7e0edc3619dd4e));
}

// ===========================================================================
// Ultra: the archive must not depend on how many blocks are compressed at once
// ===========================================================================

/// Seeded pseudo-random reads. Unlike `gen_fastq`, every read differs, so the BWT
/// blocks are not degenerate. xorshift64 with a fixed seed: no dependency, same bytes
/// on every run.
fn gen_random_reads(reads: usize, len: usize, fasta: bool) -> Vec<u8> {
    gen_random_reads_with(reads, |_| len, fasta)
}

/// `gen_random_reads` with a length per read (`len_of(read index)`), for inputs whose
/// chunks differ in size.
fn gen_random_reads_with(reads: usize, len_of: impl Fn(usize) -> usize, fasta: bool) -> Vec<u8> {
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut data = Vec::new();
    for i in 0..reads {
        let len = len_of(i);
        data.push(if fasta { b'>' } else { b'@' });
        data.extend_from_slice(format!("r{i}\n").as_bytes());
        let mut bits = 0u64;
        for j in 0..len {
            if j % 32 == 0 {
                bits = next();
            }
            data.push(b"ACGT"[(bits & 3) as usize]);
            bits >>= 2;
        }
        data.push(b'\n');
        if !fasta {
            data.extend_from_slice(b"+\n");
            for j in 0..len {
                if j % 12 == 0 {
                    bits = next();
                }
                data.push(b'#' + (bits & 31) as u8);
                bits >>= 5;
            }
            data.push(b'\n');
        }
    }
    data
}

/// Compress the same input through the engine with ultra level-1 parameters, once with
/// one block at a time and once with three, and require: the two archive files are
/// byte-identical, and the archive decompresses to the input.
///
/// The mode is built here, not through `--ultra`, so the test can choose a small
/// `chunk_records` (the real levels need millions of reads per chunk) and choose
/// `max_blocks` whatever the thread count of the machine running the test (no memory limit).
fn assert_ultra_same_archive_at_one_and_three(reads: usize, len: usize, chunk_records: usize, fasta: bool) {
    assert_ultra_same_archive_for(gen_random_reads(reads, len, fasta), chunk_records, fasta);
}

/// The comparison itself, for input the caller built.
fn assert_ultra_same_archive_for(data: Vec<u8>, chunk_records: usize, fasta: bool) {
    use super::compress_impl::{ChunkedMode, compress_chunked};

    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.txt");
    fs::write(&input, &data).unwrap();

    let mut archives: Vec<Vec<u8>> = Vec::new();
    for blocks in [1usize, 3] {
        let out = dir.path().join(format!("blocks{blocks}.qz"));
        let mut cfg = CompressConfig {
            input: vec![input.clone()],
            output: out.clone(),
            working_dir: dir.path().to_path_buf(),
            threads: 1,
            ..CompressConfig::default()
        };
        cfg.ultra = Some(1);
        cfg.fasta = fasta;
        let mode = ChunkedMode::Ultra {
            bsc_block_mb: 188,
            chunk_records,
            quality_sub_block: 250_000,
            max_blocks: blocks,
            memory_limit: u64::MAX,
        };
        compress_chunked(&cfg, mode).unwrap();
        archives.push(fs::read(&out).unwrap());
    }
    assert!(
        archives[0] == archives[1],
        "ultra archive differs between 1 and 3 blocks at once ({} vs {} bytes)",
        archives[0].len(),
        archives[1].len()
    );

    let restored = dir.path().join("out.txt");
    let dcfg = crate::cli::DecompressConfig {
        input: dir.path().join("blocks3.qz"),
        output: vec![restored.clone()],
        working_dir: dir.path().to_path_buf(),
        num_threads: 1,
        gzipped: false,
        gzip_level: 0,
        force: true,
    };
    crate::compression::decompress(&dcfg).unwrap();
    assert!(fs::read(&restored).unwrap() == data, "ultra archive must decode to the input");
}

/// Three chunks, each one 18,000,000-byte sequence block: over `MIN_MT_BLOCK_BYTES`
/// under a 188 MiB target, so each takes libbsc's multithreaded coder, and with three
/// workers three of those calls can be in flight at once. FASTA (no quality stream)
/// keeps this to about 5 s in a debug build.
#[test]
fn ultra_big_blocks_same_archive_at_one_and_three_at_once() {
    const READS_PER_CHUNK: usize = 60_000;
    const READ_LEN: usize = 300;
    // The premise of this test, checked when it is compiled: if the floor is ever raised
    // past the block, the build says so instead of the test silently exercising the
    // single-thread coder.
    const { assert!(READS_PER_CHUNK * READ_LEN >= crate::compression::bsc::MIN_MT_BLOCK_BYTES) };
    assert_ultra_same_archive_at_one_and_three(3 * READS_PER_CHUNK, READ_LEN, READS_PER_CHUNK, true);
}

/// Four chunks of 110,000 short reads: fqzcomp quality (chunk 0 has >= 100K reads),
/// columnar headers and small sequence blocks, so three workers interleave every kind
/// of job the engine has. About 6 s in a debug build.
#[test]
fn ultra_mixed_jobs_same_archive_at_one_and_three_workers() {
    assert_ultra_same_archive_at_one_and_three(440_000, 20, 110_000, false);
}

/// A slow first chunk and three fast ones: chunk 0 is one sequence block of about 24 MB
/// (over `MIN_MT_BLOCK_BYTES`, so the multithreaded coder), chunks 1 to 3 are 1.2 MB each.
/// With three workers the later chunks are complete while chunk 0 is still being coded,
/// so the ordered writer has to hold them back. This is the case that goes red when chunks
/// are written in arrival order. The two tests above complete their chunks in order almost
/// every time: under that break they stayed green in 9 of 10 runs.
/// Read lengths alternate inside chunk 0 so that no constant read length is taken from it.
#[test]
fn ultra_slow_first_chunk_same_archive_at_one_and_three_workers() {
    const READS_PER_CHUNK: usize = 60_000;
    const { assert!(READS_PER_CHUNK * 400 >= crate::compression::bsc::MIN_MT_BLOCK_BYTES) };
    let len_of = |i: usize| if i < READS_PER_CHUNK { 400 + (i % 2) } else { 20 };
    let data = gen_random_reads_with(4 * READS_PER_CHUNK, len_of, true);
    assert_ultra_same_archive_for(data, READS_PER_CHUNK, true);
}

/// The engine fits ultra's block count to the first chunk it read: with room for exactly
/// two blocks it uses two workers, one byte less gives one, no limit gives `max_blocks`.
/// The pool size is read back through the test-only `LAST_POOL_SIZE`.
#[test]
fn ultra_engine_fits_the_block_count_to_the_first_chunk() {
    use super::compress_impl::{ChunkedMode, LAST_POOL_SIZE, compress_chunked};

    const READS_PER_CHUNK: usize = 2_000;
    const MIB: u64 = 1024 * 1024;
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.fa");
    fs::write(&input, gen_random_reads(3 * READS_PER_CHUNK, 100, true)).unwrap();

    // The first chunk's bytes, counted the way the engine counts them.
    let first_chunk_bytes = {
        let mut reader = crate::io::FastqReader::from_path_or_stdin(&input, true).unwrap();
        let (records, _b, _o) = super::read_chunk_records(&mut reader, READS_PER_CHUNK).unwrap();
        assert_eq!(records.len(), READS_PER_CHUNK);
        super::ultra::payload_bytes(&records)
    };
    assert!(first_chunk_bytes > 200_000, "first chunk is {first_chunk_bytes} bytes");
    // first chunk + 2 blocks x 188 MiB x 7 + 2 GiB: the model's peak for two blocks.
    let two_blocks = first_chunk_bytes + 2 * 188 * MIB * 7 + 2 * 1024 * MIB;

    // A QZ_COMPRESS_WORKERS in the environment lowers every count; allow for it.
    let env_cap = std::env::var("QZ_COMPRESS_WORKERS").ok().and_then(|v| v.parse::<usize>().ok()).filter(|&n| n >= 1);

    for (limit, want) in [(u64::MAX, 3usize), (two_blocks, 2), (two_blocks - 1, 1), (0, 1)] {
        let out = dir.path().join("out.qz");
        let mut cfg = CompressConfig {
            input: vec![input.clone()],
            output: out.clone(),
            working_dir: dir.path().to_path_buf(),
            threads: 1,
            ..CompressConfig::default()
        };
        cfg.ultra = Some(1);
        cfg.fasta = true;
        let mode = ChunkedMode::Ultra {
            bsc_block_mb: 188,
            chunk_records: READS_PER_CHUNK,
            quality_sub_block: 250_000,
            max_blocks: 3,
            memory_limit: limit,
        };
        LAST_POOL_SIZE.with(|cell| cell.set(0));
        compress_chunked(&cfg, mode).unwrap();
        fs::remove_file(&out).unwrap();
        let want = env_cap.map_or(want, |cap| want.min(cap));
        assert_eq!(LAST_POOL_SIZE.with(|cell| cell.get()), want, "memory limit {limit}");
    }
}
