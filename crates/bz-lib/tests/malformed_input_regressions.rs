//! Malformed or truncated BAMs that `bz compress` accepted with exit 0.
//!
//! These are not crafted attacks. A cut-short download and a header carrying one stray
//! byte are ordinary accidents, and in both cases bz produced an archive that looked
//! complete. The chain matters: a single non-UTF-8 byte anywhere in the header made the
//! whole header unreadable, which downgraded the coordinate-sort check to a warning,
//! which let an unsorted BAM through — and out-of-order positions are what reach the
//! unbounded consensus allocation.

use bz_lib::{AdvancedOptions, CompressConfig};
use std::io::Write;
use tempfile::TempDir;

/// Write a BAM whose header text is supplied verbatim, so a test can plant a stray byte
/// or an explicit sort order. `positions` are the record POS values, in file order.
fn write_bam_with_header(path: &std::path::Path, header: &[u8], positions: &[i32]) {
    let mut w = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());
    w.write_all(b"BAM\x01").unwrap();
    w.write_all(&(header.len() as i32).to_le_bytes()).unwrap();
    w.write_all(header).unwrap();
    w.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    w.write_all(&(ref_name.len() as i32).to_le_bytes()).unwrap();
    w.write_all(ref_name).unwrap();
    w.write_all(&248956422i32.to_le_bytes()).unwrap();
    for (i, &pos) in positions.iter().enumerate() {
        let name = format!("r{i:06}\0");
        let l_seq = 10usize;
        let seq_bytes = vec![0x11u8; l_seq.div_ceil(2)];
        let qual = vec![30u8; l_seq];
        let block_size: i32 = 32 + name.len() as i32 + 4 + seq_bytes.len() as i32 + l_seq as i32;
        w.write_all(&block_size.to_le_bytes()).unwrap();
        w.write_all(&0i32.to_le_bytes()).unwrap();
        w.write_all(&pos.to_le_bytes()).unwrap();
        w.write_all(&[name.len() as u8]).unwrap();
        w.write_all(&[60u8]).unwrap();
        w.write_all(&0u16.to_le_bytes()).unwrap();
        w.write_all(&1u16.to_le_bytes()).unwrap(); // n_cigar_op
        w.write_all(&0u16.to_le_bytes()).unwrap(); // flag
        w.write_all(&(l_seq as i32).to_le_bytes()).unwrap();
        w.write_all(&(-1i32).to_le_bytes()).unwrap();
        w.write_all(&(-1i32).to_le_bytes()).unwrap();
        w.write_all(&0i32.to_le_bytes()).unwrap();
        w.write_all(name.as_bytes()).unwrap();
        w.write_all(&((l_seq as u32) << 4).to_le_bytes()).unwrap(); // 10M
        w.write_all(&seq_bytes).unwrap();
        w.write_all(&qual).unwrap();
    }
    w.finish().unwrap();
}

fn try_compress(dir: &std::path::Path, input: &std::path::Path) -> anyhow::Result<()> {
    bz_lib::compress(&CompressConfig {
        input: input.to_path_buf(),
        output: dir.join("out.bz"),
        working_dir: dir.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
}

/// MEDIUM #9. `parse_sort_order` did `from_utf8(header).unwrap_or("")`, so ONE invalid
/// byte anywhere in the header turned the whole thing into an empty string — no `@HD`
/// line found, sort order "unknown", and the hard `SO:queryname` rejection downgraded to
/// a warning. The declared sort order must still be seen.
#[test]
fn a_stray_byte_in_the_header_does_not_hide_the_declared_sort_order() {
    let td = TempDir::new().unwrap();
    let d = td.path();
    let mut header = b"@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:248956422\n".to_vec();
    header.extend_from_slice(b"@CO\tnote: \xFF\xFE not utf-8\n"); // a stray byte in a comment
    let input = d.join("stray.bam");
    write_bam_with_header(&input, &header, &[100, 200, 300]);

    let err = try_compress(d, &input)
        .expect_err("a BAM declaring SO:queryname must be refused, stray byte or not");
    let msg = format!("{err:#}");
    assert!(
        msg.contains("coordinate-sorted") || msg.contains("queryname"),
        "the refusal must name the sort order, got: {msg}"
    );
}

/// Control: the same stray byte with a COORDINATE sort order must still compress. Without
/// this, "reject everything with a stray byte" would pass the test above.
#[test]
fn a_stray_byte_in_the_header_does_not_break_a_valid_sorted_bam() {
    let td = TempDir::new().unwrap();
    let d = td.path();
    let mut header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n".to_vec();
    header.extend_from_slice(b"@CO\tnote: \xFF\xFE not utf-8\n");
    let input = d.join("ok.bam");
    write_bam_with_header(&input, &header, &[100, 200, 300]);
    try_compress(d, &input).expect("a coordinate-sorted BAM must compress despite a stray byte");
}

/// MEDIUM #10. A BAM truncated at a BGZF block boundary — an interrupted download or a
/// cut-short copy — has no EOF marker. bz compressed it as if complete and exited 0, so a
/// user could delete the original believing the archive held all of it. samtools warns.
#[test]
fn a_bam_truncated_at_a_block_boundary_is_refused() {
    let td = TempDir::new().unwrap();
    let d = td.path();
    let full = d.join("full.bam");
    let positions: Vec<i32> = (0..200).map(|i| i * 100).collect();
    write_bam_with_header(
        &full,
        b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n",
        &positions,
    );
    let bytes = std::fs::read(&full).unwrap();
    let input = d.join("trunc.bam");
    std::fs::write(&input, &bytes[..bytes.len() - 28]).unwrap(); // drop the BGZF EOF block

    assert!(
        try_compress(d, &input).is_err(),
        "a BAM with no BGZF EOF marker is truncated and must not compress as complete"
    );
    // And the intact file must still compress, so the check is about truncation only.
    try_compress(d, &full).expect("the intact BAM must still compress");
}

/// MEDIUM #8. A record positioned far BEFORE its consensus segment triggers a prepend of
/// one `BaseCounts` per skipped position (32 bytes each). Reachable only on unsorted
/// input, which #9 above used to let through. It must fail fast rather than trying to
/// allocate gigabytes.
#[test]
fn a_wildly_out_of_order_position_is_refused_rather_than_allocated_for() {
    let td = TempDir::new().unwrap();
    let d = td.path();
    // Declares coordinate order but is not: a late record jumps back ~200 Mbp.
    let input = d.join("liar.bam");
    let mut positions: Vec<i32> = (0..50).map(|i| 200_000_000 + i * 100).collect();
    positions.push(1_000);
    write_bam_with_header(
        &input,
        b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n",
        &positions,
    );
    assert!(
        try_compress(d, &input).is_err(),
        "a backwards jump of ~200 Mbp must be refused, not turned into a multi-GB allocation"
    );
}

/// MEDIUM #12. `AdvancedOptions::validate` only checked `> 0`, so values that produce
/// WRONG output reached the encoder unchallenged.
///
/// The one that actually corrupts is `FlattenScheme`: a Phred above the SAM maximum of 93
/// becomes a byte outside printable ASCII in the output QUAL, and every checksum in the
/// archive still passes — the archive faithfully stores what it was told to store.
///
/// Note what is deliberately NOT rejected: a small `chunk_size`. The field doc's 500K is
/// the tuned range, and a smaller chunk is inefficient, never incorrect. Enforcing it as a
/// hard minimum broke a legitimate multi-chunk test, which was the signal that the check
/// was about tidiness rather than correctness.
#[test]
fn config_values_that_would_corrupt_output_are_rejected() {
    use bz_lib::cli::{FlattenScheme, QualityReduction};

    let with_scheme = |scheme| AdvancedOptions {
        quality_reduction: Some(QualityReduction {
            min_alt_count: 2,
            min_alt_frac: 0.05,
            window: 20,
            scheme,
        }),
        ..AdvancedOptions::default()
    };

    // 94 > 93: ASCII 94 + 33 = 127, past the printable range SAM QUAL allows.
    assert!(
        with_scheme(FlattenScheme::Single(94)).validate().is_err(),
        "a flatten Phred above the SAM maximum must be rejected"
    );
    assert!(
        with_scheme(FlattenScheme::TwoBin { thresh: 20, low: 2, high: 200 })
            .validate()
            .is_err(),
        "an out-of-range TwoBin high must be rejected"
    );
    // Legal schemes must still pass, or the check is just a blanket refusal.
    with_scheme(FlattenScheme::Single(93)).validate().expect("Phred 93 is legal");
    with_scheme(FlattenScheme::Coarse8).validate().expect("Coarse8 is always legal");

    // A nonsense fraction and a negative window are configuration errors, not defaults.
    let bad_frac = AdvancedOptions {
        quality_reduction: Some(QualityReduction {
            min_alt_count: 2,
            min_alt_frac: 5.0,
            window: 20,
            scheme: FlattenScheme::Coarse8,
        }),
        ..AdvancedOptions::default()
    };
    assert!(bad_frac.validate().is_err(), "min_alt_frac must be a fraction");

    // Structural bounds that ARE about correctness.
    let zero = AdvancedOptions { chunk_size: 0, ..AdvancedOptions::default() };
    assert!(zero.validate().is_err(), "chunk_size 0 must be rejected");
    let huge = AdvancedOptions { fqz_block_size: 50_000_000, ..AdvancedOptions::default() };
    assert!(huge.validate().is_err(), "an absurd fqz_block_size must be rejected");
    let bad_level = AdvancedOptions { level: 9, ..AdvancedOptions::default() };
    assert!(bad_level.validate().is_err(), "an unknown level silently picks a preset");

    // Defaults, every documented level, and a small test-sized chunk stay valid.
    AdvancedOptions::default().validate().expect("defaults must validate");
    for level in 0..=3u8 {
        let o = AdvancedOptions { level, ..AdvancedOptions::default() };
        o.validate().unwrap_or_else(|e| panic!("level {level} must validate: {e}"));
    }
    let small = AdvancedOptions { chunk_size: 10, ..AdvancedOptions::default() };
    small.validate().expect("a small chunk_size is inefficient, not invalid");
}
