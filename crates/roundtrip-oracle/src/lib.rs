//! The shared roundtrip oracle for qz (FASTQ) and bz (BAM).
//!
//! Before this crate the two compressors held themselves to different standards:
//! the qz integration tests compared decoded FASTQ through `str::lines()`, which
//! cannot see `\n` vs `\r\n` or a missing final newline, while the bz tests
//! compared raw bytes — and the weaker of the two was the one named
//! `roundtrip_exact`. Worse, the fidelity a mode is actually entitled to
//! (byte-exact? order-dropping? lossy on quality?) was implied by whichever helper
//! a test file happened to use.
//!
//! This crate fixes both: one comparison engine, and a [`Fidelity`] that every
//! call site must name out loud.
//!
//! ```
//! use roundtrip_oracle::{Fidelity, assert_roundtrip};
//!
//! let input = b"@r1\nACGT\n+\nIIII\n";
//! let decoded = b"@r1\nACGT\n+\nIIII\n";
//! assert_roundtrip("qz single-end, lossless", Fidelity::ByteExact, input, decoded);
//! ```
//!
//! Forcing [`Fidelity::ByteExact`] onto a mode that is not byte-exact is a bug in
//! the call site, not a stricter test: pick the level the mode actually promises.

mod diff;
mod fastq;

pub use fastq::parse_fastq;

/// How faithful a decoded stream must be to the stream that was compressed.
///
/// The variants are not ordered by strength — they describe *different* promises,
/// and the right one is a property of the compression mode:
///
/// | qz/bz mode | variant |
/// |---|---|
/// | qz single-end / paired / reference, lossless quality; bz lossless | [`Fidelity::ByteExact`] |
/// | qz `--cluster` (archive types 3 and 5) — drops record order by design | [`Fidelity::RecordMultiset`] |
/// | qz `QualityMode` != `Lossless`; bz `--reduce-quality` | [`Fidelity::LossyQuality`] |
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fidelity {
    /// Every byte must match, terminators and all. No parsing happens.
    ByteExact,
    /// Records may come back in any order, but the multiset of records — each one
    /// byte-exact, quality included — must be identical.
    RecordMultiset,
    /// Record order and count are preserved and everything except the quality
    /// field must be byte-exact; quality content may change but its LENGTH may
    /// not (a quality string that no longer matches its sequence is corruption,
    /// not lossy compression).
    LossyQuality,
}

/// One record, split into the part that must always match and the quality field.
///
/// Both compressors reduce to this shape: for FASTQ [`parse_fastq`] builds it, and
/// the bz test file — which already depends on `noodles` — builds it from BAM so
/// this crate can stay free of third-party dependencies.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Record {
    /// Everything that must be byte-exact at every fidelity level, serialized by
    /// whoever built the record (for FASTQ: the header, sequence and separator
    /// lines with their terminators).
    pub invariant: Vec<u8>,
    /// The quality field — the only thing [`Fidelity::LossyQuality`] lets differ,
    /// and then only in content, never in length.
    pub quality: Vec<u8>,
    /// The terminator after the quality line, held apart from `invariant`.
    ///
    /// Only the FILE's last record can have a short or absent one, so this is really a
    /// property of the FILE that happens to live on a record. Folding it into
    /// `invariant` makes "am I last?" part of a record's identity, which is wrong under
    /// [`Fidelity::RecordMultiset`]: order is dropped there by design, so a correct
    /// order-changing codec would fail merely for putting a different read last.
    /// Compared per-record where order IS preserved, and file-wide where it is not.
    pub quality_terminator: Vec<u8>,
}

/// Assert that `actual` is a faithful roundtrip of `expected` at `fidelity`.
///
/// `context` names the mode under test and is printed first in any failure, e.g.
/// `"qz cluster single-end"`.
///
/// At [`Fidelity::ByteExact`] the two streams are compared as raw bytes and are
/// never parsed, so this is the entry point for BAM as well as FASTQ. At the
/// record-level fidelities the streams are parsed as FASTQ; a caller holding
/// already-parsed records (bz) uses [`assert_records_roundtrip`] instead.
///
/// # Panics
/// On any mismatch, or if a record-level fidelity is asked for a stream that is
/// not well-formed FASTQ.
#[track_caller]
pub fn assert_roundtrip(context: &str, fidelity: Fidelity, expected: &[u8], actual: &[u8]) {
    match fidelity {
        Fidelity::ByteExact => diff::assert_bytes_eq(context, "decoded stream", expected, actual),
        Fidelity::RecordMultiset | Fidelity::LossyQuality => {
            let expected_records = parse_side(context, "input", expected);
            let actual_records = parse_side(context, "decoded output", actual);
            assert_records_roundtrip(context, fidelity, &expected_records, &actual_records);
        }
    }
}

/// Assert that `actual` is a faithful roundtrip of `expected` at `fidelity`, for
/// callers that have already parsed both sides into [`Record`]s.
///
/// # Panics
/// On any mismatch.
#[track_caller]
pub fn assert_records_roundtrip(
    context: &str,
    fidelity: Fidelity,
    expected: &[Record],
    actual: &[Record],
) {
    assert_eq!(
        expected.len(),
        actual.len(),
        "{context}: record count changed across the roundtrip (expected {}, actual {})",
        expected.len(),
        actual.len()
    );

    match fidelity {
        Fidelity::ByteExact => compare_in_order(context, "record", expected, actual, false),
        Fidelity::RecordMultiset => {
            // Order is dropped by design, so compare the sorted multisets. Sorting on the
            // WHOLE record — terminator included — is a total order, so a dropped or
            // duplicated record still shows up as a difference.
            //
            // Only the FILE'S FINAL terminator is file-level state: a reordering codec puts
            // a different read last, and whichever record lands there wears the file's
            // ending. So normalise just that one record to the file's ending and compare the
            // bytes it actually had separately.
            //
            // Detaching EVERY record's terminator instead was too broad, and shipped: it let
            // a formatter swap internal LF/CRLF endings between records with no reordering
            // and no EOF change, and still pass. `parse_fastq` now also refuses a mixed-
            // ending file outright, which is what really closes that hole; keeping the
            // terminator in the sort key means this comparison does not depend on it.
            let (expected_norm, expected_final) = normalise_file_final_terminator(expected);
            let (actual_norm, actual_final) = normalise_file_final_terminator(actual);
            diff::assert_bytes_eq(
                context,
                "the file's final line terminator",
                &expected_final,
                &actual_final,
            );

            let mut expected_sorted = expected_norm;
            let mut actual_sorted = actual_norm;
            let key = |r: &Record| {
                (r.invariant.clone(), r.quality.clone(), r.quality_terminator.clone())
            };
            expected_sorted.sort_unstable_by_key(key);
            actual_sorted.sort_unstable_by_key(key);
            compare_in_order(
                context,
                "sorted record",
                &expected_sorted,
                &actual_sorted,
                false,
            );
        }
        Fidelity::LossyQuality => compare_in_order(context, "record", expected, actual, true),
    }
}

/// The file's line ending, read off a record's own header line.
///
/// Every record's `invariant` holds three fully terminated lines and `parse_fastq` holds a
/// file to ONE ending, so any record answers for the whole file.
fn line_ending_of(record: &Record) -> &'static [u8] {
    match record.invariant.iter().position(|&b| b == b'\n') {
        Some(i) if i > 0 && record.invariant[i - 1] == b'\r' => b"\r\n",
        _ => b"\n",
    }
}

/// Lift the file's final terminator off the LAST record, leaving that record wearing the
/// file's ordinary line ending like every other.
///
/// This is what makes an order-dropping comparison possible without making "am I last?"
/// part of a record's identity: after normalisation the same multiset of records comes out
/// whichever read the codec chose to put last, and the file-level fact is compared on its
/// own.
fn normalise_file_final_terminator(records: &[Record]) -> (Vec<Record>, Vec<u8>) {
    let mut out = records.to_vec();
    let Some(last) = out.last_mut() else {
        return (out, Vec::new());
    };
    let ending = line_ending_of(last).to_vec();
    let file_final = std::mem::replace(&mut last.quality_terminator, ending);
    (out, file_final)
}

/// Compare two equal-length record slices position by position.
///
/// `quality_may_differ` switches the quality field from a byte comparison to a
/// length comparison — the whole of what [`Fidelity::LossyQuality`] permits.
#[track_caller]
fn compare_in_order(
    context: &str,
    what: &str,
    expected: &[Record],
    actual: &[Record],
    quality_may_differ: bool,
) {
    for (index, (e, a)) in expected.iter().zip(actual.iter()).enumerate() {
        diff::assert_bytes_eq(
            context,
            &format!("{what} {index}: header/sequence/separator"),
            &e.invariant,
            &a.invariant,
        );
        // Order is preserved on this path, so the terminator is checked per record.
        diff::assert_bytes_eq(
            context,
            &format!("{what} {index}: quality-line terminator"),
            &e.quality_terminator,
            &a.quality_terminator,
        );
        if quality_may_differ {
            assert_eq!(
                e.quality.len(),
                a.quality.len(),
                "{context}: {what} {index}: lossy quality may change the symbols but not the \
                 length (expected {} symbols, got {}); a quality string that no longer matches \
                 its sequence is corruption, not lossy compression",
                e.quality.len(),
                a.quality.len()
            );
        } else {
            diff::assert_bytes_eq(
                context,
                &format!("{what} {index}: quality"),
                &e.quality,
                &a.quality,
            );
        }
    }
}

#[track_caller]
fn parse_side(context: &str, side: &str, data: &[u8]) -> Vec<Record> {
    parse_fastq(data)
        .unwrap_or_else(|e| panic!("{context}: the {side} is not well-formed FASTQ: {e}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn record_multiset_still_catches_a_lost_final_terminator_under_reordering() {
        // The terminator was moved OFF `invariant` so a reordering codec is not failed
        // for putting a different read last. That must not make the loss invisible:
        // reorder the records AND drop the final terminator, and it still has to fail.
        let input = b"@r1\nAAAA\n+\nIIII\n@r2\nCCCC\n+\nJJJJ";
        // Reordered, and now fully terminated — the defect this whole change is about.
        let reordered_and_terminated = b"@r2\nCCCC\n+\nJJJJ\n@r1\nAAAA\n+\nIIII\n";
        let e = fastq::parse_fastq(input).unwrap();
        let a = fastq::parse_fastq(reordered_and_terminated).unwrap();
        let r = std::panic::catch_unwind(|| {
            assert_records_roundtrip("t", Fidelity::RecordMultiset, &e, &a)
        });
        assert!(r.is_err(), "a lost final terminator must still fail under reordering");
    }

    #[test]
    fn record_multiset_accepts_a_pure_reordering_that_keeps_the_terminator() {
        // The other half: reordering ALONE, with the short terminator simply moving to
        // whichever read ends up last, is correct and must pass.
        let input = b"@r1\nAAAA\n+\nIIII\n@r2\nCCCC\n+\nJJJJ";
        let reordered = b"@r2\nCCCC\n+\nJJJJ\n@r1\nAAAA\n+\nIIII";
        let e = fastq::parse_fastq(input).unwrap();
        let a = fastq::parse_fastq(reordered).unwrap();
        assert_records_roundtrip("t", Fidelity::RecordMultiset, &e, &a);
    }


    const R1: &[u8] = b"@r1\nACGT\n+\nIIII\n";
    const R2: &[u8] = b"@r2\nTTTT\n+\nHHHH\n";
    const R3: &[u8] = b"@r3\nGGGG\n+\nBBBB\n";

    fn cat(parts: &[&[u8]]) -> Vec<u8> {
        parts.concat()
    }

    #[test]
    fn byte_exact_accepts_identical_streams_and_never_parses() {
        // Not FASTQ at all — ByteExact must still work, because bz compares BAM.
        assert_roundtrip(
            "bz lossless",
            Fidelity::ByteExact,
            b"BAM\x01\0\0",
            b"BAM\x01\0\0",
        );
    }

    #[test]
    #[should_panic(expected = "differs at byte offset 2")]
    fn byte_exact_rejects_a_reordering() {
        assert_roundtrip(
            "qz single-end",
            Fidelity::ByteExact,
            &cat(&[R1, R2]),
            &cat(&[R2, R1]),
        );
    }

    /// Review 2026-09-05, finding 3. The first version of the EOF relaxation detached
    /// EVERY record's quality terminator, not just the file's final one. A formatter could
    /// then swap a `\n` and a `\r\n` between two records — no reordering, no EOF change —
    /// and the multiset of terminators, checked file-wide, still matched.
    ///
    /// `parse_fastq` now refuses a mixed-ending file outright, so this shape cannot be
    /// built from bytes any more. Constructing the records directly is the point: it pins
    /// the COMPARISON itself, independently of what the parser will accept.
    ///
    /// What makes this test red is that terminators are no longer CLEARED off every record
    /// before the comparison — only the file's final one is lifted, and `compare_in_order`
    /// then checks the rest per record. Verified by sabotage: restoring the blanket clear
    /// turns this green again. Putting the terminator in the sort key does NOT catch it
    /// (sabotaging that alone leaves this passing); the key is there so the sort is a total
    /// order over whole records, not as the guard.
    #[test]
    #[should_panic(expected = "quality-line terminator")]
    fn record_multiset_rejects_a_swapped_internal_terminator() {
        let rec = |name: &str, term: &[u8]| Record {
            invariant: format!("@{name}\nAA\n+\n").into_bytes(),
            quality: b"II".to_vec(),
            quality_terminator: term.to_vec(),
        };
        // Same records, same order, same final terminator — only the two INTERNAL endings
        // trade places.
        let expected = [rec("a", b"\n"), rec("b", b"\r\n"), rec("last", b"\n")];
        let actual = [rec("a", b"\r\n"), rec("b", b"\n"), rec("last", b"\n")];
        assert_records_roundtrip("internal endings", Fidelity::RecordMultiset, &expected, &actual);
    }

    /// The control for the case above: moving the FILE'S final terminator between records
    /// is exactly what a reordering codec does, and must still be accepted.
    #[test]
    fn record_multiset_accepts_the_final_terminator_moving_to_another_record() {
        assert_roundtrip(
            "qz cluster",
            Fidelity::RecordMultiset,
            b"@a\nAA\n+\nII\n@b\nCC\n+\nJJ",
            b"@b\nCC\n+\nJJ\n@a\nAA\n+\nII",
        );
    }

    #[test]
    fn record_multiset_accepts_a_reordering() {
        assert_roundtrip(
            "qz cluster",
            Fidelity::RecordMultiset,
            &cat(&[R1, R2, R3]),
            &cat(&[R3, R1, R2]),
        );
    }

    #[test]
    #[should_panic(expected = "record count changed across the roundtrip (expected 3, actual 2)")]
    fn record_multiset_rejects_a_dropped_record() {
        assert_roundtrip(
            "qz cluster",
            Fidelity::RecordMultiset,
            &cat(&[R1, R2, R3]),
            &cat(&[R3, R1]),
        );
    }

    #[test]
    #[should_panic(expected = "sorted record 1")]
    fn record_multiset_rejects_a_duplicated_record() {
        // Same count, but R2 became a second copy of R1: a multiset comparison
        // must catch this, which a set comparison would not.
        assert_roundtrip(
            "qz cluster",
            Fidelity::RecordMultiset,
            &cat(&[R1, R2, R3]),
            &cat(&[R1, R1, R3]),
        );
    }

    #[test]
    #[should_panic(expected = "quality")]
    fn record_multiset_still_rejects_a_changed_quality_symbol() {
        assert_roundtrip(
            "qz cluster",
            Fidelity::RecordMultiset,
            R1,
            b"@r1\nACGT\n+\nIIIJ\n",
        );
    }

    #[test]
    fn lossy_quality_accepts_a_changed_quality_string() {
        assert_roundtrip(
            "qz single-end IlluminaBin",
            Fidelity::LossyQuality,
            R1,
            b"@r1\nACGT\n+\n////\n",
        );
    }

    #[test]
    #[should_panic(expected = "record 0: header/sequence/separator")]
    fn lossy_quality_rejects_a_changed_sequence_base() {
        assert_roundtrip(
            "qz single-end IlluminaBin",
            Fidelity::LossyQuality,
            R1,
            b"@r1\nACGA\n+\n////\n",
        );
    }

    #[test]
    #[should_panic(expected = "not the length")]
    fn lossy_quality_rejects_a_truncated_quality_string() {
        // Length is checked before the FASTQ parser would see it as a structural
        // error only when the sequence changes too; here the parser rejects the
        // seq/qual mismatch first, so build the records directly.
        let expected = vec![Record {
            invariant: b"@r1\nACGT\n+\n\n".to_vec(),
            quality: b"IIII".to_vec(),
            quality_terminator: b"\\n".to_vec(),
        }];
        let actual = vec![Record {
            invariant: b"@r1\nACGT\n+\n\n".to_vec(),
            quality: b"III".to_vec(),
            quality_terminator: b"\\n".to_vec(),
        }];
        assert_records_roundtrip("qz lossy", Fidelity::LossyQuality, &expected, &actual);
    }

    #[test]
    #[should_panic(expected = "is not well-formed FASTQ")]
    fn a_record_level_fidelity_refuses_a_malformed_stream() {
        assert_roundtrip(
            "qz cluster",
            Fidelity::RecordMultiset,
            R1,
            b"@r1\nACGT\n+\n",
        );
    }
}
