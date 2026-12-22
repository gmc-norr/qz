//! Strict, std-only FASTQ parsing into [`Record`]s.
//!
//! One responsibility: split a FASTQ byte stream into records, keeping the LINE
//! TERMINATORS as part of the record. A parser that throws terminators away is
//! exactly the weakness this oracle exists to remove — `str::lines()` cannot tell
//! `\n` from `\r\n`, nor notice a missing final newline.
//!
//! The parse is strict on purpose. For the order-dropping and lossy fidelities
//! there is no byte-identical golden to fall back on, so this parser IS the safety
//! net: a stream that is not a whole number of well-formed 4-line records is a
//! failure, not something to absorb.

use crate::Record;

/// One physical line: its content, and the terminator that followed it.
struct Line<'a> {
    content: &'a [u8],
    terminator: &'a [u8],
}

impl Line<'_> {
    /// The line exactly as it appeared in the stream.
    fn raw_len(&self) -> usize {
        self.content.len() + self.terminator.len()
    }
}

/// Split `data` into lines, keeping each line's terminator (`\r\n`, `\n`, or, for a
/// final line with no trailing newline, the empty slice).
fn split_lines(data: &[u8]) -> Vec<Line<'_>> {
    let mut lines = Vec::new();
    let mut start = 0;
    while start < data.len() {
        match data[start..].iter().position(|&b| b == b'\n') {
            Some(rel) => {
                let end = start + rel;
                let content_end = if end > start && data[end - 1] == b'\r' {
                    end - 1
                } else {
                    end
                };
                lines.push(Line {
                    content: &data[start..content_end],
                    terminator: &data[content_end..=end],
                });
                start = end + 1;
            }
            None => {
                // A final line may end in a bare `\r`. On a CRLF file that is the first
                // half of the terminator — a form qz supports and the v5 footer records as
                // length 1. Left inside `content` it counts as a quality symbol, so the
                // record fails the sequence/quality length check and the oracle cannot
                // parse a file production accepts.
                let content_end = if data.len() > start && data[data.len() - 1] == b'\r' {
                    data.len() - 1
                } else {
                    data.len()
                };
                lines.push(Line {
                    content: &data[start..content_end],
                    terminator: &data[content_end..],
                });
                start = data.len();
            }
        }
    }
    lines
}

/// Parse `data` as FASTQ into records, or explain why it is not FASTQ.
///
/// Each record's `invariant` is the exact bytes of the header, sequence and
/// separator lines (terminators included) plus the terminator of the quality line;
/// `quality` is the quality line's content. Concatenating `invariant` and
/// `quality` back in the right order reproduces the record byte for byte, so
/// nothing is silently discarded.
pub fn parse_fastq(data: &[u8]) -> Result<Vec<Record>, String> {
    let lines = split_lines(data);
    if !lines.len().is_multiple_of(4) {
        return Err(format!(
            "not a whole number of 4-line FASTQ records: {} lines, {} bytes",
            lines.len(),
            data.len()
        ));
    }

    // qz refuses a FASTQ that mixes line endings (`io/fastq.rs`), so an oracle that accepts
    // one is BROADER than the code it checks. That gap was real: with every quality
    // terminator detached from its record, a formatter could swap a `\n` and a `\r\n`
    // between two records — no reordering, no EOF change — and still pass. Holding the file
    // to one ending here closes it at the source.
    //
    // The single exception is the format's own: the FINAL quality line may stop short of the
    // ending, and that length is exactly what the v5 footer stores.
    if let Some(first) = lines.first() {
        let ending: &[u8] = match first.terminator {
            b"\n" => b"\n",
            b"\r\n" => b"\r\n",
            other => {
                return Err(format!(
                    "the first line ends with {:?}, which is neither LF nor CRLF",
                    String::from_utf8_lossy(other)
                ));
            }
        };
        for (index, line) in lines.iter().enumerate() {
            let is_final = index + 1 == lines.len();
            let short_at_eof = is_final
                && (line.terminator.is_empty() || (ending == b"\r\n" && line.terminator == b"\r"));
            if line.terminator != ending && !short_at_eof {
                return Err(format!(
                    "line {index}: ends with {:?} but this file's line ending is {:?}. An \
                     archive records ONE line ending, so a mixed file is not a roundtrip \
                     target; only the final quality line may stop short of it.",
                    String::from_utf8_lossy(line.terminator),
                    String::from_utf8_lossy(ending)
                ));
            }
        }
    }

    let mut records = Vec::with_capacity(lines.len() / 4);
    let mut offset = 0usize;
    for (index, quad) in lines.chunks_exact(4).enumerate() {
        let [header, sequence, separator, quality] = quad else {
            unreachable!("chunks_exact(4) yields 4 lines");
        };
        let record_offset = offset;
        offset += quad.iter().map(Line::raw_len).sum::<usize>();

        if header.content.first() != Some(&b'@') {
            return Err(format!(
                "record {index} (byte offset {record_offset}): header line must start with '@', got {:?}",
                String::from_utf8_lossy(&header.content[..header.content.len().min(32)])
            ));
        }
        if separator.content.first() != Some(&b'+') {
            return Err(format!(
                "record {index} (byte offset {record_offset}): separator line must start with '+', got {:?}",
                String::from_utf8_lossy(&separator.content[..separator.content.len().min(32)])
            ));
        }
        if sequence.content.len() != quality.content.len() {
            return Err(format!(
                "record {index} (byte offset {record_offset}): sequence is {} bases but quality is {} symbols",
                sequence.content.len(),
                quality.content.len()
            ));
        }

        let mut invariant =
            Vec::with_capacity(header.raw_len() + sequence.raw_len() + separator.raw_len());
        for line in [header, sequence, separator] {
            invariant.extend_from_slice(line.content);
            invariant.extend_from_slice(line.terminator);
        }

        records.push(Record {
            invariant,
            quality: quality.content.to_vec(),
            // Held SEPARATELY from `invariant`, not folded into it. Only the FINAL
            // record's terminator can differ from the file's line ending, so folding it
            // in makes "which record is last" part of a record's identity — and under
            // `RecordMultiset`, where order is dropped by design, a correct
            // order-changing codec then fails for putting a different read last.
            quality_terminator: quality.terminator.to_vec(),
        });
    }
    Ok(records)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_input_is_zero_records() {
        assert_eq!(parse_fastq(b"").unwrap(), Vec::new());
    }

    #[test]
    fn a_record_splits_into_invariant_and_quality() {
        let recs = parse_fastq(b"@r1 desc\nACGT\n+\nIIII\n").unwrap();
        assert_eq!(recs.len(), 1);
        // The quality line's terminator is held on its own field, not folded onto the
        // end of `invariant` — so this ends at the separator's terminator.
        assert_eq!(recs[0].invariant, b"@r1 desc\nACGT\n+\n");
        assert_eq!(recs[0].quality, b"IIII");
        assert_eq!(recs[0].quality_terminator, b"\n");
    }

    #[test]
    fn terminators_are_kept_so_crlf_differs_from_lf() {
        let lf = parse_fastq(b"@r1\nACGT\n+\nIIII\n").unwrap();
        let crlf = parse_fastq(b"@r1\r\nACGT\r\n+\r\nIIII\r\n").unwrap();
        assert_ne!(
            lf[0].invariant, crlf[0].invariant,
            "CRLF and LF must not parse to the same record — that erasure is the bug this oracle exists to catch"
        );
        assert_eq!(
            lf[0].quality, crlf[0].quality,
            "only the terminators differ"
        );
    }

    #[test]
    fn a_missing_final_newline_is_kept_as_a_difference() {
        // Still visible, but on `quality_terminator` rather than folded into
        // `invariant` — see the note where records are built. The invariant is now
        // IDENTICAL for the two, which is exactly what lets a reordering codec be
        // compared as a multiset without the last record becoming special.
        let with = parse_fastq(b"@r1\nACGT\n+\nIIII\n").unwrap();
        let without = parse_fastq(b"@r1\nACGT\n+\nIIII").unwrap();
        assert_eq!(with.len(), 1);
        assert_eq!(without.len(), 1);
        assert_eq!(without[0].invariant, b"@r1\nACGT\n+\n");
        assert_eq!(with[0].invariant, without[0].invariant, "invariant must not carry it");
        assert_eq!(with[0].quality_terminator, b"\n");
        assert_eq!(without[0].quality_terminator, b"");
    }

    #[test]
    fn the_separator_line_content_is_part_of_the_invariant() {
        // `+` lines that echo the read id are legal FASTQ and qz has a flag for
        // them, so the oracle must not collapse `+` and `+r1`.
        let bare = parse_fastq(b"@r1\nACGT\n+\nIIII\n").unwrap();
        let echoed = parse_fastq(b"@r1\nACGT\n+r1\nIIII\n").unwrap();
        assert_ne!(bare[0].invariant, echoed[0].invariant);
    }

    /// Review 2026-09-05, finding 3. qz refuses a FASTQ that mixes line endings, so an
    /// oracle that accepts one is broader than the code it checks — and a broader oracle
    /// cannot see a formatter that swaps one record's ending for another of equal length.
    #[test]
    fn mixed_line_endings_are_refused() {
        let err = parse_fastq(b"@a\nAA\n+\nII\n@b\nCC\n+\nJJ\r\n").unwrap_err();
        assert!(err.contains("line 7"), "{err}");
        assert!(err.contains("this file's line ending"), "{err}");
        // ...and in the other direction, so this is not an LF-only rule.
        let err = parse_fastq(b"@a\r\nAA\r\n+\r\nII\r\n@b\r\nCC\r\n+\r\nJJ\n").unwrap_err();
        assert!(err.contains("line 7"), "{err}");
    }

    /// Review 2026-09-05, finding 4. A CRLF file may end in a bare `\r` — half a
    /// terminator, which qz supports and the v5 footer stores as length 1. Left in the
    /// quality content it made the record fail its own sequence/quality length check, so
    /// the oracle could not parse a file production accepts, even against itself.
    #[test]
    fn a_bare_cr_at_eof_is_a_terminator_not_quality() {
        let recs = parse_fastq(b"@r\r\nAC\r\n+\r\nII\r").unwrap();
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].quality, b"II", "the CR must not count as a quality symbol");
        assert_eq!(recs[0].quality_terminator, b"\r");
    }

    /// A bare `\r` is only a terminator at EOF. Inside the file it is a malformed ending,
    /// and must not be silently absorbed.
    #[test]
    fn an_lf_file_may_not_end_in_a_bare_cr() {
        let err = parse_fastq(b"@r\nAC\n+\nII\r").unwrap_err();
        assert!(err.contains("line ending"), "{err}");
    }

    #[test]
    fn a_truncated_record_is_an_error_not_a_silent_drop() {
        let err = parse_fastq(b"@r1\nACGT\n+\n").unwrap_err();
        assert!(err.contains("whole number of 4-line"), "{err}");
        assert!(err.contains("3 lines"), "{err}");
    }

    #[test]
    fn structural_violations_name_the_record_and_offset() {
        let err = parse_fastq(b"@r1\nACGT\n+\nIIII\nr2\nACGT\n+\nIIII\n").unwrap_err();
        assert!(err.contains("record 1"), "{err}");
        assert!(err.contains("byte offset 16"), "{err}");
        assert!(err.contains("must start with '@'"), "{err}");

        let err = parse_fastq(b"@r1\nACGT\n-\nIIII\n").unwrap_err();
        assert!(err.contains("must start with '+'"), "{err}");

        let err = parse_fastq(b"@r1\nACGTA\n+\nIIII\n").unwrap_err();
        assert!(err.contains("5 bases but quality is 4 symbols"), "{err}");
    }
}
