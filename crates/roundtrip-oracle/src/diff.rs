//! Byte-level difference reporting.
//!
//! One responsibility: turn "these two byte strings are not equal" into a message
//! a human can act on at 2.7 GB — the first differing offset, both total lengths,
//! and a hex window around the offset on BOTH sides. "outputs differ" is not a
//! bug report.

/// Bytes of context shown on each side of the differing offset.
const WINDOW_RADIUS: usize = 16;

/// Offset of the first byte at which `a` and `b` disagree.
///
/// When one side is a strict prefix of the other, the disagreement is reported at
/// the end of the shorter side — a truncated output is a difference at the offset
/// where the bytes ran out, and the caller still gets a position to print.
pub(crate) fn first_difference(a: &[u8], b: &[u8]) -> Option<usize> {
    match a.iter().zip(b.iter()).position(|(x, y)| x != y) {
        Some(i) => Some(i),
        None if a.len() == b.len() => None,
        None => Some(a.len().min(b.len())),
    }
}

/// 1-based line and column of `offset` within `data`, counting `\n` terminators.
///
/// An offset past the end of `data` is clamped to the end, so a truncation still
/// reports the line it stopped on.
pub(crate) fn line_and_column(data: &[u8], offset: usize) -> (usize, usize) {
    let upto = offset.min(data.len());
    let head = &data[..upto];
    let line = head.iter().filter(|&&b| b == b'\n').count() + 1;
    let line_start = head.iter().rposition(|&b| b == b'\n').map_or(0, |p| p + 1);
    (line, upto - line_start + 1)
}

/// Render `data[offset-16 ..= offset+16]` as hex plus a printable-ASCII gutter,
/// with the byte AT `offset` wrapped in `>..<`.
///
/// If `offset` is past the end of this side (the truncation case) the window shows
/// the tail that does exist and says so, rather than printing nothing.
pub(crate) fn hex_window(data: &[u8], offset: usize) -> String {
    let lo = offset.saturating_sub(WINDOW_RADIUS);
    let hi = offset.saturating_add(WINDOW_RADIUS + 1).min(data.len());
    if lo >= hi {
        return format!("[{lo}..{hi}] <no bytes: offset {offset} is past the end of this side>");
    }

    let mut hex = String::new();
    for (i, &b) in data[lo..hi].iter().enumerate() {
        if i > 0 {
            hex.push(' ');
        }
        if lo + i == offset {
            hex.push_str(&format!(">{b:02x}<"));
        } else {
            hex.push_str(&format!("{b:02x}"));
        }
    }
    let ascii: String = data[lo..hi]
        .iter()
        .map(|&b| {
            if (0x20..0x7f).contains(&b) {
                b as char
            } else {
                '.'
            }
        })
        .collect();

    let past_end = if offset >= data.len() {
        format!(" <offset {offset} is past the end of this side>")
    } else {
        String::new()
    };
    format!("[{lo}..{hi}] {hex}  |{ascii}|{past_end}")
}

/// The full mismatch report for two byte strings known to differ at `offset`.
///
/// Split out from [`assert_bytes_eq`] so the message itself is unit-testable
/// without catching a panic.
pub(crate) fn mismatch_message(
    context: &str,
    what: &str,
    expected: &[u8],
    actual: &[u8],
    offset: usize,
) -> String {
    let (line, column) = line_and_column(expected, offset);
    format!(
        "{context}: {what} differs at byte offset {offset} (line {line}, column {column} of expected)\n\
           expected length: {expected_len} bytes\n\
           actual   length: {actual_len} bytes\n\
           expected {expected_window}\n\
           actual   {actual_window}\n\
           (>xx< marks the first differing byte)",
        expected_len = expected.len(),
        actual_len = actual.len(),
        expected_window = hex_window(expected, offset),
        actual_window = hex_window(actual, offset),
    )
}

/// Assert `expected == actual`, panicking with [`mismatch_message`] on mismatch.
///
/// `what` names the thing being compared (e.g. "decoded stream", "sorted record
/// 42: header/sequence/separator").
#[track_caller]
pub(crate) fn assert_bytes_eq(context: &str, what: &str, expected: &[u8], actual: &[u8]) {
    if let Some(offset) = first_difference(expected, actual) {
        panic!(
            "{}",
            mismatch_message(context, what, expected, actual, offset)
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_difference_finds_the_offset_and_reports_none_when_equal() {
        assert_eq!(first_difference(b"abc", b"abc"), None);
        assert_eq!(first_difference(b"abc", b"abd"), Some(2));
        // A strict prefix differs at the offset where the shorter side ran out.
        assert_eq!(first_difference(b"abc", b"ab"), Some(2));
        assert_eq!(first_difference(b"ab", b"abc"), Some(2));
        assert_eq!(first_difference(b"", b""), None);
        assert_eq!(first_difference(b"", b"a"), Some(0));
    }

    #[test]
    fn line_and_column_are_one_based_and_clamped() {
        let data = b"@r1\nACGT\n+\nIIII\n";
        assert_eq!(line_and_column(data, 0), (1, 1));
        assert_eq!(line_and_column(data, 3), (1, 4)); // the '\n' itself
        assert_eq!(line_and_column(data, 4), (2, 1)); // 'A'
        assert_eq!(line_and_column(data, 9), (3, 1)); // '+'
        // Past the end clamps to the end rather than panicking.
        assert_eq!(line_and_column(data, 999), (5, 1));
    }

    #[test]
    fn hex_window_marks_the_offset_and_shows_both_hex_and_ascii() {
        let w = hex_window(b"@read1\nACGT", 7);
        assert!(w.starts_with("[0..11] "), "window range wrong: {w}");
        assert!(w.contains(">41<"), "differing byte must be marked: {w}");
        assert!(
            w.contains("40 72 65 61 64 31 0a >41< 43 47 54"),
            "hex wrong: {w}"
        );
        // Non-printable bytes render as '.' in the ASCII gutter.
        assert!(w.contains("|@read1.ACGT|"), "ascii gutter wrong: {w}");
    }

    #[test]
    fn hex_window_is_clipped_to_the_radius_on_both_sides() {
        let data: Vec<u8> = (0u8..=255).collect();
        let w = hex_window(&data, 100);
        // 16 bytes each side plus the marked byte.
        assert!(
            w.starts_with("[84..117] "),
            "window not clipped to radius: {w}"
        );
        assert!(w.contains(">64<"), "offset byte not marked: {w}");
    }

    #[test]
    fn hex_window_says_so_when_the_offset_is_past_the_end() {
        let w = hex_window(b"ACGT", 4);
        assert!(w.contains("past the end of this side"), "{w}");
        assert!(w.contains("41 43 47 54"), "tail must still be shown: {w}");
        // An empty side has no tail to show at all.
        let empty = hex_window(b"", 0);
        assert!(empty.contains("<no bytes"), "{empty}");
    }

    #[test]
    fn assert_bytes_eq_is_silent_when_equal() {
        assert_bytes_eq("ctx", "stream", b"@r1\nACGT\n", b"@r1\nACGT\n");
    }

    #[test]
    fn mismatch_message_names_offset_lengths_and_both_windows() {
        let expected = b"@r1\nACGT\n";
        let actual = b"@r1\nACGA\n";
        let offset = first_difference(expected, actual).expect("these differ");
        let msg = mismatch_message("qz single-end", "decoded stream", expected, actual, offset);

        assert!(msg.contains("qz single-end"), "{msg}");
        assert!(msg.contains("decoded stream"), "{msg}");
        assert!(msg.contains("byte offset 7"), "{msg}");
        assert!(msg.contains("line 2, column 4"), "{msg}");
        assert!(msg.contains("expected length: 9 bytes"), "{msg}");
        assert!(msg.contains("actual   length: 9 bytes"), "{msg}");
        assert!(msg.contains(">54<"), "expected window must mark 'T': {msg}");
        assert!(msg.contains(">41<"), "actual window must mark 'A': {msg}");
    }

    #[test]
    #[should_panic(expected = "differs at byte offset 7")]
    fn assert_bytes_eq_panics_on_mismatch() {
        assert_bytes_eq("ctx", "decoded stream", b"@r1\nACGT\n", b"@r1\nACGA\n");
    }
}
