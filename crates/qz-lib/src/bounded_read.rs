//! Truncation- and magnitude-checked little-endian reads over a byte cursor.
//!
//! # Why this module exists
//!
//! Every decoder that walks an untrusted buffer needs the same two checks, and
//! qz/bz had four private copies of the first one and none of the second.
//!
//! * **Truncation** — "are there N bytes left?". The four copies did not agree
//!   on how to ask: `dna_utils` and `header_col` computed `*pos + N > len` with
//!   a raw `+`, `backing` compared `cursor.len() < 4`, and only bz's copy used
//!   `checked_add`. The raw-`+` form is a latent defect rather than a live one —
//!   an offset into a real slice cannot reach `usize::MAX - N` today — but it is
//!   the kind of difference nobody can see by reading one site, and it decides
//!   whether an overflow becomes a clean error, a debug panic, or (in release) a
//!   wrapped `end` that reads the WRONG bytes and reports success.
//! * **Magnitude** — "is this decoded length/count plausible?". None of the four
//!   readers could express that, so every caller had to remember to bound the
//!   value itself, on the line after the read, by hand. A caller that forgets
//!   hands an attacker-chosen `u32` straight to an allocator or a loop bound.
//!   [`read_u32_le_capped`] makes the bound an *argument*, so a length field
//!   cannot be read without one being named.
//!
//! # Choosing a reader
//!
//! Use [`read_u32_le_capped`] for any field whose value later bounds an
//! allocation or an iteration — a length, a count, an element total. Use the
//! plain readers for *values*: a BAM `pos` delta, a FLAG, a TLEN. Forcing a cap
//! onto a value field would be as wrong as omitting one from a length field —
//! there is no plausible bound on a coordinate delta, and inventing one would
//! reject valid archives.
//!
//! # Where the cap comes from
//!
//! Always from something the decoder already knows: the bytes remaining in the
//! buffer, a record count from an enclosing header, an existing constant in
//! [`crate::limits`]. A cap conjured from nothing is a new limit nobody
//! reviewed; if a site has no derivable bound, it is a value field and takes the
//! plain reader.
//!
//! # Error messages
//!
//! `field` names the thing being read, in the caller's own vocabulary, because
//! one shared reader otherwise reports every truncation with one anonymous
//! message. (`backing`'s copy had exactly that bug in miniature: its single
//! message said "consensus block stream" even when the caller was the bitmap
//! verifier.)

use anyhow::{Result, anyhow};

/// Read the next `N` bytes at `*pos`, advancing `*pos` past them.
///
/// `checked_add` covers both failure modes with one check: an `end` that
/// overflows and an `end` past the buffer are both "not N bytes here". On
/// failure `*pos` is left untouched, so a caller that reports and continues
/// cannot resume from a half-advanced cursor.
#[inline]
fn take<const N: usize>(data: &[u8], pos: &mut usize, field: &str) -> Result<[u8; N]> {
    let start = *pos;
    let end = start
        .checked_add(N)
        .filter(|&e| e <= data.len())
        .ok_or_else(|| {
            anyhow!(
                "truncated {field}: need {N} byte(s) at offset {start}, buffer holds {} bytes",
                data.len()
            )
        })?;
    *pos = end;
    Ok(data[start..end]
        .try_into()
        .expect("checked_add bounded the slice to exactly N bytes"))
}

/// Read one byte at `*pos`, advancing `*pos` by 1.
#[inline]
pub fn read_u8(data: &[u8], pos: &mut usize, field: &str) -> Result<u8> {
    Ok(take::<1>(data, pos, field)?[0])
}

/// Read a little-endian `u16` at `*pos`, advancing `*pos` by 2.
#[inline]
pub fn read_u16_le(data: &[u8], pos: &mut usize, field: &str) -> Result<u16> {
    Ok(u16::from_le_bytes(take::<2>(data, pos, field)?))
}

/// Read a little-endian `i32` at `*pos`, advancing `*pos` by 4.
#[inline]
pub fn read_i32_le(data: &[u8], pos: &mut usize, field: &str) -> Result<i32> {
    Ok(i32::from_le_bytes(take::<4>(data, pos, field)?))
}

/// Read a little-endian `u32` at `*pos`, advancing `*pos` by 4.
///
/// For a length or count field use [`read_u32_le_capped`] instead: this one
/// bounds only the read, not the value it returns.
#[inline]
pub fn read_u32_le(data: &[u8], pos: &mut usize, field: &str) -> Result<u32> {
    Ok(u32::from_le_bytes(take::<4>(data, pos, field)?))
}

/// Read a little-endian `u32` length/count at `*pos` and reject it if it exceeds
/// `cap`, advancing `*pos` by 4. Returns `usize` because every caller of a
/// length field immediately wants one.
///
/// Truncation is checked first, so a short buffer is reported as truncated
/// rather than as an out-of-range value. `cap` is inclusive: a field may equal
/// its bound (a payload may fill the buffer exactly; a stream may hold exactly
/// as many blocks as fit).
///
/// The caller derives `cap` from state it already has — see the module docs.
#[inline]
pub fn read_u32_le_capped(data: &[u8], pos: &mut usize, field: &str, cap: usize) -> Result<usize> {
    let start = *pos;
    let value = read_u32_le(data, pos, field)? as usize;
    if value > cap {
        *pos = start;
        return Err(anyhow!(
            "{field}: declared {value} exceeds the maximum {cap} at offset {start}, buffer holds {} bytes",
            data.len()
        ));
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    // BEHAVIOURAL: a read of exactly the remaining bytes succeeds and advances the
    // cursor; one byte short is an error, not a panic and not a short read.
    #[test]
    fn u32_at_exact_end_ok_one_byte_short_errs() {
        let buf = [0x78, 0x56, 0x34, 0x12];
        let mut pos = 0usize;
        assert_eq!(
            read_u32_le(&buf, &mut pos, "test u32").unwrap(),
            0x1234_5678
        );
        assert_eq!(pos, 4, "cursor must advance by the field width");

        let mut pos = 0usize;
        let err = read_u32_le(&buf[..3], &mut pos, "test u32").unwrap_err();
        assert!(
            err.to_string().contains("truncated") && err.to_string().contains("test u32"),
            "got: {err}"
        );
        assert_eq!(pos, 0, "a failed read must not advance the cursor");
    }

    // BEHAVIOURAL: same boundary for the narrower widths the readers cover.
    #[test]
    fn u16_u8_and_i32_boundaries() {
        let buf = [0xFF, 0x7F, 0xFF, 0xFF];

        let mut pos = 2usize;
        assert_eq!(read_u16_le(&buf, &mut pos, "test u16").unwrap(), 0xFFFF);
        assert!(read_u16_le(&buf, &mut pos, "test u16").is_err());

        let mut pos = 3usize;
        assert_eq!(read_u8(&buf, &mut pos, "test u8").unwrap(), 0xFF);
        assert!(read_u8(&buf, &mut pos, "test u8").is_err());

        // i32 must decode signed, not wrap through u32.
        let mut pos = 0usize;
        assert_eq!(
            read_i32_le(&[0xFF, 0xFF, 0xFF, 0xFF], &mut pos, "test i32").unwrap(),
            -1
        );
        let mut pos = 1usize;
        assert!(read_i32_le(&buf, &mut pos, "test i32").is_err());
    }

    // BEHAVIOURAL: an offset near `usize::MAX` must be rejected, not overflow.
    // This is what `checked_add` buys: with a raw `+` this panics in debug and
    // wraps to a small `end` in release, which would read the WRONG bytes.
    #[test]
    fn offset_near_usize_max_errs_instead_of_overflowing() {
        let buf = [1u8, 2, 3, 4, 5, 6, 7, 8];
        for start in [usize::MAX, usize::MAX - 1, usize::MAX - 3] {
            let mut pos = start;
            assert!(
                read_u32_le(&buf, &mut pos, "overflowing u32").is_err(),
                "offset {start} must be rejected"
            );
            let mut pos = start;
            assert!(read_u16_le(&buf, &mut pos, "overflowing u16").is_err());
        }
    }

    // BEHAVIOURAL: the magnitude check is inclusive at the cap and rejects cap+1,
    // and the error names both the value and the cap.
    #[test]
    fn capped_read_accepts_at_cap_rejects_above() {
        let at_cap = 1000u32.to_le_bytes();
        let mut pos = 0usize;
        assert_eq!(
            read_u32_le_capped(&at_cap, &mut pos, "test count", 1000).unwrap(),
            1000
        );
        assert_eq!(pos, 4);

        let above = 1001u32.to_le_bytes();
        let mut pos = 0usize;
        let err = read_u32_le_capped(&above, &mut pos, "test count", 1000).unwrap_err();
        assert_eq!(pos, 0, "a rejected field must not advance the cursor");
        let msg = err.to_string();
        assert!(msg.contains("1001"), "error must name the value: {msg}");
        assert!(msg.contains("1000"), "error must name the cap: {msg}");
        assert!(msg.contains("exceeds"), "got: {msg}");
    }

    // BEHAVIOURAL: truncation is checked before magnitude, so a short buffer is
    // reported as truncated rather than as an out-of-range value.
    #[test]
    fn capped_read_reports_truncation_first() {
        let mut pos = 0usize;
        let err = read_u32_le_capped(&[0xFF, 0xFF], &mut pos, "test count", 0).unwrap_err();
        assert!(err.to_string().contains("truncated"), "got: {err}");
    }
}
