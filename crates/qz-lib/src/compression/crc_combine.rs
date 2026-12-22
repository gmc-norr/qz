//! Combine two CRC32 values into the CRC of their concatenation.
//!
//! CRC32 (IEEE, reflected, polynomial `0xEDB88320`) is what `flate2::Crc` and
//! the rest of the archive format use. Folding it over a stream is inherently
//! ORDERED, which is why every parallel decode path here ends up with a serial
//! CRC tail: `bz verify` folds chunks in archive order, and `qz verify` cannot
//! NUMA-shard at all because its per-mate CRC must be built in order.
//!
//! `crc32_combine` removes that constraint. Given `crc(A)`, `crc(B)` and `B`'s
//! LENGTH, it yields `crc(A ++ B)` without touching either buffer, so ranges can
//! be CRC'd independently and merged afterwards.
//!
//! The method is zlib's: CRC32 is affine over GF(2), so "append `len2` zero
//! bytes to a CRC" is a linear operator representable as a 32x32 bit-matrix.
//! Build the one-zero-bit operator, repeatedly square it to get 2^k-bit
//! operators, and apply the ones selected by the bits of `len2` — O(log len2)
//! matrix squarings rather than O(len2) work.
//!
//! Hand-written bit-math on a correctness path, so it is tested against the
//! sequential CRC as an oracle over many random sizes and split points, not just
//! a couple of hand-picked cases.

/// Bits in a CRC32 register — the dimension of the GF(2) operator matrices.
const GF2_DIM: usize = 32;

/// Multiply the bit-vector `vec` by the GF(2) matrix `mat` (XOR of the matrix
/// rows selected by the set bits of `vec`).
fn gf2_matrix_times(mat: &[u32; GF2_DIM], mut vec: u32) -> u32 {
    let mut sum = 0u32;
    let mut i = 0usize;
    while vec != 0 {
        if vec & 1 != 0 {
            sum ^= mat[i];
        }
        vec >>= 1;
        i += 1;
    }
    sum
}

/// `square = mat * mat`: composing an operator with itself doubles the number of
/// zero bits it appends.
fn gf2_matrix_square(square: &mut [u32; GF2_DIM], mat: &[u32; GF2_DIM]) {
    for n in 0..GF2_DIM {
        square[n] = gf2_matrix_times(mat, mat[n]);
    }
}

/// CRC32 of `A ++ B`, from `crc(A)`, `crc(B)` and `B`'s length in BYTES.
///
/// `len2 == 0` returns `crc1` unchanged (concatenating nothing).
pub fn crc32_combine(crc1: u32, crc2: u32, len2: u64) -> u32 {
    if len2 == 0 {
        return crc1;
    }

    let mut even = [0u32; GF2_DIM];
    let mut odd = [0u32; GF2_DIM];

    // `odd` = the operator for appending a single zero BIT: row 0 is the
    // reflected CRC-32 polynomial, and the remaining rows are the identity
    // shifted up by one (a plain shift of the register).
    odd[0] = 0xEDB8_8320;
    let mut row = 1u32;
    for cell in odd.iter_mut().skip(1) {
        *cell = row;
        row <<= 1;
    }

    gf2_matrix_square(&mut even, &odd); // 2 zero bits
    gf2_matrix_square(&mut odd, &even); // 4 zero bits = 1 zero BYTE

    // Apply the 2^k-byte operators selected by the bits of len2, squaring as we
    // walk the bits. `even`/`odd` alternate so no third buffer is needed.
    let mut crc1 = crc1;
    let mut len2 = len2;
    loop {
        gf2_matrix_square(&mut even, &odd);
        if len2 & 1 != 0 {
            crc1 = gf2_matrix_times(&even, crc1);
        }
        len2 >>= 1;
        if len2 == 0 {
            break;
        }

        gf2_matrix_square(&mut odd, &even);
        if len2 & 1 != 0 {
            crc1 = gf2_matrix_times(&odd, crc1);
        }
        len2 >>= 1;
        if len2 == 0 {
            break;
        }
    }

    crc1 ^ crc2
}

#[cfg(test)]
mod tests {
    use super::*;

    fn crc(data: &[u8]) -> u32 {
        let mut c = flate2::Crc::new();
        c.update(data);
        c.sum()
    }

    /// Cheap deterministic pseudo-random bytes (xorshift), so failures reproduce.
    fn bytes(n: usize, seed: u64) -> Vec<u8> {
        let mut v = Vec::with_capacity(n + 8);
        let mut x = seed | 1;
        while v.len() < n {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            v.extend_from_slice(&x.to_le_bytes());
        }
        v.truncate(n);
        v
    }

    /// The whole point: combining two halves must equal CRC'ing the concatenation.
    /// Swept over many sizes and split points -- a couple of hand-picked cases
    /// would not exercise the bit-walk over `len2`.
    #[test]
    fn combine_matches_the_sequential_crc_over_many_splits() {
        let mut checked = 0usize;
        for (i, &n) in [0usize, 1, 2, 3, 7, 8, 15, 16, 31, 32, 33, 63, 64, 255, 256, 257,
                        1000, 4096, 65_535, 65_536, 100_000]
            .iter()
            .enumerate()
        {
            let data = bytes(n, 0x9E37_79B9_7F4A_7C15u64.wrapping_add(i as u64));
            let whole = crc(&data);
            // Every split point for small inputs; a spread for large ones.
            let splits: Vec<usize> = if n <= 64 {
                (0..=n).collect()
            } else {
                (0..=16).map(|k| k * n / 16).collect()
            };
            for split in splits {
                let (a, b) = data.split_at(split);
                let got = crc32_combine(crc(a), crc(b), b.len() as u64);
                assert_eq!(
                    got, whole,
                    "n={n} split={split}: combine gave {got:08x}, sequential {whole:08x}"
                );
                checked += 1;
            }
        }
        // Guard against the loop silently doing nothing.
        assert!(checked > 200, "expected a broad sweep, only checked {checked}");
    }

    /// Combining must be associative across more than two pieces -- that is what a
    /// sharded verify actually needs (N ranges folded left to right).
    #[test]
    fn combine_folds_many_pieces_left_to_right() {
        let data = bytes(50_000, 0xDEAD_BEEF);
        let whole = crc(&data);
        for parts in [2usize, 3, 5, 8, 17] {
            let step = data.len() / parts;
            let mut acc: Option<u32> = None;
            let mut off = 0usize;
            for p in 0..parts {
                let end = if p + 1 == parts { data.len() } else { off + step };
                let piece = &data[off..end];
                let c = crc(piece);
                acc = Some(match acc {
                    None => c,
                    Some(a) => crc32_combine(a, c, piece.len() as u64),
                });
                off = end;
            }
            assert_eq!(acc.unwrap(), whole, "{parts}-way fold did not match");
        }
    }

    /// `len2 == 0` is the identity: concatenating nothing changes nothing.
    #[test]
    fn combining_an_empty_tail_is_the_identity() {
        let data = bytes(1234, 7);
        let c = crc(&data);
        assert_eq!(crc32_combine(c, crc(&[]), 0), c);
    }

    /// A length far past any real buffer must still be handled by the bit-walk
    /// rather than looping per byte (and must not overflow or hang).
    #[test]
    fn handles_a_huge_length_without_looping_per_byte() {
        let a = bytes(64, 1);
        let b = bytes(64, 2);
        // Correctness for a real length, plus a smoke check that a 2^40-ish
        // length returns promptly.
        assert_eq!(
            crc32_combine(crc(&a), crc(&b), b.len() as u64),
            crc(&[a.clone(), b.clone()].concat())
        );
        let _ = crc32_combine(0x1234_5678, 0x9ABC_DEF0, 1u64 << 40);
    }
}
