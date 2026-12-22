//! Cross-module byte and size caps for bz archives.
//!
//! # Why this module exists
//!
//! Every constant here is either read by **two or more modules that must agree** —
//! or is one half of a pair whose correctness is a relationship with another cap
//! held here — typically one on the encode side and one on the decode side. When such a cap
//! is written out twice, the two copies agree only by luck, and the failure mode
//! is silent: an encoder that accepts what its decoder later refuses produces an
//! archive that compresses with exit status 0 and cannot be read back.
//!
//! That is not hypothetical. [`MAX_RAW_STREAM_BYTES`] below started life as two
//! independent numbers (an encoder that would emit any stream size and a decoder
//! that capped its buffer from a `num_records * 64 KiB` heuristic), and the gap
//! between them was a reproduced data-loss bug. It is now one constant that both
//! sides read, which is the pattern this module generalizes.
//!
//! # What belongs here
//!
//! A cap belongs in this module when **two or more modules must agree on its
//! value**, or when its correctness is a relationship with another cap in this
//! module (the SAM-header pair). A cap that is entirely internal to one module —
//! a channel depth, a worker count, a buffer target — stays where it is used;
//! hoisting those would bury the contracts that matter in noise.
//!
//! # What the assertions are for
//!
//! Some limits are not independent: they are derived from each other, and the
//! derivation is usually recorded only in a comment. The `const _: () =
//! assert!(...)` blocks turn those comments into compile errors, so that raising
//! one number without the other stops the build instead of shipping.

/// Largest reference span (in reference positions) accepted for a single
/// alignment record.
///
/// CIGAR op lengths are a 28-bit field (up to ~2.68e8 each) and a record may
/// carry up to 65535 ops, so a structurally-valid but hostile record can claim
/// an enormous reference span — `ref_span` sums the ref-consuming ops with no
/// cap of its own. Three separate sites size an allocation directly from that
/// span, and all three run on worker threads whose `join` recovers only
/// unwinding panics, not an abort: an allocation failure there takes the whole
/// process down uncatchably. The span must therefore be bounded *before* it
/// reaches an allocator:
///
/// * **encode / MD canonicalization** — `md_codec::recover_ref` does
///   `Vec::with_capacity(ref_span(cigar))` up front. Over the cap it returns
///   `None` and the caller keeps that read's MD verbatim, exactly as for any
///   other MD/CIGAR the codec cannot canonicalize (still lossless).
/// * **encode / consensus** — `streams::ChunkConsensus::build` extends the
///   consensus accumulator with `resize_with` to cover the span, so a crafted
///   CIGAR of huge D/N ops asks for a multi-GB allocation. Over the cap it skips
///   that read's consensus contribution; its bases are still encoded losslessly
///   downstream (an absent consensus segment XORs to the raw base — see the seq
///   encoder).
/// * **decode / aux regeneration** — `decompress::regen_aux` rebuilds the
///   reference bases into a `Vec::with_capacity(span)`. Over the cap it rejects
///   the archive as corrupt.
///
/// The three *reactions* differ on purpose. The *threshold* must not: if encode
/// ever accepted a span decode rejects, encode would emit an archive that cannot
/// be decoded. Sharing this constant makes that drift impossible rather than
/// merely unlikely.
///
/// No real linear alignment spans this far — it is far above the largest human
/// gene and above any real long read.
pub(crate) const MAX_REF_SPAN: usize = 64 * 1024 * 1024;

// A reference span is added to a BAM `pos`, which is `i32`. `regen_aux` computes
// `pos.saturating_add(span as i32)` as the upper bound of its exception-range
// query. If the cap ever exceeded `i32::MAX`, `span as i32` would wrap negative,
// the `BTreeMap::range` would run backwards over an empty range and silently
// return no exceptions, and the decoded bases would be WRONG with every CRC
// still passing. Keep the cap inside i32.
const _: () = assert!(
    MAX_REF_SPAN <= i32::MAX as usize,
    "MAX_REF_SPAN must fit in i32: decode casts it with `span as i32` to offset a BAM pos"
);

/// Largest RAW (uncompressed) size a single chunk stream may have.
///
/// ONE definition, shared by BOTH sides on purpose: the encoder refuses to write
/// a stream over this, and the decoder refuses to read one. They used to
/// disagree -- the decoder enforced a `num_records * 64 KiB` heuristic that the
/// encoder knew nothing about -- which is exactly how a `bz compress` could exit
/// 0 having produced an archive no `bz decompress` would accept. If this value
/// ever changes, it changes for both.
///
/// On the decode side it is also the bomb guard: the buffer is sized from the
/// chunk header's `raw_stream_sizes` field, which is attacker-controlled in an
/// untrusted archive.
pub(crate) const MAX_RAW_STREAM_BYTES: u64 = 8 * 1024 * 1024 * 1024; // 8 GiB

/// Largest *compressed* SAM header block read from an archive, so a crafted
/// length field cannot OOM the reader before anything is decompressed.
///
/// This bounds the read; [`MAX_SAM_HEADER_BYTES`] bounds what those bytes are
/// allowed to expand to. Two caps are needed because header text compresses far
/// better than 1:1, so the compressed cap alone does not bound the decompressed
/// allocation.
pub(crate) const MAX_COMPRESSED_SAM_HEADER_BYTES: usize = 100 * 1024 * 1024; // 100 MB

/// Absolute cap on a decompressed SAM header (decoded with no record context, so
/// unlike a chunk stream there is nothing else to bound it against).
///
/// See [`MAX_COMPRESSED_SAM_HEADER_BYTES`] for the compressed-side cap.
pub(crate) const MAX_SAM_HEADER_BYTES: usize = 512 * 1024 * 1024; // 512 MiB

// The two SAM-header caps are a pair, not two independent numbers. A compressed
// blob of C bytes cannot decompress to meaningfully fewer than C bytes (BSC
// output is never much smaller than the entropy it encodes), so if the
// decompressed cap were below the compressed one, every header in the gap would
// pass the read and then always fail to expand: the top of the read cap becomes
// unreachable dead code, and the decoder rejects headers it just told the caller
// it would accept. Raising the compressed cap therefore requires raising this
// one too.
const _: () = assert!(
    MAX_SAM_HEADER_BYTES >= MAX_COMPRESSED_SAM_HEADER_BYTES,
    "a compressed SAM header that passes the read cap must be allowed to expand to its own size"
);
