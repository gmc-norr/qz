//! Cross-module byte and size caps for qz FASTQ archives.
//!
//! # Why this module exists
//!
//! Every constant here is read by **more than one module**, and those modules
//! must agree on its value. When such a cap is written out separately in each
//! module, the copies agree only by luck, and the failure mode is silent: an
//! encoder that accepts what its decoder later refuses produces an archive that
//! compresses with exit status 0 and cannot be read back.
//!
//! qz had a sharper version of that problem. Two *different* caps, meaning two
//! *different* things, both used to be called `PER_RECORD_MAX_BYTES`:
//!
//! * `compression::codecs` — 63 MiB, the largest FASTQ field the bounded
//!   streaming encoder will accept, derived from the decoder's block buffer.
//! * `compression::reference::fallback` — 8 MiB, the largest verbatim fallback
//!   literal the reference encoder will write, a hostile-input tripwire that has
//!   nothing to do with the block buffer.
//!
//! Grepping the name returned two answers eight times apart, and a reader who
//! found the wrong one — or a `use` that resolved to the wrong one — would have
//! reasoned about the wrong limit with nothing to flag it. The two are now
//! [`FASTQ_RECORD_MAX_BYTES`] and [`FALLBACK_LITERAL_MAX_BYTES`], one definition
//! each, and the name no longer hides which cap is meant.
//!
//! # What belongs here
//!
//! A cap belongs in this module when **two or more modules must agree on its
//! value**, or when its name would otherwise be ambiguous across modules. A cap
//! that is entirely internal to one module — a channel depth, a worker count, a
//! block target — stays where it is used; hoisting those would bury the
//! contracts that matter in noise.
//!
//! # What the assertions are for
//!
//! Some limits are not independent: they are *derived* from another limit, and
//! the derivation is usually recorded only in a comment that nothing enforces. A
//! `const _: () = assert!(...)` turns such a comment into a compile error, so
//! that raising one number without the other stops the build instead of
//! shipping. [`FASTQ_RECORD_MAX_BYTES`] is derived that way; its assertion lives
//! in `compression::codecs`, inside the module tree where the constant it is
//! derived *from* is visible (see that constant's docs for why it cannot live
//! here).

/// Largest single FASTQ field (header, sequence, or quality) the bounded
/// streaming encoder will accept, in bytes.
///
/// A single FASTQ record larger than this is rejected at compress time — the
/// bounded decoder's per-block buffer is capped at
/// `decompress_impl::BSC_MAX_BLOCK_LEN = 64 MiB + 4 KiB`, and the encoder must
/// guarantee no record exceeds that. A record above the block buffer would
/// compress happily and then be undecodable, so this is an encode-side cap that
/// exists purely to keep the decode side reachable.
///
/// Because it is *derived* from `BSC_MAX_BLOCK_LEN`, the relationship is checked
/// at compile time by a `const _: () = assert!(...)` in
/// `compression::codecs` — the assertion cannot live here, because
/// `BSC_MAX_BLOCK_LEN` is inside `compression`'s private `decompress_impl`
/// module and this module is a sibling of `compression`. Raise this number past
/// the block buffer and the build stops.
///
/// Three sites read it, and all three must use the same number:
///
/// * **encode guard** — `compression::frame_record` rejects any record whose id,
///   sequence, or quality exceeds it, which is what makes the cap true.
/// * **decode bomb guard** — `codecs::stream_decode_cap` bounds a per-record BSC
///   stream from an untrusted archive at `num_reads × ` this value.
/// * **decode bomb guard** — the fqz sub-chunk ceiling in
///   `codecs::decompress_qualities_fqzcomp` pins an untrusted declared
///   `raw_bytes` to what the encoder could possibly have written.
///
/// The last two are only sound *because* the first is enforced: if encode ever
/// accepted a larger record, both decode ceilings would reject a legitimate
/// archive.
///
/// `pub` because `qz-cli`'s NUMA input splitter scans raw FASTQ bytes and needs
/// the same bound to sanity-check a line length before the library ever sees it.
pub const FASTQ_RECORD_MAX_BYTES: usize = 63 * 1024 * 1024;

/// Hard cap on a single verbatim fallback literal in reference mode, in bytes.
///
/// A read that cannot be encoded as edits against the consensus is emitted
/// verbatim as a *fallback literal*. Anything larger than this is rejected
/// before it is written — a literal this size signals corrupt/hostile input, not
/// a read. (This used to be the `FallbackSpool::push` guard; the spool is gone,
/// so the cap is enforced in `reference::fallback::write_fallback_pool`.)
///
/// This is deliberately far below [`FASTQ_RECORD_MAX_BYTES`] and is *not*
/// derived from it: that cap is about what the bounded decoder's block buffer
/// can hold, whereas this one is about what a plausible sequencing read can be.
/// The two used to share the name `PER_RECORD_MAX_BYTES`, which is exactly the
/// confusion this module exists to remove.
pub(crate) const FALLBACK_LITERAL_MAX_BYTES: usize = 8 * 1024 * 1024;
