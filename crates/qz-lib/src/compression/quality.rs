//! Quality-mode helpers.
//!
//! There is exactly ONE quality binning table in this codebase:
//! [`crate::compression::columnar::QualityBinning`], applied by
//! `columnar::pack_qualities` on encode and reversed by
//! `columnar::unpack_qualities` on decode. `encode_record` selects the binning
//! for the requested [`QualityMode`] via `quality_mode_to_binning` and hands it
//! to the packer, so the mode is fully expressed there.
//!
//! This module used to carry a SECOND, drifted Illumina table that ran *before*
//! the packer. Both were applied, so `-q illumina-bin` binned twice and every
//! score landed below its true bin (Phred 40 was stored as 27, Phred 30-39 as
//! 22). The fix was to delete the duplicate rather than to correct it: two
//! tables that must agree will drift again. Anything that changes how a
//! `QualityMode` maps scores belongs in `quality_mode_to_binning` or in
//! `QualityBinning`, never here.
//!
//! `mod.rs`'s `quality_binning_tests` pins the resulting contract: lossless is a
//! byte-exact identity, `IlluminaBin` reproduces the Illumina 8-level
//! representative values exactly, and every lossy mode is idempotent (binning an
//! already-binned value is a no-op) — which is precisely what a second
//! application breaks.
