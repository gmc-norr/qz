pub mod cli;
pub mod compression;
pub mod io;
/// Byte and size caps that more than one module must agree on. Crate-internal:
/// nothing outside bz-lib reads them.
pub(crate) mod limits;

pub use cli::{
    AdvancedOptions, CompressConfig, DecompressConfig, ExtractConfig, FlattenScheme,
    QualityReduction, VerifyConfig, VerifyResult,
};
pub use compression::{compress, decompress, extract, verify};

/// True iff a GPU BWT backend is usable right now — re-exported from qz-lib (bz's BSC BWT
/// runs through qz-lib) so `bz --gpu require` can fail loud. Present in every build: the
/// portable binary reaches the GPU through qz-lib's optional runtime plugin.
pub fn gpu_backend_usable() -> bool {
    qz_lib::compression::bsc::gpu_backend_usable()
}

/// The message `bz --gpu require` should fail with; build-specific, see qz-lib.
pub fn gpu_require_error() -> String {
    qz_lib::compression::bsc::gpu_require_error()
}

/// Whether this build uses the GPU for the encode direction — `false` for the portable
/// plugin build, which is decode-only. See qz-lib.
pub fn gpu_accelerates_encode() -> bool {
    qz_lib::compression::bsc::gpu_accelerates_encode()
}
