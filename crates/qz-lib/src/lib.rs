pub mod cli;
pub mod compression;
pub mod io;
/// Byte and size caps that more than one module must agree on. `pub` because
/// `qz-cli` reads [`limits::FASTQ_RECORD_MAX_BYTES`] for its own input scanner.
pub mod limits;
/// Truncation- and magnitude-checked little-endian reads. `pub` because
/// `bz-lib` decodes its per-record streams with the same reader.
pub mod bounded_read;
