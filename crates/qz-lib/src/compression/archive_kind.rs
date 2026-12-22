//! What kind of archive a v5 file is, resolved ONCE from its front header.
//!
//! The wire representation stays the `archive_type` byte; this is the in-memory
//! form. Adding a mode means adding a variant, and every `match` that forgets it
//! fails to compile — which is the point.

use anyhow::Result;
use std::path::Path;

/// The six v5 archive kinds.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
pub enum ArchiveKind {
    /// `archive_type` 0 — ordinary single-end.
    SingleEnd,
    /// 1 — ordinary paired-end.
    Paired,
    /// 2 — reference-based, paired.
    PairedRef,
    /// 3 — order-drop cluster, single-end.
    ClusterSingle,
    /// 4 — reference-based, single-end.
    SingleRef,
    /// 5 — order-drop cluster, paired.
    ClusterPaired,
}

/// How a kind interprets the `-o` arguments. Today this rule is restated in
/// three places; this is the single statement of it.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum OutputContract {
    /// Exactly one `-o`, written directly.
    Single,
    /// Exactly one `-o`, used as a PREFIX → `_R1.fastq` / `_R2.fastq`.
    Prefix,
    /// Exactly two `-o` values, each an exact path.
    TwoExact,
}

impl ArchiveKind {
    /// Resolve from a path.
    ///
    /// `None` means "not a v5 archive by path" and covers exactly the two cases
    /// the raw `v5_archive_type` covers: a legacy / non-v5 file, and stdin (`-`),
    /// which is not seekable and cannot be re-read by path. Callers handle `None`
    /// the way they do today — fall through to the legacy probe, or to the stdin
    /// spool. Do NOT "simplify" this to a bare `ArchiveKind`: doing so aborts
    /// every stdin decode and verify, because `File::open("-")` fails.
    ///
    /// A v5 file whose `archive_type` byte names no kind is an ERROR, not `None`.
    /// Folding it into `None` sent it down the legacy probe (which reads byte 8,
    /// the v5 `encoding_type`, and calls the file "legacy" if that byte happens
    /// to be `0xF0..=0xF2`) and otherwise into the single-end decoder, past the
    /// `-o` contract and the overwrite check, to be rejected only by `parse_v5`.
    pub fn of(path: &Path) -> Result<Option<ArchiveKind>> {
        match super::v5_archive_type(path)? {
            None => Ok(None),
            Some(b) => ArchiveKind::from_wire(b).map(Some).ok_or_else(|| {
                anyhow::anyhow!(
                    "unknown v5 archive_type {b} (valid: 0=single-end, 1=paired, \
                     2=reference, 3=cluster-reorder, 4=single-end-reference, \
                     5=paired-cluster-reorder)"
                )
            }),
        }
    }

    /// The in-memory kind for a wire `archive_type` byte, or `None` if the byte
    /// names no kind.
    pub fn from_wire(b: u8) -> Option<ArchiveKind> {
        Some(match b {
            0 => ArchiveKind::SingleEnd,
            1 => ArchiveKind::Paired,
            2 => ArchiveKind::PairedRef,
            3 => ArchiveKind::ClusterSingle,
            4 => ArchiveKind::SingleRef,
            5 => ArchiveKind::ClusterPaired,
            _ => return None,
        })
    }

    /// Wire byte: what the cluster encoders write into the front header, and what
    /// the `u8` seams that still carry the raw byte (`ChunkLayout`, the merge
    /// dispatcher, the cluster front-header check) compare against.
    pub fn wire(self) -> u8 {
        match self {
            ArchiveKind::SingleEnd => 0,
            ArchiveKind::Paired => 1,
            ArchiveKind::PairedRef => 2,
            ArchiveKind::ClusterSingle => 3,
            ArchiveKind::SingleRef => 4,
            ArchiveKind::ClusterPaired => 5,
        }
    }

    /// Whether this kind is a cluster (order-drop) archive. The one spelling of
    /// "3 or 5": the dispatcher routes both cluster kinds to one decoder on it, and
    /// the `u8` seams (`read_chunk_layout`, `decode_chunk_range`, the NUMA driver)
    /// ask it through `from_wire` instead of restating the pair.
    pub fn is_cluster(self) -> bool {
        matches!(self, ArchiveKind::ClusterSingle | ArchiveKind::ClusterPaired)
    }

    /// How `-o` is interpreted. Total: cluster needs no escape hatch, because
    /// `ClusterSingle` and `ClusterPaired` are distinct kinds.
    pub fn output_contract(self) -> OutputContract {
        match self {
            ArchiveKind::SingleEnd | ArchiveKind::ClusterSingle | ArchiveKind::SingleRef => {
                OutputContract::Single
            }
            ArchiveKind::Paired | ArchiveKind::PairedRef => OutputContract::Prefix,
            ArchiveKind::ClusterPaired => OutputContract::TwoExact,
        }
    }
}
