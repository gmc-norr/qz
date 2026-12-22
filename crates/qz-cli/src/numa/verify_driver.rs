//! NUMA verify driver: gate -> spawn pinned `_numa-verify-worker` procs -> FOLD the
//! per-shard digests back into the whole-archive deep-verify CRCs.
//!
//! Unlike the decode driver, a sharded verify writes no output file: each worker
//! returns a 28-byte `(crc, bytes)` digest per mate and the parent splices them with
//! `crc32_combine`. That inverts where the risk lives. In decode, a broken shard plan
//! produces a visibly wrong FASTQ; here it produces a *plausible* 32-bit number, and a
//! CRC is not a set hash -- a gap, an overlap or a reordering all fold cleanly into
//! garbage that looks exactly like a real checksum.
//!
//! Three things therefore guard the fold, and none of them is the plumbing:
//!   1. `ensure_ranges_cover_archive` proves the plan tiles [0, num_chunks) exactly
//!      once, in ascending order, BEFORE a worker runs.
//!   2. Each digest carries a magic + fixed length, so a worker that exits 0 having
//!      written nothing (whose all-zero digest would fold as the identity element) is
//!      an error rather than a silent no-op.
//!   3. The folded byte counts are cross-checked against the archive's OWN per-mate
//!      `ChunkDecodedSizes` table -- an oracle derived at COMPRESS time, independent of
//!      anything the shard plan says.

use crate::numa::gate::{self, WorkerRange};
use crate::numa::runtime::{self, ShardGuard};
use crate::numa::{topology, NumaMode};
use anyhow::Result;
use qz_lib::cli::VerifyConfig;
use qz_lib::compression::{ChunkLayout, VerifyResult};
use std::path::{Path, PathBuf};
use std::process::Command;

/// Only PAIRED REFERENCE archives are sharded: `verify_reference_range` is the sole
/// range-scoped deep-verify seam that exists today. Every other `archive_type` (0, 1,
/// 3, 4, 5) verifies in-process -- correct, just not parallel across processes.
const SHARDABLE_ARCHIVE_TYPE: u8 = 2;

// ---------------------------------------------------------------------------
// Worker result wire format (parent <-> child; NOT a stable external interface)
// ---------------------------------------------------------------------------

/// `magic || crc_r1 || bytes_r1 || crc_r2 || bytes_r2`, little-endian, fixed width.
const RESULT_MAGIC: [u8; 4] = *b"QZVR";
/// 4 magic + (4 crc + 8 bytes) per mate.
pub const RESULT_LEN: usize = 4 + 2 * (4 + 8);

/// Serialise one worker's per-mate digest.
pub fn encode_result(r1: (u32, u64), r2: (u32, u64)) -> [u8; RESULT_LEN] {
    let mut out = [0u8; RESULT_LEN];
    out[0..4].copy_from_slice(&RESULT_MAGIC);
    out[4..8].copy_from_slice(&r1.0.to_le_bytes());
    out[8..16].copy_from_slice(&r1.1.to_le_bytes());
    out[16..20].copy_from_slice(&r2.0.to_le_bytes());
    out[20..28].copy_from_slice(&r2.1.to_le_bytes());
    out
}

/// Parse a worker digest, REJECTING anything that is not exactly one well-formed
/// record. This is load-bearing, not defensive boilerplate: a zero digest over zero
/// bytes is the identity element of `crc32_combine`, so an empty or truncated result
/// file would splice in without changing the running CRC and the whole verify would
/// report a confident, wrong OK.
pub fn decode_result(bytes: &[u8]) -> Result<((u32, u64), (u32, u64))> {
    if bytes.len() != RESULT_LEN {
        anyhow::bail!(
            "expected a {RESULT_LEN}-byte digest, got {} bytes (worker died mid-write?)",
            bytes.len()
        );
    }
    if bytes[0..4] != RESULT_MAGIC {
        anyhow::bail!("bad digest magic (not a verify-worker result file)");
    }
    let u32_at = |o: usize| u32::from_le_bytes(bytes[o..o + 4].try_into().unwrap());
    let u64_at = |o: usize| u64::from_le_bytes(bytes[o..o + 8].try_into().unwrap());
    Ok((
        (u32_at(4), u64_at(8)),
        (u32_at(16), u64_at(20)),
    ))
}

// ---------------------------------------------------------------------------
// Gate
// ---------------------------------------------------------------------------

/// Entry from the CLI Verify arm. Decides in-process vs sharded, runs it, and returns
/// the SAME `VerifyResult` either way -- callers (and users reading the printed CRC)
/// cannot tell which path ran, which is the whole point.
pub fn verify_with_numa(mode: NumaMode, config: &VerifyConfig) -> Result<VerifyResult> {
    let in_process = || qz_lib::compression::verify(config);

    if mode == NumaMode::Off || mode == NumaMode::Fixed(1) {
        return in_process();
    }

    // `--fast` walks per-block CRC32s over the COMPRESSED bytes without reconstructing
    // anything: I/O-bound, already cheap, and it has no range-scoped primitive to shard
    // with. There is no fold here to get wrong because there is no fold.
    if config.fast {
        if matches!(mode, NumaMode::Fixed(_)) {
            eprintln!("note: --fast verify is not NUMA-sharded; verifying in-process");
        }
        return in_process();
    }

    // Mode-sensitive bail: `auto` silently falls back to a correct in-process verify,
    // an explicit `--numa N` errors rather than pretending it sharded.
    let bail_or_fallback = |msg: &str| -> Result<VerifyResult> {
        match mode {
            NumaMode::Fixed(_) => anyhow::bail!("--numa: {msg}"),
            _ => in_process(),
        }
    };

    // TEST HOOK (debug-only): force an N-way shard regardless of topology, children
    // UNPINNED, so spawn/digest/fold is exercisable on a non-NUMA box.
    if let Some(n) = runtime::test_hook("QZ_NUMA_FORCE_WORKERS").and_then(|s| s.parse::<u32>().ok())
        && n >= 2
    {
        let layout = qz_lib::compression::read_chunk_layout(&config.input)?;
        if layout.archive_type == SHARDABLE_ARCHIVE_TYPE
            && layout.shardable
            && layout.num_chunks >= n
        {
            let usable = vec![topology::NumaNode {
                id: 0,
                cpus: (0..config.num_threads.max(1) as u32).collect(),
                mem_available_bytes: u64::MAX,
            }];
            let ranges =
                gate::partition_balanced(&layout.per_chunk_reads, n, &usable, config.num_threads);
            return run_verify_sharded(&ranges, config, &layout, mode);
        }
    }

    let topo = topology::detect();
    let topo = match gate::require_shardable_topology(topo.as_ref(), gate::IoKind::Files) {
        Ok(t) => t,
        Err(msg) => return bail_or_fallback(&msg),
    };

    let layout = match qz_lib::compression::read_chunk_layout(&config.input) {
        Ok(l) => l,
        Err(e) => {
            return match mode {
                NumaMode::Fixed(_) => Err(e),
                _ => in_process(),
            }
        }
    };
    // Archive type is a property of the FILE, not the machine, so an explicit
    // `--numa N` on a non-shardable type is a note rather than an error -- mirroring how
    // the decode driver treats `--cluster` archives. A verify reports the identical
    // checksum either way, so failing a script that runs `qz verify --numa 4` over a
    // mixed set of archives would buy nothing.
    if layout.archive_type != SHARDABLE_ARCHIVE_TYPE {
        if matches!(mode, NumaMode::Fixed(_)) {
            eprintln!(
                "note: only paired-reference archives have a range-scoped deep verify; \
                 verifying in-process"
            );
        }
        return in_process();
    }
    if !layout.shardable {
        return bail_or_fallback("archive is not shardable");
    }

    // Every worker loads the whole reference globals, so the per-node memory bound is
    // the decode bound -- a verify shard's working set is a decode shard's minus the
    // output buffer.
    let worker_peak_rss = qz_lib::compression::decode_peak_rss_bound(
        layout.encoding_type,
        layout.archive_type,
        layout.reference_resident_bytes,
    );
    let usable = match gate::mem_filtered_nodes(
        topo,
        &topology::allowed_cpus(),
        &topology::allowed_mem_nodes(),
        worker_peak_rss,
    ) {
        Ok(u) => u,
        Err(msg) => return bail_or_fallback(&msg),
    };

    // No filesystem check: a sharded verify writes N 28-byte digests and nothing else.
    let workers = match mode {
        NumaMode::Fixed(n) => {
            gate::validate_fixed_workers(n, usable.len(), config.num_threads)?;
            n.min(layout.num_chunks)
        }
        _ => {
            // Same workload floor the decode gate uses: below it, spawn + globals-load
            // per worker costs more than the decode it parallelises.
            let est: u64 = layout.per_chunk_decoded_bytes.iter().copied().sum();
            if est < gate::MIN_WORKLOAD_BYTES {
                return in_process();
            }
            (usable.len() as u32)
                .min(layout.num_chunks)
                .min(config.num_threads.max(1) as u32)
        }
    };
    if workers < 2 {
        return in_process();
    }

    let ranges =
        gate::partition_balanced(&layout.per_chunk_reads, workers, &usable, config.num_threads);
    run_verify_sharded(&ranges, config, &layout, mode)
}

// ---------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------

fn worker_command(
    exe: &Path,
    config: &VerifyConfig,
    r: &WorkerRange,
    wi: usize,
    result: &Path,
) -> Command {
    let mut cmd = Command::new(exe);
    cmd.arg("_numa-verify-worker")
        .arg("--input")
        .arg(&config.input)
        .arg("--chunk-start")
        .arg(r.chunk_start.to_string())
        .arg("--chunk-end")
        .arg(r.chunk_end.to_string())
        .arg("--node")
        .arg(r.node.to_string())
        .arg("--threads")
        .arg(r.threads.to_string())
        .arg("--worker-id")
        .arg(wi.to_string())
        .arg("--result")
        .arg(result);
    runtime::apply_worker_env(
        &mut cmd,
        &["QZ_NUMA_FAIL", "QZ_NUMA_SLOW", "QZ_NUMA_PINFAIL", "QZ_VERIFY_EMPTY_DIGEST"],
    );
    cmd
}

fn run_verify_sharded(
    ranges: &[WorkerRange],
    config: &VerifyConfig,
    layout: &ChunkLayout,
    mode: NumaMode,
) -> Result<VerifyResult> {
    let started = std::time::Instant::now();
    let exe = std::env::current_exe()
        .map_err(|e| anyhow::anyhow!("cannot locate self for re-exec: {e}"))?;

    // Guard 1: the plan must tile the archive exactly once, ascending. Checked BEFORE
    // spawning, because after the fold a bad plan is indistinguishable from a good one.
    gate::ensure_ranges_cover_archive(ranges, &layout.per_chunk_reads, layout.num_reads)?;

    let tmp = tempfile::Builder::new()
        .prefix(".qz_numa_verify_")
        .tempdir_in(&config.working_dir)
        .map_err(|e| {
            anyhow::anyhow!("create NUMA verify temp dir in {:?}: {e}", config.working_dir)
        })?;
    let results: Vec<PathBuf> = (0..ranges.len())
        .map(|wi| tmp.path().join(format!("w{wi}.digest")))
        .collect();

    let mut guard = ShardGuard::with_tmp(tmp);
    for (wi, r) in ranges.iter().enumerate() {
        if runtime::forced_spawn_fail(wi) {
            return Err(anyhow::anyhow!("test hook: forced spawn failure for worker {wi}"));
        }
        let mut cmd = worker_command(&exe, config, r, wi, &results[wi]);
        match cmd.spawn() {
            Ok(child) => guard.children.push(child),
            Err(e) => return Err(anyhow::anyhow!("spawn verify worker {wi}: {e}")),
        }
    }
    runtime::write_spawn_log(guard.children.len());

    let fail_codes = runtime::wait_for_workers(&mut guard.children)?;
    if !fail_codes.is_empty() {
        let pin_failure = fail_codes.contains(&Some(3));
        drop(guard);
        // A pin failure is benign and recoverable under `auto`; anything else is a real
        // failure and must NOT be masked by silently reporting an in-process CRC.
        if pin_failure && mode == NumaMode::Auto {
            return qz_lib::compression::verify(config);
        }
        anyhow::bail!("a NUMA verify worker failed; aborted (no checksum reported)");
    }

    // The fold. `ranges` is ascending and contiguous (guard 1), so folding the digests
    // in slot order is folding them in archive byte order -- which is the only order
    // that reproduces the whole-archive CRC.
    let mut r1 = (0u32, 0u64);
    let mut r2 = (0u32, 0u64);
    for (wi, path) in results.iter().enumerate() {
        let raw = std::fs::read(path)
            .map_err(|e| anyhow::anyhow!("verify worker {wi} produced no digest: {e}"))?;
        // Guard 2: magic + exact length.
        let (a, b) = decode_result(&raw)
            .map_err(|e| anyhow::anyhow!("verify worker {wi} digest: {e}"))?;
        r1 = fold(r1, a, wi, "R1")?;
        r2 = fold(r2, b, wi, "R2")?;
    }
    guard.armed = false;
    drop(guard);

    // Guard 3: an independent, compress-time oracle for total coverage.
    check_against_size_table(layout, r1.1, r2.1)?;

    // Metadata comes from qz-lib's single constructor, so a sharded verify prints
    // exactly what an in-process verify prints.
    Ok(qz_lib::compression::reference_deep_verify_result(
        layout.num_reads,
        r1,
        r2,
        started.elapsed().as_secs_f64(),
    ))
}

/// Splice one shard's digest onto the running one: CRCs combine over the shard's byte
/// LENGTH, byte counts add.
fn fold(acc: (u32, u64), part: (u32, u64), wi: usize, mate: &str) -> Result<(u32, u64)> {
    let bytes = acc
        .1
        .checked_add(part.1)
        .ok_or_else(|| anyhow::anyhow!("{mate} byte total overflowed at worker {wi}"))?;
    Ok((
        qz_lib::compression::crc_combine::crc32_combine(acc.0, part.0, part.1),
        bytes,
    ))
}

/// Cross-check the folded per-mate byte totals against the archive's own
/// `ChunkDecodedSizes` table.
///
/// This is the one check in the whole path that does NOT trust the shard plan: the
/// table was written at compress time from the actual encoded records, so a shard that
/// decoded a short stream (or none) fails here even though its CRC folded perfectly
/// well. Skipped only for archives that predate the table, where there is no oracle to
/// check against -- guards 1 and 2 still apply.
fn check_against_size_table(layout: &ChunkLayout, r1_bytes: u64, r2_bytes: u64) -> Result<()> {
    if layout.decoded_sizes_per_mate.len() != 2 {
        return Ok(());
    }
    for (mate, (name, folded)) in [("R1", r1_bytes), ("R2", r2_bytes)].iter().enumerate() {
        let expected: u64 = layout.decoded_sizes_per_mate[mate].iter().copied().sum();
        if expected != *folded {
            anyhow::bail!(
                "sharded verify covered {folded} {name} bytes but the archive's size table \
                 declares {expected}; the shard plan did not cover the archive exactly once \
                 (the folded CRC would be meaningless)"
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod wire_format_tests {
    use super::*;

    #[test]
    fn a_digest_roundtrips() {
        let raw = encode_result((0xdead_beef, 1 << 40), (0x0000_0001, 7));
        let (a, b) = decode_result(&raw).unwrap();
        assert_eq!(a, (0xdead_beef, 1u64 << 40));
        assert_eq!(b, (1, 7));
    }

    /// The failure this exists for: an all-zero digest is `crc32_combine`'s identity
    /// element, so a worker that wrote nothing would splice in invisibly. Rejecting a
    /// short/absent/foreign file is what turns that into a loud error.
    #[test]
    fn a_truncated_or_empty_or_foreign_digest_is_rejected() {
        assert!(decode_result(&[]).is_err(), "empty digest must be rejected");
        let raw = encode_result((5, 5), (6, 6));
        assert!(
            decode_result(&raw[..RESULT_LEN - 1]).is_err(),
            "truncated digest must be rejected"
        );
        let mut wrong_magic = raw;
        wrong_magic[0] = b'X';
        assert!(
            decode_result(&wrong_magic).is_err(),
            "a file that is not a verify digest must be rejected"
        );
    }

    /// Anti-vacuity for the identity claim above: confirm a zero digest really WOULD
    /// fold as a no-op, so guard 2 is load-bearing rather than decoration.
    #[test]
    fn an_empty_shard_folds_as_the_identity_element() {
        let acc = (0xabcd_1234u32, 900u64);
        assert_eq!(fold(acc, (0, 0), 0, "R1").unwrap(), acc);
    }
}
