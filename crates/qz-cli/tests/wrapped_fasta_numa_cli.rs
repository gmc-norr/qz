//! End-to-end proof that a wrapped FASTA whose width is established in chunk 1
//! survives NUMA direct-write decode.
//!
//! This MUST use FIXED `--numa 2`, never `--numa auto`. Under `auto` a direct-write
//! integrity failure (worker exit 4) falls back to the in-process decode, which
//! ignores the size table entirely, and returns byte-identical output with exit 0
//! (`qz-cli/src/numa/driver.rs:446`). Written with `auto` this test would pass on
//! unfixed code and gate nothing.
//!
//! Fixed mode still needs a real 2-way shard to actually exercise direct-write:
//! without the `QZ_NUMA_FORCE_WORKERS` hook, `--numa 2` only shards on a real
//! multi-node asymmetric-NUMA Linux box (`topology::detect()` requires
//! `nodes.len() >= 2 && max_remote > max_local`, `driver.rs:56-58`) — everywhere
//! else it hits the "no usable NUMA topology" bail and the test fails for a reason
//! that has nothing to do with the size-table bug. The hook forces the shard
//! regardless of topology, and the `QZ_NUMA_SPAWN_LOG` assertion below proves the
//! shard actually happened: `gate.rs:225-226` falls back to `Plan::InProcess` (which
//! also ignores the table) whenever `workers < 2`, so without that assertion a
//! fixture that ever yielded one chunk would decode in-process and still pass green.

use std::process::Command;

fn qz() -> Command {
    Command::new(env!("CARGO_BIN_EXE_qz"))
}

const WRAPPED: &[u8] = b">a\nACG\n>b\nAC\n>c\nACGT\nACGT\nA\n>d\nACGT\nAC\n";

// Debug-only: relies on the `QZ_NUMA_FORCE_WORKERS` decode hook
// (`#[cfg(debug_assertions)]`-gated in driver.rs). Inert under `--release`, so the
// forced shard + spawn-log assertion never fire — skipped in release.
#[cfg_attr(not(debug_assertions), ignore = "forced-shard decode hook is debug-only")]
#[test]
fn wrapped_fasta_with_a_late_width_decodes_under_fixed_numa() {
    let tmp = tempfile::tempdir().unwrap();
    let fa = tmp.path().join("in.fa");
    std::fs::write(&fa, WRAPPED).unwrap();
    let cfg = tmp.path().join("cfg.json");
    std::fs::write(&cfg, br#"{"chunk_records": 2}"#).unwrap();
    let arc = tmp.path().join("out.qz");

    assert!(
        qz().args(["compress", "--fasta", "-i"]).arg(&fa).arg("-o").arg(&arc)
            .arg("-w").arg(tmp.path()).arg("--config").arg(&cfg)
            .env("QZ_NO_BANNER", "1")
            .status().unwrap().success(),
        "compress must succeed"
    );

    // Sequential decode was ALWAYS byte-identical — it never reads the table. Keep it
    // as the reference so a regression that breaks BOTH paths cannot pass by agreeing
    // with itself.
    let seq = tmp.path().join("seq.fa");
    assert!(
        qz().args(["decompress", "-i"]).arg(&arc).arg("-o").arg(&seq)
            .arg("-w").arg(tmp.path()).args(["--numa", "off", "-f"])
            .env("QZ_NO_BANNER", "1")
            .status().unwrap().success(),
        "sequential decode must succeed"
    );
    assert_eq!(std::fs::read(&seq).unwrap(), WRAPPED, "sequential decode must be exact");

    let out = tmp.path().join("numa.fa");
    let spawn_log = tmp.path().join("spawned.txt");
    let o = qz().args(["decompress", "-i"]).arg(&arc).arg("-o").arg(&out)
        .arg("-w").arg(tmp.path()).args(["--numa", "2", "-f"])
        .env("QZ_NO_BANNER", "1")
        .env("QZ_NUMA_FORCE_WORKERS", "2")
        .env("QZ_NUMA_SPAWN_LOG", &spawn_log)
        .output().unwrap();

    assert!(
        o.status.success(),
        "FIXED --numa 2 must succeed; direct-write pre-sizes each region from \
         ChunkDecodedSizes and demands an exact write. stderr: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    // Proves the shard actually happened rather than silently falling back to the
    // table-ignoring in-process decode (see module doc for why that would be a
    // vacuous pass).
    assert_eq!(
        std::fs::read_to_string(&spawn_log).unwrap().trim(),
        "2",
        "wrapped-FASTA decode must actually shard, not fall back in-process"
    );
    assert_eq!(
        std::fs::read(&out).unwrap(),
        WRAPPED,
        "NUMA direct-write output must equal the input byte for byte"
    );
}
