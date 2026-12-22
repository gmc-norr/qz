/// Ultra compression: routes through the unified `compress_chunked` pipeline,
/// emitting `UltraBigBlock` (encoding_type=10) archives that are fully
/// bounded-streaming decodable. All reorder machinery (encoding_type 8/9) has
/// been removed; those archives are no longer supported.
use anyhow::Result;
use tracing::info;

#[allow(unused_imports)]
use super::*;

// ── Ultra compression levels ──────────────────────────────────────────────

/// All parameters for one ultra compression level. This is the single source
/// of truth shared by `compress_ultra` (which builds `ChunkedMode::Ultra` from
/// these fields), `fit_blocks` and `estimate_peak_memory`.
#[derive(Debug, Clone, Copy)]
pub(super) struct UltraLevel {
    pub level: u8,
    /// Number of FASTQ records per streaming chunk sent to BSC.
    pub chunk_records: usize,
    /// BSC input block size in mebibytes (controls BWT context window).
    pub bsc_block_mb: usize,
    /// Quality stream sub-block size in records (inner BSC block for qualities).
    pub quality_sub_block: usize,
    /// The most big blocks this level compresses at once, whatever the input. The count a
    /// run actually uses is fitted under `memory_gb` by `fit_blocks`; this only caps it.
    pub max_blocks_in_flight: usize,
    /// The memory figure `--help` gives for the level, in GB of 10^9 bytes. An explicit
    /// `--ultra N` fits its block count under it.
    pub memory_gb: u64,
}

const ULTRA_LEVELS: [UltraLevel; 3] = [
    // Level 1: Fast — smaller chunks and blocks
    UltraLevel {
        level: 1,
        chunk_records: 2_500_000,
        bsc_block_mb: 188,
        quality_sub_block: 250_000,
        max_blocks_in_flight: 6,
        memory_gb: 8,
    },
    // Level 2: Balanced — medium chunks and blocks
    UltraLevel {
        level: 2,
        chunk_records: 3_500_000,
        bsc_block_mb: 375,
        quality_sub_block: 500_000,
        max_blocks_in_flight: 5,
        memory_gb: 12,
    },
    // Level 3: Good compression — large chunks and blocks
    UltraLevel {
        level: 3,
        chunk_records: 5_000_000,
        bsc_block_mb: 750,
        quality_sub_block: 500_000,
        max_blocks_in_flight: 3,
        memory_gb: 17,
    },
];

/// A resolved `--ultra` request, made before any input is read: the level, the most big
/// blocks threads and the level's cap allow, and the memory limit the count is fitted
/// under once the first chunk has been read (`fit_blocks`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct UltraChoice {
    pub level: u8,
    pub max_blocks: usize,
    /// Bytes. The level's `--help` figure for an explicit level, auto's budget for
    /// `--ultra 0`, `u64::MAX` (with `max_blocks` 1) when free memory could not be read.
    pub memory_limit: u64,
}

fn available_memory_bytes() -> Option<u64> {
    let contents = std::fs::read_to_string("/proc/meminfo").ok()?;
    for line in contents.lines() {
        if line.starts_with("MemAvailable:") {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() >= 2 {
                return parts[1].parse::<u64>().ok().map(|kb| kb * 1024);
            }
        }
    }
    None
}

const PER_READ_BYTES: u64 = 1500;
const IO_OVERHEAD: u64 = 2 * 1024 * 1024 * 1024;
const WORKSPACE_FACTOR: u64 = 7;
const GB: u64 = 1_000_000_000;

/// Modelled peak memory, in bytes, of compressing `blocks` big blocks at once when the
/// first chunk holds `chunk_bytes`. Three terms:
///
///   1. the first chunk, which the engine reads whole and holds while it is staged,
///   2. the libsais workspace of every big block in flight, sized with the same
///      `WORKSPACE_FACTOR` the non-ultra worker gate uses in
///      `stream_compress::compress_worker_count`, and
///   3. a fixed I/O allowance.
///
/// It is a model, not a bound. Measured 2026-12-22 on 2,500,000 FASTA reads of 1,200
/// bases at level 1 it was 1% to 8% above the peak (1 / 2 / 3 / 6 blocks: 6.55 / 7.93 /
/// 9.31 / 13.45 GB modelled, 6.17 / 7.53 / 9.23 / 12.46 GB measured). On 150 bp FASTQ it
/// is 1.2 to 1.7 times the peak, because the workers also take quality and header jobs.
/// Details: docs/superpowers/specs/2026-12-21-ultra-multi-block-design.md.
fn peak_estimate(bsc_block_mb: usize, chunk_bytes: u64, blocks: usize) -> u64 {
    let block_workspace = bsc_block_mb as u64 * 1024 * 1024 * WORKSPACE_FACTOR;
    chunk_bytes
        .saturating_add(block_workspace.saturating_mul(blocks.max(1) as u64))
        .saturating_add(IO_OVERHEAD)
}

/// `peak_estimate` before any input is read, for `--ultra 0`'s level selection: it
/// assumes `PER_READ_BYTES` per read. With one block it is the model auto has always
/// used, so auto picks the level it always picked.
///
/// History: an earlier model multiplied by a per-level `compress_window` that DROPPED
/// from 2 to 1 at level 3. That made level 3 estimate as cheap as level 1 and left
/// level 2 unreachable. The count is an ARGUMENT here, never a hidden factor.
fn estimate_peak_memory(level: &UltraLevel, blocks: usize) -> u64 {
    peak_estimate(level.bsc_block_mb, level.chunk_records as u64 * PER_READ_BYTES, blocks)
}

/// The most big blocks threads and the level allow: `threads / 12`, at least 1, at most
/// the level's cap. Each big block runs inside libbsc's OpenMP coder with
/// `BSC_MT_THREADS` (12) threads, so `threads / 12` keeps the OpenMP total near `-t`.
fn max_blocks_for_threads(level: &UltraLevel, threads: usize) -> usize {
    (threads / super::bsc::BSC_MT_THREADS as usize).clamp(1, level.max_blocks_in_flight.max(1))
}

/// How many big blocks one run compresses at once, and the numbers that decided it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct UltraFit {
    pub blocks: usize,
    pub first_chunk_bytes: u64,
    /// `peak_estimate` with `blocks` blocks at once.
    pub estimate: u64,
    pub memory_limit: u64,
    pub max_blocks: usize,
}

impl UltraFit {
    /// True when even one block is modelled over the limit. A count above 1 always fits.
    pub fn over_limit(&self) -> bool {
        self.estimate > self.memory_limit
    }

    /// One line with the count and what decided it; a warning when one block is over.
    pub fn log(&self) {
        let gb = |bytes: u64| bytes as f64 / 1e9;
        let limit = if self.memory_limit == u64::MAX {
            "no memory limit".to_string()
        } else {
            format!("memory limit {:.1} GB", gb(self.memory_limit))
        };
        info!(
            "Ultra: {} big block(s) at once (first chunk {:.2} GB, estimated peak {:.1} GB, \
             {limit}, at most {} by threads and level)",
            self.blocks,
            gb(self.first_chunk_bytes),
            gb(self.estimate),
            self.max_blocks,
        );
        if self.over_limit() {
            tracing::warn!(
                "Ultra: this input is estimated to need {:.1} GB with one big block at a \
                 time, above the memory limit of {:.1} GB (its first chunk alone is {:.2} GB). \
                 Compressing one block at a time. A lower --ultra level, or no --ultra, \
                 needs less memory.",
                gb(self.estimate),
                gb(self.memory_limit),
                gb(self.first_chunk_bytes),
            );
        }
    }
}

/// The largest count in `1..=max_blocks` whose modelled peak fits `memory_limit` for an
/// input whose first chunk holds `first_chunk_bytes`; 1 if none fits. One block always
/// runs: one block at a time is what ultra did before this rule.
pub(super) fn fit_blocks(
    bsc_block_mb: usize,
    max_blocks: usize,
    memory_limit: u64,
    first_chunk_bytes: u64,
) -> UltraFit {
    let max_blocks = max_blocks.max(1);
    let mut blocks = max_blocks;
    while blocks > 1 && peak_estimate(bsc_block_mb, first_chunk_bytes, blocks) > memory_limit {
        blocks -= 1;
    }
    UltraFit {
        blocks,
        first_chunk_bytes,
        estimate: peak_estimate(bsc_block_mb, first_chunk_bytes, blocks),
        memory_limit,
        max_blocks,
    }
}

/// The id, sequence and quality bytes of `records`: what the engine holds for a chunk.
pub(super) fn payload_bytes(records: &[crate::io::FastqRecord]) -> u64 {
    records
        .iter()
        .map(|r| (r.id.len() + r.sequence.len() + r.quality.as_ref().map_or(0, Vec::len)) as u64)
        .sum()
}

/// The fit for a run in `mode` whose first chunk is `first_chunk`. `None` unless ultra.
pub(super) fn fit_for_first_chunk(
    mode: super::compress_impl::ChunkedMode,
    first_chunk: &[crate::io::FastqRecord],
) -> Option<UltraFit> {
    match mode {
        super::compress_impl::ChunkedMode::Ultra { bsc_block_mb, max_blocks, memory_limit, .. } => {
            Some(fit_blocks(bsc_block_mb, max_blocks, memory_limit, payload_bytes(first_chunk)))
        }
        super::compress_impl::ChunkedMode::Default => None,
    }
}

/// Pure core of `auto_select_level`: the highest level whose estimated peak fits
/// `budget` and whose parallelism suits `cores`, with level 1 as the floor.
///
/// Split out from the `/proc/meminfo` probe so the selection policy is testable.
fn select_ultra_level(budget: u64, cores: usize) -> u8 {
    // Cap auto-select at 3. Empirically on 10M-read Illumina WGS, levels 4/5
    // produce identical archives to level 3 but decompress 2-3x slower (larger
    // BSC blocks -> fewer blocks -> less decompress parallelism). Users who want
    // higher levels can opt in explicitly; auto picks the empirical sweet spot.
    let max_level_for_cores: u8 = if cores < 4 {
        1
    } else if cores < 8 {
        2
    } else {
        3
    };

    // Level 1 is the floor: if even it does not fit the budget there is no smaller
    // ultra configuration to fall back to, and `--ultra 0` must still resolve.
    let mut selected = 1u8;
    for level in &ULTRA_LEVELS {
        if level.level <= max_level_for_cores && estimate_peak_memory(level, 1) <= budget {
            selected = level.level;
        }
    }
    selected
}

/// `--ultra 0`: the level, and the memory budget it was chosen under (`None` when free
/// memory could not be read).
fn auto_select_level() -> (u8, Option<u64>) {
    let available = match available_memory_bytes() {
        Some(bytes) => bytes,
        None => {
            info!("Could not detect available memory, defaulting to ultra level 2");
            return (2, None);
        }
    };

    let budget = available * 80 / 100;
    let cores = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(8);

    let selected = select_ultra_level(budget, cores);

    info!(
        "Auto-selected ultra level {} (available: {:.1} GB, budget: {:.1} GB, cores: {})",
        selected,
        available as f64 / 1e9,
        budget as f64 / 1e9,
        cores,
    );

    (selected, Some(budget))
}

/// Pure core of `resolve_ultra_level` for a level already chosen. `auto_budget` is `None`
/// for an explicit level, `Some(Some(bytes))` for `--ultra 0` with a budget, and
/// `Some(None)` for `--ultra 0` when free memory could not be read. Returns the choice
/// and the words the log line uses for the limit.
fn choice_for(level: u8, threads: usize, auto_budget: Option<Option<u64>>) -> (UltraChoice, String) {
    let params = &ULTRA_LEVELS[(level - 1) as usize];
    let by_threads = max_blocks_for_threads(params, threads);
    let (max_blocks, memory_limit, note) = match auto_budget {
        None => (
            by_threads,
            params.memory_gb * GB,
            format!("{} GB, the level's --help figure", params.memory_gb),
        ),
        Some(Some(budget)) => {
            (by_threads, budget, format!("{:.1} GB, 80% of free memory", budget as f64 / 1e9))
        }
        // Free memory unreadable: there is no budget to spend on extra blocks, so auto
        // keeps one block at a time, exactly as before this rule existed.
        Some(None) => (1, u64::MAX, "none (free memory unreadable, so one block at a time)".to_string()),
    };
    (UltraChoice { level, max_blocks, memory_limit }, note)
}

/// Resolve a requested ultra level to a concrete level in `1..=3`, the most big blocks
/// threads and the level allow, and the memory limit the count is fitted under.
///
/// `0` means auto (memory/core-based selection, already capped at 3). Anything
/// outside `0..=3` is rejected — we do NOT clamp, so an explicit out-of-range
/// level surfaces as an error rather than silently coercing.
///
/// `threads` is the size of the global thread pool (`-t`).
pub(super) fn resolve_ultra_level(requested: u8, threads: usize) -> Result<UltraChoice> {
    let (level, auto_budget) = match requested {
        0 => {
            let (level, budget) = auto_select_level();
            (level, Some(budget))
        }
        1..=3 => (requested, None),
        other => anyhow::bail!("--ultra level must be 1, 2, 3, or omitted for auto (got {other})"),
    };
    let (choice, limit_note) = choice_for(level, threads, auto_budget);
    let mt_threads = super::bsc::BSC_MT_THREADS as usize;
    info!(
        "Ultra level {level}: memory limit {limit_note}; at most {} big blocks \
         (threads {threads} / {mt_threads} = {}, level cap {})",
        choice.max_blocks,
        threads / mt_threads,
        ULTRA_LEVELS[(level - 1) as usize].max_blocks_in_flight,
    );
    Ok(choice)
}

/// Ultra compression: looks up the resolved level (1..=3) in `ULTRA_LEVELS`
/// (the single source of truth for all per-level parameters) and routes through
/// the unified `compress_chunked` pipeline, emitting an `UltraBigBlock`
/// (bounded-streamable) archive — no reorder.
pub(super) fn compress_ultra(args: &CompressConfig, choice: UltraChoice) -> Result<()> {
    let params = &ULTRA_LEVELS[(choice.level - 1) as usize]; // level validated to 1..=3 by resolve_ultra_level
    info!(
        "Ultra level {}: chunk_records={}M, bsc_block={}MB, quality_sub_block={}K",
        params.level,
        params.chunk_records / 1_000_000,
        params.bsc_block_mb,
        params.quality_sub_block / 1000,
    );

    // check_cuda_vram is called inside compress_chunked once bsc_block_mb is
    // resolved from the ChunkedMode::Ultra variant — no need to duplicate it here.
    super::compress_impl::compress_chunked(args, ultra_mode(choice))
}

/// Build the `ChunkedMode::Ultra` for a resolved choice from `ULTRA_LEVELS`
/// (the single source of truth).
fn ultra_mode(choice: UltraChoice) -> super::compress_impl::ChunkedMode {
    let params = &ULTRA_LEVELS[(choice.level - 1) as usize];
    super::compress_impl::ChunkedMode::Ultra {
        bsc_block_mb: params.bsc_block_mb,
        chunk_records: params.chunk_records,
        quality_sub_block: params.quality_sub_block,
        max_blocks: choice.max_blocks,
        memory_limit: choice.memory_limit,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The auto-select RAM model must be strictly increasing in level: every level
    /// raises BOTH the chunk size and the BSC block size, so a higher level can never
    /// legitimately need less memory than a lower one. It used to multiply by
    /// `compress_window`, which DECREASES from 2 to 1 at level 3 — that made level 3
    /// (750 MiB blocks) estimate exactly as cheap as level 1 (188 MiB blocks).
    #[test]
    fn estimate_peak_memory_is_strictly_increasing_in_level() {
        let mut prev = 0u64;
        for level in &ULTRA_LEVELS {
            let est = estimate_peak_memory(level, 1);
            assert!(
                est > prev,
                "level {} estimates {est} bytes, not more than the previous level's {prev}",
                level.level
            );
            prev = est;
        }
    }

    /// Auto-select must never step UP a level as the budget shrinks. The old model
    /// did exactly that: in the band that rejected level 2 it still selected level 3.
    #[test]
    fn select_ultra_level_is_monotonic_in_budget() {
        for cores in [2usize, 4, 8, 64] {
            let mut prev = 0u8;
            // Sweep the whole interesting range in 256 MiB steps.
            for step in 0..=128u64 {
                let budget = step * 256 * 1024 * 1024;
                let got = select_ultra_level(budget, cores);
                assert!(
                    got >= prev,
                    "cores={cores}: budget {budget} selected level {got} after a smaller \
                     budget selected {prev}"
                );
                prev = got;
            }
        }
    }

    /// Every level auto-select is allowed to pick must be reachable at SOME budget.
    /// Level 2 was not: its estimate exceeded level 3's, so on >=8 cores the loop
    /// always ran past it to 3.
    #[test]
    fn every_allowed_level_is_reachable() {
        let cores = 64; // max_level_for_cores == 3
        let mut seen = [false; 4];
        for step in 0..=128u64 {
            seen[select_ultra_level(step * 256 * 1024 * 1024, cores) as usize] = true;
        }
        for level in 1..=3usize {
            assert!(seen[level], "level {level} is unreachable from any budget");
        }
    }

    /// A level is picked only when its OWN estimate fits, and the next level up
    /// does not — the property the non-monotonic model violated.
    #[test]
    fn selected_level_fits_and_the_next_does_not() {
        for cores in [4usize, 8, 64] {
            for step in 0..=128u64 {
                let budget = step * 256 * 1024 * 1024;
                let got = select_ultra_level(budget, cores);
                let params = &ULTRA_LEVELS[(got - 1) as usize];
                // Level 1 is the documented floor and may exceed the budget.
                if got > 1 {
                    assert!(
                        estimate_peak_memory(params, 1) <= budget,
                        "cores={cores}: selected level {got} whose estimate exceeds budget {budget}"
                    );
                }
                // The next level up must be out of reach for a REASON: either it
                // does not fit the budget, or the core count caps auto-select below it.
                let core_cap: u8 = if cores < 4 {
                    1
                } else if cores < 8 {
                    2
                } else {
                    3
                };
                if let Some(next) = ULTRA_LEVELS.get(got as usize) {
                    assert!(
                        estimate_peak_memory(next, 1) > budget || next.level > core_cap,
                        "cores={cores}: budget {budget} selected level {got} although level {} also fits",
                        next.level
                    );
                }
            }
        }
    }

    fn level(n: u8) -> &'static UltraLevel {
        &ULTRA_LEVELS[(n - 1) as usize]
    }

    /// The upper bound: threads / 12, at least 1, at most the level's cap (6, 5, 3).
    /// Below 24 threads ultra behaves exactly as it did.
    #[test]
    fn max_blocks_follow_threads_over_twelve_up_to_the_level_cap() {
        // (threads, [level 1, level 2, level 3])
        let table: [(usize, [usize; 3]); 10] = [
            (0, [1, 1, 1]),
            (1, [1, 1, 1]),
            (12, [1, 1, 1]),
            (23, [1, 1, 1]),
            (24, [2, 2, 2]),
            (36, [3, 3, 3]),
            (48, [4, 4, 3]),
            (60, [5, 5, 3]),
            (72, [6, 5, 3]),
            (144, [6, 5, 3]),
        ];
        for (threads, want) in table {
            for l in 1..=3u8 {
                assert_eq!(
                    max_blocks_for_threads(level(l), threads),
                    want[(l - 1) as usize],
                    "threads={threads} level={l}"
                );
            }
        }
    }

    /// With one block the model is the model that existed before this rule, to the
    /// byte, so `--ultra 0` picks the level it always picked.
    /// chunk_records x 1500 + bsc_block_mb MiB x 7 + 2 GiB.
    #[test]
    fn one_block_estimate_is_the_old_model() {
        assert_eq!(estimate_peak_memory(level(1), 1), 7_277_409_664);
        assert_eq!(estimate_peak_memory(level(2), 1), 10_149_995_648);
        assert_eq!(estimate_peak_memory(level(3), 1), 15_152_507_648);
    }

    /// More blocks in flight can never be modelled as cheaper.
    #[test]
    fn estimate_peak_memory_is_strictly_increasing_in_blocks() {
        for level in &ULTRA_LEVELS {
            let mut prev = 0u64;
            for blocks in 1..=level.max_blocks_in_flight {
                let est = estimate_peak_memory(level, blocks);
                assert!(
                    est > prev,
                    "level {} with {blocks} blocks estimates {est}, not more than {prev}",
                    level.level
                );
                prev = est;
            }
        }
    }

    /// The fit at 72 threads for one level's parameters and `--help` figure.
    fn fit_at_72(l: u8, first_chunk_bytes: u64) -> UltraFit {
        let p = level(l);
        fit_blocks(p.bsc_block_mb, max_blocks_for_threads(p, 72), p.memory_gb * GB, first_chunk_bytes)
    }

    /// The worked examples of the spec (Design 2). First-chunk bytes were counted on the
    /// real test files on 2026-12-22.
    #[test]
    fn fit_worked_examples() {
        // 150 bp FASTQ (ERR3239334_1): 3 / 3 / 2 blocks.
        assert_eq!(fit_at_72(1, 902_722_751).blocks, 3);
        assert_eq!(fit_at_72(2, 1_263_847_440).blocks, 3);
        assert_eq!(fit_at_72(3, 1_805_533_938).blocks, 2);
        assert_eq!(fit_at_72(1, 902_722_751).estimate, 7_189_984_447);
        assert_eq!(fit_at_72(2, 1_263_847_440).estimate, 11_668_867_088);
        assert_eq!(fit_at_72(3, 1_805_533_938).estimate, 14_963_065_586);
        // The same file cut to 112 bp, level 2: 3 blocks.
        assert_eq!(fit_at_72(2, 997_847_440).blocks, 3);
        // 2,500,000 FASTA reads of 1,200 bases, one chunk at every level: 2 blocks.
        for l in 1..=3u8 {
            assert_eq!(fit_at_72(l, 3_021_388_890).blocks, 2, "level {l}");
        }
        assert_eq!(fit_at_72(1, 3_021_388_890).estimate, 7_928_724_570);
        // None of these is over its limit.
        assert!(!fit_at_72(1, 3_021_388_890).over_limit());
        // A first chunk too big for even one level-1 block: one block, flagged.
        let long = fit_at_72(1, 5_021_388_890);
        assert_eq!(long.blocks, 1);
        assert_eq!(long.estimate, 8_548_798_554);
        assert!(long.over_limit());
    }

    /// For every level, thread count, first-chunk size and limit: the count stays inside
    /// 1..=upper, a count above 1 fits the limit, the next count up would not fit, and
    /// neither more input bytes nor a smaller limit ever gives more blocks.
    #[test]
    fn fit_is_tight_and_monotonic() {
        for p in &ULTRA_LEVELS {
            for threads in [12usize, 24, 72, 144] {
                let upper = max_blocks_for_threads(p, threads);
                let mut prev_by_chunk = usize::MAX;
                // 0 to 8 GB of first chunk in 500 MB steps.
                for chunk_step in 0..=16u64 {
                    let chunk = chunk_step * 500_000_000;
                    let mut prev_by_limit = 0usize;
                    // 0 to 40 GB of limit in 250 MB steps.
                    for limit_step in 0..=160u64 {
                        let limit = limit_step * 250_000_000;
                        let fit = fit_blocks(p.bsc_block_mb, upper, limit, chunk);
                        let got = fit.blocks;
                        assert!((1..=upper).contains(&got), "level {} got {got} of {upper}", p.level);
                        assert_eq!(fit.estimate, peak_estimate(p.bsc_block_mb, chunk, got));
                        if got > 1 {
                            assert!(fit.estimate <= limit, "level {}: {got} blocks over limit {limit}", p.level);
                            assert!(!fit.over_limit());
                        }
                        if got < upper {
                            assert!(
                                peak_estimate(p.bsc_block_mb, chunk, got + 1) > limit,
                                "level {}: limit {limit} allows {} blocks but {got} were chosen",
                                p.level,
                                got + 1
                            );
                        }
                        assert!(got >= prev_by_limit, "a larger limit gave fewer blocks");
                        prev_by_limit = got;
                    }
                    // At the level's own figure, more input never gives more blocks.
                    let at_figure = fit_blocks(p.bsc_block_mb, upper, p.memory_gb * GB, chunk).blocks;
                    assert!(at_figure <= prev_by_chunk, "more input gave more blocks");
                    prev_by_chunk = at_figure;
                }
            }
        }
    }

    /// The model with the auto-selection chunk size is the model `fit_blocks` uses.
    #[test]
    fn estimate_peak_memory_is_peak_estimate_at_1500_bytes_per_read() {
        for p in &ULTRA_LEVELS {
            for blocks in 1..=p.max_blocks_in_flight {
                assert_eq!(
                    estimate_peak_memory(p, blocks),
                    peak_estimate(p.bsc_block_mb, p.chunk_records as u64 * 1500, blocks)
                );
            }
        }
    }

    #[test]
    fn payload_bytes_counts_id_sequence_and_quality() {
        use crate::io::FastqRecord;
        let records = vec![
            FastqRecord::new(b"@a".to_vec(), b"ACGT".to_vec(), Some(b"IIII".to_vec())),
            FastqRecord::new(b">bb".to_vec(), b"ACGTACGT".to_vec(), None),
        ];
        assert_eq!(payload_bytes(&records), (2 + 4 + 4) + (3 + 8));
        assert_eq!(payload_bytes(&[]), 0);
    }

    /// An explicit level never probes memory: its limit is the `--help` figure and its
    /// upper bound is the thread rule.
    #[test]
    fn explicit_level_resolves_to_its_help_figure_and_thread_rule() {
        assert_eq!(resolve_ultra_level(1, 72).unwrap(), UltraChoice { level: 1, max_blocks: 6, memory_limit: 8 * GB });
        assert_eq!(resolve_ultra_level(2, 72).unwrap(), UltraChoice { level: 2, max_blocks: 5, memory_limit: 12 * GB });
        assert_eq!(resolve_ultra_level(3, 72).unwrap(), UltraChoice { level: 3, max_blocks: 3, memory_limit: 17 * GB });
        assert_eq!(resolve_ultra_level(3, 8).unwrap(), UltraChoice { level: 3, max_blocks: 1, memory_limit: 17 * GB });
        assert!(resolve_ultra_level(4, 72).is_err());
    }

    /// `--ultra 0`: the budget is the limit. Without a readable free-memory figure there
    /// is no budget to spend on extra blocks: one block at a time, and no limit to warn about.
    #[test]
    fn auto_choice_uses_the_budget_or_one_block() {
        let (with_budget, _) = choice_for(2, 72, Some(Some(20 * GB)));
        assert_eq!(with_budget, UltraChoice { level: 2, max_blocks: 5, memory_limit: 20 * GB });
        let (unreadable, _) = choice_for(2, 72, Some(None));
        assert_eq!(unreadable, UltraChoice { level: 2, max_blocks: 1, memory_limit: u64::MAX });
        let fit = fit_blocks(level(2).bsc_block_mb, unreadable.max_blocks, unreadable.memory_limit, 50 * GB);
        assert_eq!(fit.blocks, 1);
        assert!(!fit.over_limit());
    }

    /// `--ultra 0` depends on this machine's free memory, so only the envelope is
    /// checkable here: a real level, an upper bound inside the level's cap, a limit above 0.
    #[test]
    fn auto_resolves_inside_the_rule() {
        let choice = resolve_ultra_level(0, 72).unwrap();
        assert!((1..=3).contains(&choice.level));
        assert!((1..=level(choice.level).max_blocks_in_flight).contains(&choice.max_blocks));
        assert!(choice.memory_limit > 0);
    }
}
