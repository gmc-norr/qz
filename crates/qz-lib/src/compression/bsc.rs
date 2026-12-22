/// FFI bindings to libbsc (Block-Sorting Compressor)
///
/// libbsc is the compression library used by official SPRING.
/// This module provides safe Rust wrappers around the C API.
///
/// Source: https://github.com/IlyaGrebnov/libbsc
use anyhow::{Context, Result};
use flate2::Crc;
use libc::{c_int, c_uchar};
use std::sync::Once;

// OpenMP thread control
unsafe extern "C" {
    fn omp_set_num_threads(num_threads: c_int);
}

// Error codes from libbsc
const LIBBSC_NO_ERROR: c_int = 0;
const _LIBBSC_BAD_PARAMETER: c_int = -1;
const _LIBBSC_NOT_ENOUGH_MEMORY: c_int = -2;
const _LIBBSC_NOT_COMPRESSIBLE: c_int = -3;
const _LIBBSC_NOT_SUPPORTED: c_int = -4;
const _LIBBSC_UNEXPECTED_EOB: c_int = -5;
const _LIBBSC_DATA_CORRUPT: c_int = -6;

// Compression parameters (matching official SPRING defaults)
const LIBBSC_BLOCKSORTER_BWT: c_int = 1; // Use BWT for compatibility
const _LIBBSC_BLOCKSORTER_ST7: c_int = 7; // ST7 is what SPRING uses
const LIBBSC_CODER_QLFC_STATIC: c_int = 1;
const LIBBSC_CODER_QLFC_ADAPTIVE: c_int = 2;

// Features (bitmask)
const LIBBSC_FEATURE_FASTMODE: c_int = 1;
const LIBBSC_FEATURE_MULTITHREADING: c_int = 2;
const LIBBSC_FEATURE_CUDA: c_int = 8;

/// Actual-block floor for libbsc's OpenMP multithreaded BWT.
///
/// libbsc's MT-BWT intermittently produces a corrupt stream — and can crash the
/// process outright — on SMALL, highly repetitive blocks, via a parallel
/// suffix-sort race on near-equal suffixes when the per-thread partitions are
/// tiny. Re-measured 2026-09-03 against the vendored libbsc: a 640 KiB block of
/// byte-identical short reads SIGSEGVs (3/3 attempts), while 320 KiB and every
/// size from 1 MiB to 16 MiB are clean over 20 reps each. The bug is live, not
/// historical.
///
/// 16 MiB is ~25x the largest observed failure (~640 KiB). Every caller that
/// reaches an MT entry point MUST gate on the ACTUAL block length against this
/// constant — the target/configured block size is not a safe proxy, which is
/// precisely the defect fixed in 604fae1.
///
/// See `finding_ultra_mtbsc_degenerate_corruption`.
pub(crate) const MIN_MT_BLOCK_BYTES: usize = 16 * 1024 * 1024;

/// Runtime GPU gate. The GPU BWT is used by default whenever a backend is actually
/// available — either a `--features cuda` build (libcubwt linked in) or the default build
/// with a `libqz_gpu.so` plugin loadable at runtime (see `super::gpu_plugin`). `QZ_GPU=off`
/// (set directly, or by the `--gpu off` CLI flag — which also reaches NUMA worker processes
/// through the inherited environment) forces the CPU BWT path instead.
/// Recognized falsey values: `off`, `0`, `false`. Read once and cached; the CLI sets the env
/// before any compression, so the cache always observes the final value.
pub(crate) fn gpu_enabled() -> bool {
    use std::sync::OnceLock;
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("QZ_GPU").ok().as_deref(),
            Some("off") | Some("0") | Some("false")
        )
    })
}

/// Feature bits for the **encode** direction.
///
/// In a `cuda` build this is just [`cuda_feature`]. In the portable plugin build it is
/// always `0`, because [`super::gpu_plugin`] is decode-only. Passing the CUDA bit here
/// anyway would be actively harmful, not merely useless: libbsc's `bsc_bwt_gpu_encode`
/// takes a process-global `bwt_cuda_lock` and performs a real device allocation for
/// every block *before* calling `libcubwt_bwt` — which our shim declines. That would
/// serialize an otherwise fully parallel compress behind a lock, to do no GPU work.
#[inline]
fn cuda_feature_encode() -> c_int {
    #[cfg(feature = "cuda")]
    {
        cuda_feature()
    }
    #[cfg(not(feature = "cuda"))]
    {
        0
    }
}

/// Feature bits for the **decode** direction, and for `bsc_init`.
///
/// Returns `LIBBSC_FEATURE_CUDA` only when a GPU backend genuinely exists (a `cuda`
/// build, or the plugin loaded and its device probe passed) AND the GPU is enabled at
/// runtime (`QZ_GPU` / `--gpu`); `0` otherwise. Output is byte-identical either way —
/// the gate selects the BWT backend, never the archive bytes.
#[inline]
fn cuda_feature() -> c_int {
    #[cfg(feature = "cuda")]
    {
        // Statically linked libcubwt: the backend always exists in this build.
        if gpu_enabled() {
            LIBBSC_FEATURE_CUDA
        } else {
            0
        }
    }
    #[cfg(not(feature = "cuda"))]
    {
        // Default portable build: the backend exists only if the optional
        // `libqz_gpu.so` plugin was loadable. `gpu_backend_available()` already
        // honors `QZ_GPU=off` (it refuses to load the plugin at all), so this is
        // the single source of truth for "can libbsc use the GPU right now".
        if super::gpu_plugin::gpu_backend_available() {
            LIBBSC_FEATURE_CUDA
        } else {
            0
        }
    }
}

/// True iff a CUDA device is present and its memory is queryable. Used by `--gpu require` to
/// fail loud at startup instead of silently falling back to the CPU BWT. cuda builds only.
#[cfg(feature = "cuda")]
pub fn cuda_device_available() -> bool {
    unsafe extern "C" {
        fn cudaMemGetInfo(free: *mut usize, total: *mut usize) -> c_int;
    }
    let (mut free, mut total) = (0usize, 0usize);
    unsafe { cudaMemGetInfo(&mut free, &mut total) == 0 && free > 0 }
}

/// Whether a GPU BWT backend can actually be used in this process, right now.
///
/// This is the build-agnostic answer the CLIs need for `--gpu require`, and it is
/// deliberately stricter than "was this compiled with GPU support":
/// - `cuda` build: the statically linked libcubwt **and** a queryable device.
/// - portable build: the optional `libqz_gpu.so` plugin loaded **and** its device
///   probe succeeded (see [`super::gpu_plugin`]).
///
/// Both arms honor `QZ_GPU=off`, so `--gpu off` makes this `false` in either build.
pub fn gpu_backend_usable() -> bool {
    #[cfg(feature = "cuda")]
    {
        gpu_enabled() && cuda_device_available()
    }
    #[cfg(not(feature = "cuda"))]
    {
        super::gpu_plugin::gpu_backend_available()
    }
}

/// Whether this build can use the GPU for the **encode** direction (forward BWT).
///
/// `false` in the portable plugin build, which is decode-only by design (see
/// [`super::gpu_plugin`]). The CLIs need this because `--gpu require` on `compress`
/// would otherwise be wrong in both directions there: with a plugin present it would
/// report the guarantee met while 100% of the BWT ran on the CPU, and with no plugin
/// it would hard-fail a compress the GPU was never going to touch.
pub fn gpu_accelerates_encode() -> bool {
    cfg!(feature = "cuda")
}

/// The message `--gpu require` should fail with. The two builds become unusable for
/// different reasons and the operator's fix differs, so the guidance is not shared:
/// a portable build far more often lacks the *plugin* than the hardware.
pub fn gpu_require_error() -> String {
    #[cfg(feature = "cuda")]
    {
        "--gpu require: no usable CUDA device detected (cudaMemGetInfo failed). \
         Omit --gpu require to allow the CPU-BWT fallback."
            .to_string()
    }
    #[cfg(not(feature = "cuda"))]
    {
        use super::gpu_plugin::BackendStatus;
        let searched = match std::env::var("QZ_GPU_PLUGIN") {
            Ok(p) if p.is_empty() => {
                "QZ_GPU_PLUGIN is set to empty, i.e. explicitly no plugin".to_string()
            }
            Ok(p) => format!("QZ_GPU_PLUGIN={p}"),
            Err(_) => "the executable's directory, then the loader search path".to_string(),
        };
        // Naming the ACTUAL failure matters: telling an operator to install a plugin they
        // already have (their GPU is simply busy or absent) sends them down the wrong path.
        match super::gpu_plugin::backend_status() {
            BackendStatus::Ready => "--gpu require: a GPU backend is available.".to_string(),
            BackendStatus::Disabled => "--gpu require: the GPU is disabled by QZ_GPU. Remove \
                 QZ_GPU=off (or --gpu off) to use the GPU."
                .to_string(),
            BackendStatus::NoDevice => {
                "--gpu require: the GPU plugin loaded, but no usable CUDA device answered a \
                 test allocation — no driver, no visible device (CUDA_VISIBLE_DEVICES?), or \
                 the device is out of memory. Omit --gpu require to allow the CPU-BWT fallback."
                    .to_string()
            }
            BackendStatus::NoLibrary => format!(
                "--gpu require: no GPU BWT plugin found. This build loads the GPU at runtime \
                 from an optional plugin: build it with scripts/build-gpu-plugin.sh and place \
                 libqz_gpu.so next to the binary, or point QZ_GPU_PLUGIN at it. (Searched: \
                 {searched}.) Omit --gpu require to allow the CPU-BWT fallback."
            ),
        }
    }
}

/// Query GPU VRAM and warn if it's too small for BWT at the given block size.
/// `max_block_bytes` is the largest single BSC block that will be passed to BWT.
/// libcubwt needs ~20.5× the input length in device memory for forward BWT.
#[cfg(feature = "cuda")]
pub fn check_cuda_vram(max_block_bytes: usize) {
    use tracing::warn;

    // GPU disabled at runtime (`QZ_GPU=off` / `--gpu off`) → CPU BWT, no VRAM concern.
    if !gpu_enabled() {
        return;
    }

    unsafe extern "C" {
        fn cudaMemGetInfo(free: *mut usize, total: *mut usize) -> c_int;
    }

    let mut free: usize = 0;
    let mut total: usize = 0;
    let status = unsafe { cudaMemGetInfo(&mut free, &mut total) };
    if status != 0 {
        warn!(
            "Could not query GPU VRAM (cudaMemGetInfo returned {}). GPU acceleration may fail.",
            status
        );
        return;
    }

    // libcubwt allocates with max_length = n + n/32, then ~20.5× that
    let max_length = max_block_bytes + max_block_bytes / 32;
    let estimated_vram = (max_length as f64 * 20.5) as usize;

    if free < estimated_vram {
        warn!(
            "GPU VRAM may be insufficient: {:.0} MB free, ~{:.0} MB needed for {:.0} MB blocks. \
             BWT will fall back to CPU for large blocks.",
            free as f64 / 1_048_576.0,
            estimated_vram as f64 / 1_048_576.0,
            max_block_bytes as f64 / 1_048_576.0,
        );
    }
}

/// No-op in the portable build, and correctly so: this warning is about the *forward*
/// BWT's ~20.5× device-memory appetite, and the runtime plugin never runs the forward
/// BWT on the GPU (`super::gpu_plugin` is decode-only). The inverse BWT's allocation
/// failing is already handled — libbsc falls back to the CPU per block.
#[cfg(not(feature = "cuda"))]
pub fn check_cuda_vram(_max_block_bytes: usize) {}

// Header size
const LIBBSC_HEADER_SIZE: usize = 28;

// Block size (matching official SPRING: 25 MB blocks for better compression)
pub(super) const BSC_BLOCK_SIZE: usize = 25 * 1024 * 1024; // 25 MB

#[link(name = "libbsc", kind = "static")]
unsafe extern "C" {
    /// Initialize libbsc library
    fn bsc_init(features: c_int) -> c_int;

    /// Compress a memory block
    fn bsc_compress(
        input: *const c_uchar,
        output: *mut c_uchar,
        n: c_int,
        lzp_hash_size: c_int,
        lzp_min_len: c_int,
        block_sorter: c_int,
        coder: c_int,
        features: c_int,
    ) -> c_int;

    /// Get information about compressed block
    fn bsc_block_info(
        block_header: *const c_uchar,
        header_size: c_int,
        p_block_size: *mut c_int,
        p_data_size: *mut c_int,
        features: c_int,
    ) -> c_int;

    /// Decompress a memory block
    fn bsc_decompress(
        input: *const c_uchar,
        input_size: c_int,
        output: *mut c_uchar,
        output_size: c_int,
        features: c_int,
    ) -> c_int;
}

/// Ensure bsc_init is called exactly once.
///
/// Init does NOT include `LIBBSC_FEATURE_MULTITHREADING` — that would pin process-wide
/// OpenMP state and break the project's "rayon owns parallelism" invariant
/// (CLAUDE.md). Per-call enablement on the few MT entry points works without it.
///
/// `cuda_feature()` evaluates to `LIBBSC_FEATURE_CUDA` in two cases: a `cuda` build
/// (libcubwt statically linked), or the default build when the optional
/// `libqz_gpu.so` plugin loaded AND a device probe succeeded (see
/// `super::gpu_plugin`). It is `0` otherwise, so a GPU-less host pays nothing.
///
/// Init and every per-block call read the SAME cached `cuda_feature()`, which is what
/// guarantees libbsc's `bwt_cuda_lock` is initialized (`bsc_bwt_init` only creates it
/// when passed the CUDA bit) before any block can try to take it.
static BSC_INIT: Once = Once::new();
static BSC_INIT_RESULT: std::sync::atomic::AtomicI32 = std::sync::atomic::AtomicI32::new(i32::MIN);

fn ensure_initialized() -> Result<()> {
    BSC_INIT.call_once(|| {
        // The CUDA bit is passed UNCONDITIONALLY here, and deliberately does NOT go
        // through `cuda_feature()`. Two reasons:
        //
        // 1. It is free and it is the safety property: `bsc_bwt_init` uses the bit
        //    ONLY to `omp_init_lock(&bwt_cuda_lock)` (bwt.cpp) — no CUDA call — and
        //    `bsc_st_init` ignores it entirely (st.cpp is compiled without
        //    LIBBSC_CUDA_SUPPORT). Always initializing the lock means no later
        //    per-block call can ever find it uninitialized, whatever the gate says.
        // 2. Routing this through `cuda_feature()` would resolve the GPU plugin at
        //    init — i.e. dlopen + create a CUDA context + probe the device — in EVERY
        //    process, including `compress`, whose encode path can never use the GPU in
        //    the portable build. Measured cost of that mistake: +0.45 s on a 2.95 s
        //    compress (1M reads). Now the plugin is resolved lazily, on first decode.
        let features = LIBBSC_FEATURE_FASTMODE | LIBBSC_FEATURE_CUDA;
        let result = unsafe { bsc_init(features) };
        BSC_INIT_RESULT.store(result, std::sync::atomic::Ordering::SeqCst);
    });
    let result = BSC_INIT_RESULT.load(std::sync::atomic::Ordering::SeqCst);
    if result != LIBBSC_NO_ERROR {
        anyhow::bail!("BSC initialization failed with code {}", result);
    }
    Ok(())
}

/// Max OpenMP threads for BSC-internal multithreading.
///
/// Used only by the `*_mt` entry points below. Each call enables OpenMP and calls
/// `omp_set_num_threads(BSC_MT_THREADS)`; every caller sets this same value. The
/// combined effective parallelism is `(callers in flight) * BSC_MT_THREADS`, and every
/// caller in flight holds a memory-heavy libsais forward-BWT, so the number of callers
/// MUST be bounded. Ultra compress bounds it to `threads / BSC_MT_THREADS`, capped per
/// level and fitted to the input (`ultra::fit_blocks`). Never reach these from an unbounded `par_iter`:
/// past the physical CPU count it is wasted, and it blows up libsais memory.
pub(crate) const BSC_MT_THREADS: c_int = 12;

/// Compress data using BSC (matching official SPRING settings)
/// Official SPRING uses -p flag which disables LZP preprocessing
pub fn compress(data: &[u8]) -> Result<Vec<u8>> {
    compress_with_params(data, 0, 0, LIBBSC_BLOCKSORTER_BWT, LIBBSC_CODER_QLFC_STATIC)
}

/// Compress data with custom parameters
pub fn compress_with_params(
    data: &[u8],
    lzp_hash_size: i32,
    lzp_min_len: i32,
    block_sorter: i32,
    coder: i32,
) -> Result<Vec<u8>> {
    ensure_initialized()?;

    if data.is_empty() {
        return Ok(vec![]);
    }
    if data.len() > c_int::MAX as usize {
        anyhow::bail!(
            "BSC input too large: {} bytes (max {})",
            data.len(),
            c_int::MAX
        );
    }

    // Allocate output buffer (worst case: input size + header)
    let mut output = vec![0u8; data.len() + LIBBSC_HEADER_SIZE + 1024];

    let compressed_size = unsafe {
        bsc_compress(
            data.as_ptr(),
            output.as_mut_ptr(),
            data.len() as c_int,
            lzp_hash_size as c_int,
            lzp_min_len as c_int,
            block_sorter,
            coder,
            LIBBSC_FEATURE_FASTMODE | cuda_feature_encode(),
        )
    };

    if compressed_size < 0 {
        anyhow::bail!(
            "BSC compression failed with error code: {}",
            compressed_size
        );
    }

    output.truncate(compressed_size as usize);
    output.shrink_to_fit();
    Ok(output)
}

/// Compress using adaptive coder (better compression, slightly slower)
pub fn compress_adaptive(data: &[u8]) -> Result<Vec<u8>> {
    compress_with_params(
        data,
        16,
        128,
        LIBBSC_BLOCKSORTER_BWT,
        LIBBSC_CODER_QLFC_ADAPTIVE,
    )
}

/// Compress using adaptive coder without LZP preprocessing.
/// Faster than full adaptive (skips LZP hash table), same QLFC quality.
/// Best for DNA/quality data where LZP doesn't help much (BWT captures patterns).
pub fn compress_adaptive_no_lzp(data: &[u8]) -> Result<Vec<u8>> {
    compress_with_params(
        data,
        0,
        0,
        LIBBSC_BLOCKSORTER_BWT,
        LIBBSC_CODER_QLFC_ADAPTIVE,
    )
}

/// Block-parallel adaptive compression without LZP.
pub fn compress_parallel_adaptive_no_lzp(data: &[u8]) -> Result<Vec<u8>> {
    compress_parallel_with(data, compress_adaptive_no_lzp)
}

/// Compress a flat byte stream into frame-ready record-aligned blocks.
///
/// `record_byte_offsets[i]` is the byte offset where record `i` begins in
/// `data`. The caller MUST append a trailing sentinel `data.len()` entry,
/// so the slice's length is `num_records + 1`. The sentinel makes the
/// "find largest offset ≤ target" search uniform and prevents an off-by-one
/// where the final record always lands in its own extra block.
///
/// The encoder walks targets at `target_block_bytes` strides and, for each
/// target boundary, finds the largest record offset ≤ that target. The block
/// runs `[prev_boundary_record, this_boundary_record)`.
///
/// **Forward-progress rule.** If no record offset > `prev_boundary` is also
/// ≤ the target boundary (i.e., a single record exceeds `target_block_bytes`),
/// the encoder takes the *next* record boundary — yielding an oversize block
/// containing exactly one record — never an empty interior block.
///
/// Returns one tuple per block: `(record_count, compressed_block_bytes)`,
/// where the compressed bytes are the output of `compress_adaptive_no_lzp`
/// on that block's slice of `data` (no per-block frame prefix — callers add the
/// framing).
/// `static_coder` selects libbsc's QLFC entropy coder per block: `true` uses
/// the static coder ([`compress`], no LZP) — faster to encode AND decode at a
/// small ratio cost; `false` uses the adaptive coder ([`compress_adaptive_no_lzp`])
/// — best ratio. The coder is recorded in each block header, so the decoder
/// auto-detects it; archives from either setting decode identically.
pub fn compress_parallel_with_breakpoints(
    data: &[u8],
    record_byte_offsets: &[usize],
    target_block_bytes: usize,
    static_coder: bool,
) -> Result<Vec<(u32, Vec<u8>)>> {
    assert!(target_block_bytes > 0, "target_block_bytes must be > 0");
    if data.is_empty() || record_byte_offsets.len() < 2 {
        return Ok(Vec::new());
    }
    assert_eq!(
        *record_byte_offsets.last().unwrap(),
        data.len(),
        "record_byte_offsets must end with sentinel == data.len()"
    );

    let num_records = record_byte_offsets.len() - 1; // exclude sentinel
    let mut block_record_ends: Vec<usize> = vec![0];
    let mut cur_record = 0usize;

    while cur_record < num_records {
        let cur_byte = record_byte_offsets[cur_record];
        let target_byte = cur_byte + target_block_bytes;
        // Number of offsets in [cur_record..=num_records] that are ≤ target_byte.
        let partition_idx = record_byte_offsets[cur_record..=num_records]
            .partition_point(|&off| off <= target_byte);
        let mut next_record = cur_record + partition_idx.saturating_sub(1);
        if next_record <= cur_record {
            // Forward-progress: single record > target. Emit a one-record
            // oversize block instead of an empty interior one.
            next_record = cur_record + 1;
        }
        next_record = next_record.min(num_records);
        block_record_ends.push(next_record);
        cur_record = next_record;
    }

    use rayon::prelude::*;
    let plans: Vec<(usize, usize, u32)> = block_record_ends
        .windows(2)
        .map(|w| {
            let start_byte = record_byte_offsets[w[0]];
            let end_byte = record_byte_offsets[w[1]];
            (start_byte, end_byte, (w[1] - w[0]) as u32)
        })
        .collect();

    // Ultra emits a few large blocks (target ≥128 MiB), so rayon inter-block
    // parallelism is starved and a single-threaded forward-BWT on each big block
    // dominates. Use libbsc's OpenMP MT path for those. Each `*_mt` call spawns
    // ~BSC_MT_THREADS OpenMP threads and runs a memory-heavy libsais forward-BWT,
    // so we BOUND how many run concurrently to ≈cores/BSC_MT_THREADS: total
    // OpenMP threads stay near the core count and concurrent libsais memory stays
    // bounded — avoiding the oversubscription + memory blowup the `*_mt` docs warn
    // about (an unbounded `par_iter` + MT would do exactly that). Ultra's handful
    // of big blocks still run in parallel; the cap only protects the pathological
    // many-big-blocks case. (The static `--fast` coder keeps the rayon path —
    // there is no static MT entry point.)
    //
    // CORRECTNESS: libbsc's OpenMP MT-BWT intermittently produces a CORRUPT,
    // non-decodable stream on SMALL, highly repetitive (degenerate) blocks — a
    // parallel suffix-sort race on near-equal suffixes when the per-thread
    // partitions are tiny (reproduced at <=640 KiB; >=1 MiB and large blocks are
    // unaffected; single-thread BSC is always correct). The MT regime is selected
    // by the *target* block size, but the *actual* block can be far smaller (e.g.
    // a small input whose whole stream is one tiny block). So we gate MT on the
    // ACTUAL block length and route blocks below `MIN_MT_BLOCK_BYTES` through the
    // reliable single-thread adaptive coder (which is fast for small blocks
    // anyway). See finding_ultra_mtbsc_degenerate_corruption.
    const BIG_BLOCK_MT_THRESHOLD: usize = 128 * 1024 * 1024;
    if !static_coder && target_block_bytes >= BIG_BLOCK_MT_THRESHOLD {
        let cores = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(8);
        let max_concurrent = (cores / BSC_MT_THREADS as usize).max(1);
        let mut out: Vec<(u32, Vec<u8>)> = Vec::with_capacity(plans.len());
        for group in plans.chunks(max_concurrent) {
            // Compress up to `max_concurrent` big blocks at once (each MT-parallel
            // internally), then move to the next group. `chunks` + ordered collect
            // preserve block order. Blocks below MIN_MT_BLOCK_BYTES use the
            // single-thread adaptive coder (correct on degenerate input).
            let group_out: Vec<(u32, Vec<u8>)> = group
                .par_iter()
                .map(|(start, end, record_count)| {
                    let block = &data[*start..*end];
                    let compressed = if block.len() >= MIN_MT_BLOCK_BYTES {
                        compress_adaptive_mt_no_lzp(block)?
                    } else {
                        compress_adaptive_no_lzp(block)?
                    };
                    Ok::<_, anyhow::Error>((*record_count, compressed))
                })
                .collect::<Result<Vec<_>>>()?;
            out.extend(group_out);
        }
        return Ok(out);
    }

    let block_compress: fn(&[u8]) -> Result<Vec<u8>> = if static_coder {
        compress
    } else {
        compress_adaptive_no_lzp
    };

    plans
        .par_iter()
        .map(|(start, end, record_count)| {
            let block = &data[*start..*end];
            let compressed = block_compress(block)?;
            Ok((*record_count, compressed))
        })
        .collect()
}

/// Compress using adaptive coder with BSC-internal multithreading, no LZP.
/// Best for raw DNA streams where LZP adds overhead without helping.
pub fn compress_adaptive_mt_no_lzp(data: &[u8]) -> Result<Vec<u8>> {
    compress_mt_inner(data, 0, 0)
}

fn compress_mt_inner(data: &[u8], lzp_hash_size: i32, lzp_min_len: i32) -> Result<Vec<u8>> {
    ensure_initialized()?;

    if data.is_empty() {
        return Ok(vec![]);
    }
    if data.len() > c_int::MAX as usize {
        anyhow::bail!(
            "BSC input too large: {} bytes (max {})",
            data.len(),
            c_int::MAX
        );
    }

    let mut output = vec![0u8; data.len() + LIBBSC_HEADER_SIZE + 1024];

    let compressed_size = unsafe {
        // Limit OpenMP threads per BSC call (only affects MT path, not default rayon path).
        // Every caller sets the same team size — see the BSC_MT_THREADS doc for the bound.
        omp_set_num_threads(BSC_MT_THREADS);
        bsc_compress(
            data.as_ptr(),
            output.as_mut_ptr(),
            data.len() as c_int,
            lzp_hash_size as c_int,
            lzp_min_len as c_int,
            LIBBSC_BLOCKSORTER_BWT,
            LIBBSC_CODER_QLFC_ADAPTIVE,
            LIBBSC_FEATURE_FASTMODE | LIBBSC_FEATURE_MULTITHREADING | cuda_feature_encode(),
        )
    };

    if compressed_size < 0 {
        anyhow::bail!(
            "BSC compression failed with error code: {}",
            compressed_size
        );
    }

    output.truncate(compressed_size as usize);
    output.shrink_to_fit();
    Ok(output)
}

/// Internal helper: compress data by splitting into blocks and compressing each in parallel.
/// `block_compressor` is called on each block.
///
/// Wire layout (per-block frame):
///   `[num_blocks: u32 LE]`
///   then, per block: `[block_len: u32 LE][record_count: u32 LE][crc32: u32 LE][compressed BSC payload]`
///
/// `record_count` is set to 0 for this entry point — archives produced
/// here are decoded via mmap or buffered-streaming routes that do not consume
/// `record_count` semantically. The frame CRC covers `record_count || payload`
/// (see `write_block_frame_header`), which is consistent with the decoder.
fn compress_parallel_with<F>(data: &[u8], block_compressor: F) -> Result<Vec<u8>>
where
    F: Fn(&[u8]) -> Result<Vec<u8>> + Sync,
{
    use rayon::prelude::*;

    ensure_initialized()?;

    if data.is_empty() {
        return Ok(vec![]);
    }

    // For small data, use single-block compression (no overhead)
    if data.len() <= BSC_BLOCK_SIZE {
        let compressed = block_compressor(data)?;
        // record_count=0: this entry point's archives are decoded via
        // mmap/buffered paths that don't consume record_count.
        let mut output = Vec::with_capacity(4 + BLOCK_FRAME_HEADER_LEN + compressed.len());
        output.extend_from_slice(&1u32.to_le_bytes()); // num_blocks = 1
        write_block_frame_header(&mut output, compressed.len() as u32, 0, &compressed);
        output.extend_from_slice(&compressed);
        return Ok(output);
    }

    // Split into blocks and compress in parallel
    let blocks: Vec<&[u8]> = data.chunks(BSC_BLOCK_SIZE).collect();
    let num_blocks = blocks.len();

    let compressed_blocks: Vec<Vec<u8>> = blocks
        .par_iter()
        .map(|block| block_compressor(block))
        .collect::<Result<Vec<_>>>()?;

    let mut output = Vec::new();
    output.extend_from_slice(&(num_blocks as u32).to_le_bytes());

    for block in compressed_blocks {
        // record_count=0: placeholder for legacy in-memory path (see doc above)
        write_block_frame_header(&mut output, block.len() as u32, 0, &block);
        output.extend_from_slice(&block);
    }

    Ok(output)
}

/// Compress data by splitting into blocks and compressing each in parallel.
///
/// Each block is compressed independently with BSC using rayon's thread pool.
/// Format: [num_blocks: u32][block_compressed_len: u32, block_data]...
/// Falls back to single-block for data smaller than BSC_BLOCK_SIZE.
pub fn compress_parallel(data: &[u8]) -> Result<Vec<u8>> {
    compress_parallel_with(data, compress)
}

/// Compress data by splitting into blocks and compressing each in parallel
/// using the adaptive coder (LZP + adaptive QLFC for better compression).
///
/// Same multi-block format as compress_parallel — decompression is identical.
pub fn compress_parallel_adaptive(data: &[u8]) -> Result<Vec<u8>> {
    compress_parallel_with(data, compress_adaptive)
}

/// Decompress exactly one BSC block — the payload of a single block frame.
///
/// Unlike `decompress_parallel`, this function takes no inner batch loop
/// and allocates no extra blocks beyond what libbsc needs for the single
/// block. It is the building block of the bounded streaming decompressor:
/// the per-stream decompressor thread calls `decompress_one_block` once
/// per block from its `StreamIndex`, then sends the result through a
/// bounded channel to the writer.
///
/// Callers must NOT pass a multi-block stream here — the input must be a
/// single block's payload bytes (no `[num_blocks][block_len]...` framing).
/// Use `decompress_parallel` for buffered multi-block decompression.
pub fn decompress_one_block(data: &[u8], max_block_len: usize) -> Result<Vec<u8>> {
    // Re-uses the existing single-block `decompress_max` helper; the wrapper
    // exists to give the bounded streaming path a stable, intent-revealing
    // entry point separate from `decompress_parallel`'s batched flavor.
    // `max_block_len` is threaded through so callers (e.g. the ultra path)
    // can accept blocks larger than the default 64 MiB cap.
    decompress_max(data, max_block_len)
}

/// Decompress multi-block BSC-compressed data (from `compress_parallel*`).
///
/// Blocks are decompressed in parallel using rayon, then concatenated in order.
/// Wire layout (per-block frame):
///   `[num_blocks: u32 LE]`
///   then, per block: `[block_len: u32 LE][record_count: u32 LE][crc32: u32 LE][BSC payload: block_len bytes]`
///
/// The CRC32 covers `record_count || payload` and is verified **before**
/// invoking libbsc, so disk corruption is reported with a clear "CRC32
/// mismatch" error rather than bubbling through libbsc as a cryptic
/// `block_info failed` or producing silently wrong output.
/// UNBOUNDED decode — for data this process just produced, never for archive bytes.
///
/// No production decode path calls this any more: every archive-facing caller was
/// moved to [`decompress_parallel_max`] with a bound it can justify (an exact
/// fixed-width column size, a recorded byte count, or the per-record encode cap).
/// The remaining callers are benchmarks decoding their own freshly-compressed
/// buffers. Anything reading an archive MUST supply a bound — the block count in a
/// BSC stream is limited only by `payload / 12`, so an unbounded decode lets a tiny
/// crafted input stack 64 MiB blocks into a multi-gigabyte allocation.
pub fn decompress_parallel(data: &[u8]) -> Result<Vec<u8>> {
    decompress_parallel_max(data, usize::MAX)
}

/// Like [`decompress_parallel`], but bails if the cumulative decompressed output
/// would exceed `max_total` bytes. This bounds memory on untrusted input where a
/// BSC "bomb" (tiny compressed payload → huge decompressed output, stacked across
/// many blocks) could otherwise force an unbounded allocation and abort the process.
/// Each block is additionally capped at `min(BSC_MAX_BLOCK_LEN, max_total)`, so no
/// single block can exceed the bound either. The transient peak is the legitimate
/// `max_total` plus at most `threads × per-block cap` of in-flight decode.
pub fn decompress_parallel_max(data: &[u8], max_total: usize) -> Result<Vec<u8>> {
    use rayon::prelude::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    if data.is_empty() {
        return Ok(vec![]);
    }

    if data.len() < 4 {
        anyhow::bail!("BSC parallel: data too small for header");
    }

    let num_blocks = super::read_le_u32(data, 0)? as usize;

    // Up-front DoS bound: every block carries at least the 12-byte frame header, so
    // a count that cannot fit even bare headers into the bytes present is rejected
    // BEFORE `Vec::with_capacity`, and a forged count cannot force a multi-GB
    // allocation. This is the same acceptance rule as `parse_block_frame_prefix`
    // (and `decode_block_payloads`, `read_blocks_into`): an empty frame
    // (`block_len == 0`) is well-framed, and what the codec makes of its payload
    // is that block's answer, reported under `BSC block {idx}` below.
    if num_blocks.saturating_mul(BLOCK_FRAME_HEADER_LEN) > data.len().saturating_sub(4) {
        anyhow::bail!(
            "BSC parallel: num_blocks={} exceeds remaining payload ({} bytes)",
            num_blocks,
            data.len() - 4,
        );
    }

    // First pass: slice each frame out with the one v5 block-frame parser. Bytes
    // after the last frame are ignored, as they always were here: callers hand this
    // decoder exactly one entry's payload, and the trailing-bytes strictness lives
    // in the whole-slice `parse_block_frame` and in `decode_block_payloads`.
    let mut rest = &data[4..];
    let mut blocks: Vec<(&[u8], u32, u32)> = Vec::with_capacity(num_blocks);
    for idx in 0..num_blocks {
        let (frame, tail) = parse_block_frame_prefix(rest)
            .with_context(|| format!("BSC parallel: block {idx}"))?;
        blocks.push((frame.payload, frame.record_count, frame.crc));
        rest = tail;
    }

    // Second pass: verify CRC + decompress each block in parallel, short-circuit on first
    // error. Each block is capped at `min(BSC_MAX_BLOCK_LEN, max_total)` and a shared
    // running total bails as soon as the cumulative decompressed output exceeds
    // `max_total` — bounding a BSC bomb on untrusted input.
    let per_block_cap = super::decompress_impl::BSC_MAX_BLOCK_LEN.min(max_total.max(1));
    let running = AtomicUsize::new(0);
    let decompressed_blocks: Vec<Vec<u8>> = blocks
        .par_iter()
        .enumerate()
        .map(|(idx, (block, record_count, expected_crc))| {
            verify_block_frame_crc(*expected_crc, *record_count, block)
                .with_context(|| format!("BSC block {idx}"))?;
            let out = decompress_max(block, per_block_cap)?;
            let total_after = running
                .fetch_add(out.len(), Ordering::Relaxed)
                .saturating_add(out.len());
            if total_after > max_total {
                anyhow::bail!(
                    "BSC parallel: decompressed output exceeds cap of {max_total} bytes (bomb?)"
                );
            }
            Ok(out)
        })
        .collect::<Result<Vec<_>>>()?;

    let total_size: usize = decompressed_blocks.iter().map(|b| b.len()).sum();
    let mut output = Vec::with_capacity(total_size);
    for block in decompressed_blocks {
        output.extend_from_slice(&block);
    }

    Ok(output)
}

/// Size in bytes of a block frame header: `block_len(4) + record_count(4) + crc32(4)`.
///
/// The one definition of this number IN `qz-lib` — every site that needs the header
/// size (buffer capacity in `compress_impl::write_role_blocks`, offset bounds in the
/// parsers below, the per-block DoS bounds in `reference::backing`) reads it here
/// instead of writing `12` down again. It became the one definition in the final
/// review of the decode-mesh branch; before that, `compression::BLOCK_PREFIX_SIZE`
/// and `reference::backing::V4_BLOCK_HEADER_LEN` were two more `= 12` constants for
/// this same wire fact. Do not reintroduce a local copy.
///
/// `bz-lib` is NOT covered by that claim. `bz-lib::compression::decompress` spells
/// the same 12 out arithmetically, and `bz-lib::compression::compress` hand-writes
/// the same layout field by field rather than calling [`write_block_frame_header`]
/// (its own comment says "layout parity"). This constant is `pub(crate)`, so bz-lib
/// cannot read it without a visibility change. bz both writes and reads its own
/// copy, so it stays self-consistent under a qz-lib layout change — the cost is a
/// maintainer who trusts "the one definition" and misses the sibling crate.
pub(crate) const BLOCK_FRAME_HEADER_LEN: usize = 12;

/// Parsed per-block frame header. Fields match the on-disk layout
/// `[block_len: u32 LE][record_count: u32 LE][crc32: u32 LE]`.
pub struct BlockFrameHeader {
    pub block_len: u32,
    pub record_count: u32,
    /// CRC32 over `record_count || payload`, as written by `write_block_frame_header`.
    pub expected_crc: u32,
}

/// Decode the 12 header bytes. **The only place IN THIS CRATE the field offsets are
/// SLICED** (`[0..4]` / `[4..8]` / `[8..12]`; `bz-lib`'s decompressor slices its own
/// copy of the same three fields): both entry points here route through it —
/// [`read_block_frame_header`] for a `Read`, [`parse_block_frame_prefix`] for a
/// slice — so a layout change lands in one edit. Total, no validation: the callers
/// own the bounds they can check.
///
/// Every frame parser in this crate reaches the field order and widths through
/// those two entry points: [`parse_block_frame`], `streams::decode_block_payloads`
/// and [`decompress_parallel_max`] all walk frames with
/// [`parse_block_frame_prefix`], so there is one acceptance rule for what a valid
/// frame is — a 12-byte empty frame included.
fn decode_block_frame_header(buf: &[u8; BLOCK_FRAME_HEADER_LEN]) -> BlockFrameHeader {
    BlockFrameHeader {
        block_len: u32::from_le_bytes([buf[0], buf[1], buf[2], buf[3]]),
        record_count: u32::from_le_bytes([buf[4], buf[5], buf[6], buf[7]]),
        expected_crc: u32::from_le_bytes([buf[8], buf[9], buf[10], buf[11]]),
    }
}

/// Read a per-block frame header from `reader`. Does NOT read the payload —
/// caller pulls `block_len` bytes after this returns.
pub fn read_block_frame_header<R: std::io::Read>(reader: &mut R) -> Result<BlockFrameHeader> {
    let mut buf = [0u8; BLOCK_FRAME_HEADER_LEN];
    reader.read_exact(&mut buf)?;
    Ok(decode_block_frame_header(&buf))
}

/// Compute the per-block-frame CRC32 over `record_count || payload`.
/// The single source of truth for the frame CRC scope; if the primitive
/// changes, both reader and writer see the change at once.
pub(crate) fn compute_block_frame_crc(record_count: u32, payload: &[u8]) -> u32 {
    let mut crc = Crc::new();
    crc.update(&record_count.to_le_bytes());
    crc.update(payload);
    crc.sum()
}

/// Write a per-block frame header to `out`. The CRC32 is computed over
/// `record_count.to_le_bytes() || payload` — `record_count` is included
/// in the CRC scope so that record-count-only corruption (which would
/// misalign the bounded streaming cursor mid-stream) is caught at the
/// block layer with a clear diagnostic rather than silently producing
/// wrong output. This must match what `verify_block_frame_crc` reads on
/// decode.
pub fn write_block_frame_header(
    out: &mut Vec<u8>,
    block_len: u32,
    record_count: u32,
    payload: &[u8],
) {
    let checksum = compute_block_frame_crc(record_count, payload);
    out.extend_from_slice(&block_len.to_le_bytes());
    out.extend_from_slice(&record_count.to_le_bytes());
    out.extend_from_slice(&checksum.to_le_bytes());
}

/// One parsed v5 block frame, sliced out of a buffer. Together with
/// [`BlockFrameHeader`] this is the only representation of the 12-byte header,
/// and `decode_block_frame_header` is the only place its field offsets appear.
///
/// Layout: `[block_len: u32][record_count: u32][crc32: u32][payload]`, all LE.
///
/// `block_len` is the header field as stored; it always equals `payload.len()`,
/// because both parsers slice the payload out of the buffer using it. Stream
/// walkers need it to apply a per-block size cap before copying the payload,
/// which is why it is carried rather than left implicit.
#[derive(Debug)]
pub(crate) struct BlockFrame<'a> {
    pub block_len: usize,
    pub record_count: u32,
    pub crc: u32,
    pub payload: &'a [u8],
}

/// Parse one frame from the FRONT of `bytes`, returning it and everything that
/// follows it. The block-STREAM form: use it when more frames may follow, as in
/// `streams::decode_block_payloads`.
///
/// Rejects a buffer too short to hold the header (< 12 bytes), and a `block_len`
/// larger than the bytes that actually follow the header.
///
/// A 12-byte frame — `block_len == 0`, empty payload — is **valid** and is
/// accepted. Reference emits exactly that for a chunk with no edits. Do NOT add
/// a "reject degenerate frames" rule here: the `ChunkDecodedSizes` requirement
/// that a table which is present carries at least one ROW is payload semantics
/// and belongs to the size-table reader, which is where the concept "row" exists.
///
/// The bound is computed as `block_len > rest.len()`, never as `12 + block_len`:
/// `block_len` is attacker-controlled, and an unchecked add is the length-field
/// bug class this repo has already shipped and fixed twice.
///
/// Does NOT check the CRC. Callers that want it call `verify_block_frame_crc`,
/// because some callers (the layout reader) verify it and some (a pure size
/// probe) do not.
pub(crate) fn parse_block_frame_prefix(bytes: &[u8]) -> Result<(BlockFrame<'_>, &[u8])> {
    if bytes.len() < BLOCK_FRAME_HEADER_LEN {
        anyhow::bail!(
            "block frame is {} bytes: too short for the {BLOCK_FRAME_HEADER_LEN}-byte header",
            bytes.len()
        );
    }
    let hdr = decode_block_frame_header(bytes[..BLOCK_FRAME_HEADER_LEN].try_into().unwrap());
    let block_len = hdr.block_len as usize;
    let record_count = hdr.record_count;
    let crc = hdr.expected_crc;
    let rest = &bytes[BLOCK_FRAME_HEADER_LEN..];
    if block_len > rest.len() {
        anyhow::bail!(
            "block frame: block_len field {block_len} != actual payload bytes {} \
             (the header is not followed by that many bytes)",
            rest.len()
        );
    }
    let (payload, tail) = rest.split_at(block_len);
    Ok((BlockFrame { block_len, record_count, crc, payload }, tail))
}

/// Parse a buffer that holds EXACTLY one frame: the whole-slice form. Errors if
/// any bytes remain after the frame, so `payload.len()` IS `block_len` and the
/// buffer is fully consumed.
///
/// Defined in terms of [`parse_block_frame_prefix`] so the 12-byte header layout
/// is written down exactly once.
pub(crate) fn parse_block_frame(bytes: &[u8]) -> Result<BlockFrame<'_>> {
    let (frame, tail) = parse_block_frame_prefix(bytes)?;
    if !tail.is_empty() {
        anyhow::bail!(
            "block frame: block_len field {} != actual payload bytes {}",
            frame.block_len,
            // `block_len <= rest.len()` holds here, so this cannot overflow.
            frame.block_len + tail.len()
        );
    }
    Ok(frame)
}

/// Verify a block frame's CRC32. Returns Err with a descriptive message on
/// mismatch so callers can bubble it up with stream/block context.
pub fn verify_block_frame_crc(expected: u32, record_count: u32, payload: &[u8]) -> Result<()> {
    let actual = compute_block_frame_crc(record_count, payload);
    if actual != expected {
        anyhow::bail!(
            "block frame CRC32 mismatch: stored {:08x}, computed {:08x} — archive is corrupted",
            expected,
            actual
        );
    }
    Ok(())
}

/// Decompress BSC-compressed data
pub fn decompress(data: &[u8]) -> Result<Vec<u8>> {
    decompress_with_features(
        data,
        LIBBSC_FEATURE_FASTMODE | cuda_feature(),
        super::decompress_impl::BSC_MAX_BLOCK_LEN,
    )
}

/// Like [`decompress`], but permits blocks up to `max_block_len` decompressed
/// bytes. Used by the `--ultra` path, whose blocks legitimately exceed the
/// default [`BSC_MAX_BLOCK_LEN`] cap (see [`BSC_MAX_BLOCK_LEN_ULTRA`]).
///
/// [`BSC_MAX_BLOCK_LEN`]: super::decompress_impl::BSC_MAX_BLOCK_LEN
/// [`BSC_MAX_BLOCK_LEN_ULTRA`]: super::decompress_impl::BSC_MAX_BLOCK_LEN_ULTRA
pub fn decompress_max(data: &[u8], max_block_len: usize) -> Result<Vec<u8>> {
    decompress_with_features(
        data,
        LIBBSC_FEATURE_FASTMODE | cuda_feature(),
        max_block_len,
    )
}

/// Decompress with BSC-internal multithreading (OpenMP parallel inverse BWT),
/// permitting blocks up to `max_block_len` decompressed bytes (for the `--ultra`
/// path's large blocks).
pub fn decompress_mt_max(data: &[u8], max_block_len: usize) -> Result<Vec<u8>> {
    unsafe {
        omp_set_num_threads(BSC_MT_THREADS);
    }
    decompress_with_features(
        data,
        LIBBSC_FEATURE_FASTMODE | LIBBSC_FEATURE_MULTITHREADING | cuda_feature(),
        max_block_len,
    )
}

fn decompress_with_features(data: &[u8], features: c_int, max_block_len: usize) -> Result<Vec<u8>> {
    ensure_initialized()?;

    if data.is_empty() {
        return Ok(vec![]);
    }

    if data.len() < LIBBSC_HEADER_SIZE {
        anyhow::bail!(
            "BSC: compressed data too small (need at least {} bytes for header)",
            LIBBSC_HEADER_SIZE
        );
    }
    if data.len() > c_int::MAX as usize {
        anyhow::bail!(
            "BSC compressed block too large: {} bytes (max {})",
            data.len(),
            c_int::MAX
        );
    }

    let mut block_size: c_int = 0;
    let mut data_size: c_int = 0;

    let info_result = unsafe {
        bsc_block_info(
            data.as_ptr(),
            data.len() as c_int,
            &mut block_size,
            &mut data_size,
            features,
        )
    };

    if info_result != LIBBSC_NO_ERROR {
        anyhow::bail!("BSC block_info failed with error code: {}", info_result);
    }

    if data_size <= 0 {
        anyhow::bail!("BSC: invalid decompressed size: {}", data_size);
    }

    // Bound the allocation against the caller's per-block maximum so a corrupt
    // block header reporting a huge `data_size` can't drive a multi-GB zero-fill
    // (× rayon workers) — an OOM-amplification DoS. The default/bounded path
    // passes `BSC_MAX_BLOCK_LEN` (25 MB blocks); the `--ultra` path passes the
    // larger `BSC_MAX_BLOCK_LEN_ULTRA` for its big-block `UltraBigBlock` archives.
    if data_size as usize > max_block_len {
        anyhow::bail!(
            "BSC: decompressed block size {} exceeds maximum {} (corrupt header)",
            data_size,
            max_block_len
        );
    }

    let mut output = vec![0u8; data_size as usize];

    let decompress_result = unsafe {
        bsc_decompress(
            data.as_ptr(),
            data.len() as c_int,
            output.as_mut_ptr(),
            data_size,
            features,
        )
    };

    if decompress_result != LIBBSC_NO_ERROR {
        anyhow::bail!(
            "BSC decompression failed with error code: {}",
            decompress_result
        );
    }

    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_roundtrip_simple() {
        let data = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
        let compressed = compress(data).unwrap();
        let decompressed = decompress(&compressed).unwrap();
        assert_eq!(data.as_slice(), decompressed.as_slice());
    }

    #[test]
    fn test_decompress_parallel_max_caps_output() {
        // A highly compressible stream: tiny compressed, larger decompressed — the
        // shape an untrusted "bomb" exploits. The cap must reject when it is below the
        // real output size, and roundtrip cleanly when it is at/above.
        let data = vec![b'A'; 200_000];
        let compressed = compress_parallel(&data).unwrap();
        assert!(
            compressed.len() < data.len(),
            "expected real compression for this test"
        );

        // Cap >= output: full roundtrip.
        let ok = decompress_parallel_max(&compressed, data.len()).unwrap();
        assert_eq!(ok, data, "cap >= output must decode losslessly");

        // Cap below the real output: must bail (no unbounded allocation), not panic.
        // Either the per-block cap (`decompress_max`) or the cumulative cap fires,
        // depending on block layout; both bound the output. The property under test is
        // that it returns Err cleanly.
        let err = decompress_parallel_max(&compressed, data.len() - 1).unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("exceeds cap") || msg.contains("exceeds maximum"),
            "expected a cap rejection, got: {err}"
        );

        // The unbounded wrapper still decodes (backward-compatible).
        assert_eq!(decompress_parallel(&compressed).unwrap(), data);
    }

    #[test]
    fn test_roundtrip_genomic() {
        let data = b"ACGTACGTNNNACGTACGTACGTACGTNNACGTACGTACGTACGTACGT\
                      ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let compressed = compress(data).unwrap();
        let decompressed = decompress(&compressed).unwrap();
        assert_eq!(data.as_slice(), decompressed.as_slice());
    }

    #[test]
    fn test_roundtrip_quality() {
        let data = b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\
                      HHHHHHHHHHGGGGGGGGFFFFFFFFFFEEEEEEEEDDDDDDDDDCCCCCCC";
        let compressed = compress(data).unwrap();
        let decompressed = decompress(&compressed).unwrap();
        assert_eq!(data.as_slice(), decompressed.as_slice());
    }

    #[test]
    fn test_compression_ratio() {
        // Repetitive data should compress well
        let data = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let compressed = compress(data).unwrap();
        println!(
            "Original: {} bytes, Compressed: {} bytes, Ratio: {:.2}x",
            data.len(),
            compressed.len(),
            data.len() as f64 / compressed.len() as f64
        );
        assert!(compressed.len() < data.len());
    }

    #[test]
    fn test_empty_data() {
        let data = b"";
        let compressed = compress(data).unwrap();
        assert_eq!(compressed.len(), 0);
        let decompressed = decompress(&compressed).unwrap();
        assert_eq!(decompressed.len(), 0);
    }

    #[test]
    fn test_adaptive_coder() {
        let data = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let compressed_static = compress(data).unwrap();
        let compressed_adaptive = compress_adaptive(data).unwrap();

        // Both should decompress correctly
        let decompressed = decompress(&compressed_adaptive).unwrap();
        assert_eq!(data.as_slice(), decompressed.as_slice());

        println!(
            "Static coder: {} bytes, Adaptive coder: {} bytes",
            compressed_static.len(),
            compressed_adaptive.len()
        );
    }

    #[test]
    fn test_block_framing_roundtrip() {
        // Build a synthetic single-block stream and round-trip it through
        // the frame helpers. The CRC must cover `record_count || payload`, so
        // a flipped bit in record_count is caught at the block layer.
        let payload = b"hello world".to_vec();
        let record_count: u32 = 7;
        let mut buf = Vec::new();
        super::write_block_frame_header(&mut buf, payload.len() as u32, record_count, &payload);
        buf.extend_from_slice(&payload);

        // Re-read using the parser; assert exact fields.
        let mut cursor = std::io::Cursor::new(&buf);
        let hdr = super::read_block_frame_header(&mut cursor).expect("read frame header");
        assert_eq!(hdr.block_len, payload.len() as u32);
        assert_eq!(hdr.record_count, record_count);

        let mut read_payload = vec![0u8; hdr.block_len as usize];
        use std::io::Read;
        cursor.read_exact(&mut read_payload).expect("read payload");
        assert_eq!(read_payload, payload);

        // CRC verification on the same (record_count, payload) tuple returns Ok.
        super::verify_block_frame_crc(hdr.expected_crc, record_count, &payload).expect("crc ok");

        // Flip a byte in record_count and verify the CRC fails.
        let mut tampered = buf.clone();
        // Buffer layout: [block_len:4][record_count:4][crc:4][payload].
        // record_count byte 0 is at offset 4.
        // Sanity-check the layout comment: block_len occupies bytes 0..4,
        // so byte 4 is the low byte of record_count.
        assert_eq!(tampered[4], (record_count & 0xff) as u8);
        tampered[4] ^= 0x01;
        let mut cursor2 = std::io::Cursor::new(&tampered);
        let hdr2 = super::read_block_frame_header(&mut cursor2).unwrap();
        let mut p2 = vec![0u8; hdr2.block_len as usize];
        cursor2.read_exact(&mut p2).unwrap();
        let err =
            super::verify_block_frame_crc(hdr2.expected_crc, hdr2.record_count, &p2).unwrap_err();
        assert!(format!("{err}").contains("CRC32 mismatch"));
    }

    #[test]
    fn test_decompress_one_block_no_batching() {
        // Compress a small input through compress_adaptive_no_lzp (single-block path),
        // then assert decompress_one_block returns the original.
        let original = b"ACGTACGTACGTACGTACGTACGTACGTACGT".repeat(1000);
        let compressed = super::compress_adaptive_no_lzp(&original).expect("compress");
        let decompressed = super::decompress_one_block(
            &compressed,
            super::super::decompress_impl::BSC_MAX_BLOCK_LEN,
        )
        .expect("decompress_one_block");
        assert_eq!(decompressed, original);
    }

    #[test]
    fn test_compress_with_breakpoints_record_aligned_blocks() {
        // Build a stream of 1000 varint-prefixed records, each ~100 bytes.
        let mut data: Vec<u8> = Vec::new();
        let mut record_offsets: Vec<usize> = Vec::new();
        for i in 0..1000 {
            record_offsets.push(data.len());
            let payload = format!("record_{i:04}_").repeat(7); // ~100 bytes
            data.push(payload.len() as u8); // varint length (single byte, len < 128)
            data.extend_from_slice(payload.as_bytes());
        }
        record_offsets.push(data.len()); // sentinel
        let target = data.len() / 10; // force ~10 blocks
        let blocks =
            super::compress_parallel_with_breakpoints(&data, &record_offsets, target, false)
                .expect("compress_with_breakpoints");

        // Sum of record_counts must equal total records (1000).
        let total_records: u32 = blocks.iter().map(|(rc, _)| rc).sum();
        assert_eq!(total_records, 1000, "sum of record_counts mismatches");

        // Round-trip: decompress each block and concatenate; bytes match the input.
        let mut reconstructed = Vec::new();
        for (_, compressed) in &blocks {
            reconstructed.extend_from_slice(
                &super::decompress_one_block(
                    compressed,
                    super::super::decompress_impl::BSC_MAX_BLOCK_LEN,
                )
                .unwrap(),
            );
        }
        assert_eq!(
            reconstructed, data,
            "compressed/decompressed round-trip differs"
        );

        // No block (interior or trailing) should have record_count == 0.
        for (i, (rc, _)) in blocks.iter().enumerate() {
            assert!(
                *rc > 0,
                "block {i} has record_count=0 (interior or trailing)"
            );
        }
    }

    #[test]
    fn test_compress_with_breakpoints_oversized_record_takes_next_boundary() {
        // One record exceeds target_block_bytes. Forward-progress rule says it
        // lands in its own block (size > target), not in an empty interior block.
        let huge_record: Vec<u8> = vec![b'X'; 1_000_000];
        let mut data = Vec::new();
        let mut record_offsets = Vec::new();

        // Record 0: small (50 bytes).
        record_offsets.push(data.len());
        data.push(50);
        data.extend_from_slice(&[b'a'; 50]);

        // Record 1: 1 MB.
        record_offsets.push(data.len());
        let mut v = 1_000_000usize;
        while v >= 0x80 {
            data.push(((v & 0x7F) | 0x80) as u8);
            v >>= 7;
        }
        data.push(v as u8);
        data.extend_from_slice(&huge_record);

        // Record 2: small (50 bytes).
        record_offsets.push(data.len());
        data.push(50);
        data.extend_from_slice(&[b'b'; 50]);
        record_offsets.push(data.len()); // sentinel

        let blocks =
            super::compress_parallel_with_breakpoints(&data, &record_offsets, 1024, false).unwrap();
        let total_records: u32 = blocks.iter().map(|(rc, _)| rc).sum();
        assert_eq!(
            total_records, 3,
            "expected 3 records total, got {total_records}"
        );
    }

    #[test]
    fn test_compress_with_breakpoints_sentinel_only_returns_empty() {
        // num_records == 0 (sentinel only). Function must return Ok(Vec::new()),
        // not crash, not produce a phantom empty block.
        let blocks = super::compress_parallel_with_breakpoints(&[], &[0], 1024, false).unwrap();
        assert!(
            blocks.is_empty(),
            "sentinel-only input must produce zero blocks"
        );
    }

    #[test]
    fn test_compress_with_breakpoints_static_coder_roundtrips() {
        // The static-QLFC coder (static_coder=true) must produce blocks that
        // decode byte-exact, just like the adaptive coder. The block header
        // records the coder so the decoder auto-detects it.
        let mut data: Vec<u8> = Vec::new();
        let mut record_offsets: Vec<usize> = Vec::new();
        for i in 0..1000 {
            record_offsets.push(data.len());
            let payload = format!("record_{i:04}_").repeat(7);
            data.push(payload.len() as u8);
            data.extend_from_slice(payload.as_bytes());
        }
        record_offsets.push(data.len());
        let target = data.len() / 10;

        let blocks =
            super::compress_parallel_with_breakpoints(&data, &record_offsets, target, true)
                .unwrap();
        let mut reconstructed = Vec::new();
        for (_, compressed) in &blocks {
            reconstructed.extend_from_slice(
                &super::decompress_one_block(
                    compressed,
                    super::super::decompress_impl::BSC_MAX_BLOCK_LEN,
                )
                .unwrap(),
            );
        }
        assert_eq!(reconstructed, data, "static-coder round-trip differs");
    }

    #[test]
    fn decompress_one_block_respects_ultra_cap() {
        // ~70 MiB of compressible data → one block whose decompressed size > 64 MiB.
        let raw = vec![b'A'; 70 * 1024 * 1024];
        let compressed = compress_adaptive_mt_no_lzp(&raw).unwrap();
        // Default cap (64 MiB + 4 KiB margin) rejects it.
        assert!(
            decompress_one_block(
                &compressed,
                super::super::decompress_impl::BSC_MAX_BLOCK_LEN
            )
            .is_err()
        );
        // Ultra cap (768 MiB) accepts it and round-trips.
        let out = decompress_one_block(
            &compressed,
            super::super::decompress_impl::BSC_MAX_BLOCK_LEN_ULTRA,
        )
        .unwrap();
        assert_eq!(out, raw);
    }

    /// `decompress_parallel_max` judges framing by the same rule as
    /// `parse_block_frame_prefix`: a stream of N empty frames (`block_len == 0`,
    /// 12 bytes each, valid CRC) is well-FRAMED, so the up-front block-count bound
    /// must not reject it. What the codec then makes of an empty payload is a
    /// codec answer about that block, not a framing verdict, and it must be
    /// reported as such (or succeed) — never as "num_blocks exceeds remaining
    /// payload", the wording of a bound that assumed a byte of payload per block.
    #[test]
    fn decompress_parallel_max_frames_empty_blocks_by_the_shared_rule() {
        for n in [1u32, 3] {
            let mut data = Vec::new();
            data.extend_from_slice(&n.to_le_bytes());
            for _ in 0..n {
                super::write_block_frame_header(&mut data, 0, 0, &[]);
            }
            assert_eq!(data.len(), 4 + 12 * n as usize);
            match super::decompress_parallel_max(&data, 1 << 20) {
                Ok(out) => assert!(out.is_empty(), "n={n}: empty blocks decode to nothing"),
                Err(e) => {
                    let msg = format!("{e:#}");
                    assert!(
                        !msg.contains("exceeds remaining payload"),
                        "n={n}: an all-empty stream is well-framed; got the count bound: {msg}"
                    );
                    assert!(
                        msg.contains("BSC block 0"),
                        "n={n}: a codec refusal must name the block; got: {msg}"
                    );
                }
            }
        }
    }

    /// The DoS bound survives the migration: a block count that cannot fit even
    /// bare 12-byte headers into the bytes present is still rejected up front,
    /// before any per-block allocation.
    #[test]
    fn decompress_parallel_max_still_bounds_the_block_count_by_the_header_size() {
        let mut data = Vec::new();
        data.extend_from_slice(&u32::MAX.to_le_bytes());
        data.extend_from_slice(&[0u8; 24]); // room for exactly two headers
        let err = super::decompress_parallel_max(&data, 1 << 20).expect_err("must reject");
        let msg = format!("{err:#}");
        assert!(msg.contains("exceeds remaining payload"), "got: {msg}");
    }

    #[test]
    fn parse_block_frame_rejects_a_frame_too_short_for_its_header() {
        for len in [0usize, 1, 11] {
            let bytes = vec![0u8; len];
            let err = super::parse_block_frame(&bytes)
                .expect_err(&format!("{len} bytes cannot hold a 12-byte header"));
            let msg = format!("{err:#}");
            assert!(msg.contains("12"), "message must name the header size: {msg}");
        }
    }

    /// A 12-byte frame is VALID: `block_len == 0`, empty payload.
    ///
    /// Reference emits exactly this for a chunk with no edits (EditPos/EditBase).
    /// Rejecting it here — generalising the ChunkDecodedSizes "at least one row"
    /// rule from dbdef2c into the frame parser — would reject valid archives.
    /// The row rule is payload SEMANTICS and belongs to the size-table reader.
    #[test]
    fn parse_block_frame_accepts_an_empty_frame() {
        let mut bytes = Vec::new();
        super::write_block_frame_header(&mut bytes, 0, 0, &[]);
        assert_eq!(bytes.len(), 12, "an empty frame is exactly the header");
        let f = super::parse_block_frame(&bytes).expect("an empty frame is valid framing");
        assert_eq!(f.block_len, 0);
        assert_eq!(f.record_count, 0);
        assert!(f.payload.is_empty());
        super::verify_block_frame_crc(f.crc, f.record_count, f.payload)
            .expect("an empty frame's CRC is computable and correct");
    }

    #[test]
    fn parse_block_frame_rejects_block_len_disagreeing_with_the_payload() {
        let payload = b"hello world";
        let mut bytes = Vec::new();
        // Declare 99 bytes but supply 11.
        super::write_block_frame_header(&mut bytes, 99, 3, payload);
        bytes.extend_from_slice(payload);
        let err = super::parse_block_frame(&bytes).expect_err("block_len must match the payload");
        let msg = format!("{err:#}");
        assert!(msg.contains("99"), "message must name the declared length: {msg}");
        assert!(msg.contains("11"), "message must name the actual length: {msg}");
    }

    #[test]
    fn parse_block_frame_round_trips_a_well_formed_frame() {
        let payload = b"some compressed bytes";
        let mut bytes = Vec::new();
        super::write_block_frame_header(&mut bytes, payload.len() as u32, 42, payload);
        bytes.extend_from_slice(payload);
        let f = super::parse_block_frame(&bytes).expect("well-formed");
        assert_eq!(f.record_count, 42);
        assert_eq!(f.block_len, payload.len());
        assert_eq!(f.payload, payload);
        super::verify_block_frame_crc(f.crc, f.record_count, f.payload).expect("CRC");
    }

    /// The stream form walks frame-by-frame and hands back the remainder, which is
    /// what lets `streams::decode_block_payloads` use the shared parser instead of
    /// decoding the 12-byte header itself.
    #[test]
    fn parse_block_frame_prefix_walks_a_multi_frame_stream() {
        let a = b"first block bytes";
        let b = b"second";
        let mut bytes = Vec::new();
        super::write_block_frame_header(&mut bytes, a.len() as u32, 7, a);
        bytes.extend_from_slice(a);
        super::write_block_frame_header(&mut bytes, b.len() as u32, 9, b);
        bytes.extend_from_slice(b);

        let (f1, rest) = super::parse_block_frame_prefix(&bytes).expect("frame 1");
        assert_eq!(f1.record_count, 7);
        assert_eq!(f1.block_len, a.len());
        assert_eq!(f1.payload, a);
        super::verify_block_frame_crc(f1.crc, f1.record_count, f1.payload).expect("CRC 1");

        let (f2, tail) = super::parse_block_frame_prefix(rest).expect("frame 2");
        assert_eq!(f2.record_count, 9);
        assert_eq!(f2.block_len, b.len());
        assert_eq!(f2.payload, b);
        super::verify_block_frame_crc(f2.crc, f2.record_count, f2.payload).expect("CRC 2");
        assert!(tail.is_empty(), "the stream is exactly two frames");

        // The whole-slice form refuses the same buffer: it holds TWO frames.
        let err = super::parse_block_frame(&bytes).expect_err("two frames is not one frame");
        let msg = format!("{err:#}");
        assert!(msg.contains("actual payload bytes"), "unexpected: {msg}");
    }

    /// The empty frame reference emits for a zero-edit chunk must survive the
    /// stream form too — that is the form the reference edit streams travel.
    #[test]
    fn parse_block_frame_prefix_accepts_an_empty_frame() {
        let mut bytes = Vec::new();
        super::write_block_frame_header(&mut bytes, 0, 0, &[]);
        let trailer = b"a following frame's bytes would start here";
        bytes.extend_from_slice(trailer);
        let (f, rest) = super::parse_block_frame_prefix(&bytes).expect("an empty frame is valid");
        assert_eq!(f.block_len, 0);
        assert_eq!(f.record_count, 0);
        assert!(f.payload.is_empty());
        assert_eq!(rest, trailer, "an empty frame consumes exactly its 12 header bytes");
        super::verify_block_frame_crc(f.crc, f.record_count, f.payload)
            .expect("an empty frame's CRC is computable and correct");
    }

    /// `block_len` is attacker-controlled. A near-`u32::MAX` value on a short
    /// buffer must return Err, not panic and not wrap: the bound is computed
    /// against the REMAINING bytes, never as `12 + block_len`.
    #[test]
    fn parse_block_frame_prefix_rejects_block_len_beyond_the_buffer_without_overflow() {
        for declared in [u32::MAX, u32::MAX - 11, 0x8000_0000u32, 13] {
            let mut bytes = Vec::new();
            bytes.extend_from_slice(&declared.to_le_bytes());
            bytes.extend_from_slice(&1u32.to_le_bytes());
            bytes.extend_from_slice(&0u32.to_le_bytes());
            bytes.extend_from_slice(b"xyz"); // only 3 payload bytes follow
            let err = super::parse_block_frame_prefix(&bytes)
                .expect_err(&format!("block_len {declared} exceeds the 3 bytes present"));
            let msg = format!("{err:#}");
            assert!(msg.contains('3'), "message must name the bytes present: {msg}");
        }
    }
}
