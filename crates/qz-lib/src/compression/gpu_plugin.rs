//! Runtime-loadable GPU BWT backend — one portable binary, optional GPU.
//!
//! # Why this exists
//!
//! Linking the CUDA runtime makes a binary **unstartable** on a host without CUDA
//! (`libcudart.so.N => not found` at process load). A `--features cuda` build is
//! therefore not distributable as the default artifact, which is what kept the
//! measured ~15% GPU decode win opt-in.
//!
//! # How it works
//!
//! `libbsc`'s `bwt.cpp` reaches the GPU exclusively through the five `libcubwt_*`
//! functions declared in `libcubwt.cuh`. That header is pure C declarations (it
//! includes only `<stdint.h>`), so `bwt.cpp` compiles with a plain C++ compiler and
//! **no CUDA toolkit** — see `build.rs`. This module then *interposes* those five
//! symbols: each is a `#[no_mangle] extern "C"` function that forwards to an
//! optional `libqz_gpu.so` opened with `dlopen` on first use.
//!
//! When no plugin is present every shim returns `LIBCUBWT_GPU_NOT_SUPPORTED`, and
//! libbsc's existing logic does the rest — `bsc_bwt_gpu_decode` yields a non-zero
//! result and `bsc_bwt_decode` falls through to the CPU inverse BWT. The fallback is
//! libbsc's own, already-exercised code path, not a new one.
//!
//! Nothing here changes archive bytes: the gate only selects the BWT *backend*.
//!
//! # Decode only, deliberately
//!
//! The forward-BWT shims (`libcubwt_bwt`, `libcubwt_bwt_aux`) always report "no GPU",
//! so only the *inverse* BWT is ever offloaded. Three independent reasons:
//!
//! 1. **The measured win is decode** (−15..21% wall, −15% host RAM). Compress is
//!    bandwidth/allocator-bound, and for `bz` the GPU is a measured *regression*
//!    (26.3 s → 59.4 s on chr20 — many small BSC blocks serializing through one GPU).
//! 2. **Encode has a corruption exposure that decode does not.** libbsc runs the
//!    forward BWT in place (`libcubwt_bwt(storage, T, T, n)`, `bwt.cpp`) and, on a
//!    negative return, retries `libsais_bwt` on that *same* buffer — but libcubwt's
//!    device→host copy-back is destructive before it can report failure. A transient
//!    CUDA fault mid-block would therefore CPU-BWT a clobbered buffer. Decode is not
//!    exposed: `bsc_decompress` verifies the data adler32 and returns
//!    `LIBBSC_DATA_CORRUPT`.
//! 3. It keeps the portable build's blast radius to the one path we benchmarked.
//!
//! A `--features cuda` build is unaffected and still uses the GPU for both directions.
//!
//! Only compiled for the default build. With `--features cuda` the real
//! nvcc-compiled libcubwt provides these symbols and defining them here would be a
//! duplicate-symbol link error.
#![cfg(not(feature = "cuda"))]

use std::ffi::{CString, c_char, c_int, c_void};
use std::sync::OnceLock;

// libcubwt.cuh status codes (see third_party/libbsc/libbsc/bwt/libcubwt/libcubwt.cuh).
const LIBCUBWT_NO_ERROR: i64 = 0;
const LIBCUBWT_GPU_NOT_SUPPORTED: i64 = -8;

/// `max_length` libbsc's INVERSE BWT asks libcubwt for, given a BSC block of `n`
/// bytes (`bsc_bwt_gpu_decode` in `third_party/libbsc/libbsc/bwt/bwt.cpp`):
///
/// ```text
/// storage_approx_length = (n / 3) | 0x1fffff
/// allocate_device_storage(storage_approx_length + storage_approx_length / 32)
/// ```
///
/// The `| 0x1fffff` is a 2 MiB floor, so a token probe would be far under any real
/// allocation — a device that served it and then failed per block would reinstate
/// exactly the global-lock retry storm the probe exists to prevent.
///
/// The FORWARD BWT uses a different, much larger formula (`n + n/32`). This plugin
/// is decode-only, so sizing the probe with the forward formula over-asked by ~2.5x
/// at the default block size and wrongly reported `NoDevice` for a partially
/// occupied GPU — turning the GPU off for a device that could have served every
/// decode it would ever be given.
const fn decode_storage_bytes(block_len: usize) -> i64 {
    let approx = (block_len / 3) | 0x1f_ffff;
    (approx + approx / 32) as i64
}

/// `max_length` passed to the one-shot device probe.
///
/// Sized for the DEFAULT block. An `--ultra` archive's 768 MiB blocks ask for more
/// than this, so a device that passes the probe can still fail on one of those;
/// libbsc falls back to the CPU per block when that happens. The probe is resolved
/// once per process, before any archive is opened, so it cannot know which it will
/// get — the default is the honest floor.
const PROBE_BYTES: i64 = decode_storage_bytes(super::bsc::BSC_BLOCK_SIZE);

/// Default plugin file name, looked up next to the executable and then on the
/// loader's normal search path.
const PLUGIN_SONAME: &str = "libqz_gpu.so";

// The libcubwt ABI, mirroring `libcubwt.cuh` exactly. Named aliases keep the
// `transmute`s in `load_plugin` readable and give one place to check each signature
// against the header. (No aliases for the forward-BWT entry points: they are resolved
// but never called — see the module docs.)
type AllocateFn = unsafe extern "C" fn(*mut *mut c_void, i64) -> i64;
type FreeFn = unsafe extern "C" fn(*mut c_void) -> i64;
type UnbwtFn = unsafe extern "C" fn(*mut c_void, *const u8, *mut u8, i64, *const i32, i32) -> i64;

/// The plugin entry points we actually call.
///
/// All five symbols are *resolved* during loading (a library missing any of them is
/// not libcubwt and is rejected), but `bwt`/`bwt_aux` are deliberately not stored:
/// the forward BWT stays on the CPU here — see the module docs.
struct PluginFns {
    allocate_device_storage: AllocateFn,
    free_device_storage: FreeFn,
    unbwt: UnbwtFn,
}

// SAFETY: the fields are plain code pointers into a library kept loaded for the
// process lifetime (we never `dlclose`). libcubwt itself serializes GPU access
// through libbsc's `bwt_cuda_lock`.
unsafe impl Send for PluginFns {}
unsafe impl Sync for PluginFns {}

unsafe extern "C" {
    fn dlopen(filename: *const c_char, flag: c_int) -> *mut c_void;
    fn dlsym(handle: *mut c_void, symbol: *const c_char) -> *mut c_void;
    /// Why the last `dlopen`/`dlsym` failed. Without it a present-but-broken plugin
    /// and a missing one are indistinguishable to the user.
    fn dlerror() -> *const c_char;
}
const RTLD_NOW: c_int = 2;
const RTLD_LOCAL: c_int = 0;

/// Candidate plugin paths, in priority order.
///
/// `QZ_GPU_PLUGIN` is **authoritative**: when set it is the ONLY candidate, and if it
/// fails to load the GPU stays off. Falling through to the other locations would make
/// the override untestable (you could not force the no-plugin path on a machine that
/// has a plugin sitting next to the binary) and would silently load a different
/// library than the operator named.
///
/// Otherwise: next to the running executable (how a release tarball ships it), then
/// the bare soname via the loader's normal search path (`LD_LIBRARY_PATH`, ldconfig).
fn candidate_paths() -> Vec<String> {
    if let Ok(p) = std::env::var("QZ_GPU_PLUGIN") {
        // Set-but-empty is an explicit "no plugin".
        return if p.is_empty() { Vec::new() } else { vec![p] };
    }
    let mut out = Vec::new();
    if let Ok(exe) = std::env::current_exe()
        && let Some(dir) = exe.parent()
    {
        out.push(dir.join(PLUGIN_SONAME).to_string_lossy().into_owned());
    }
    out.push(PLUGIN_SONAME.to_string());
    out
}

/// Why the GPU backend is or isn't usable. The distinction matters for `--gpu require`:
/// "no plugin installed" and "plugin installed but the device is unusable" have
/// completely different fixes, and telling an operator to build a plugin they already
/// have is worse than saying nothing.
enum Backend {
    Ready(PluginFns),
    /// `QZ_GPU=off` (or `0`/`false`) — we never even attempted a load.
    Disabled,
    /// No candidate path yielded a library exporting the full libcubwt ABI.
    NoLibrary,
    /// A plugin loaded, but its device probe failed (no driver, no device, or one
    /// too busy/small to serve a 1 MiB allocation).
    NoDevice,
}

/// The same distinction, without exposing `PluginFns` outside this module.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum BackendStatus {
    Ready,
    Disabled,
    NoLibrary,
    NoDevice,
}

/// `dlopen` + resolve all five symbols + probe the device.
fn load_plugin() -> Backend {
    // `QZ_GPU=off` disables the GPU entirely — don't even try to load.
    if !super::bsc::gpu_enabled() {
        return Backend::Disabled;
    }
    // Distinguishes "never found a library" from "found one, but the GPU is unusable".
    let mut saw_library = false;
    for path in candidate_paths() {
        let c_path = match CString::new(path.as_str()) {
            Ok(s) => s,
            Err(_) => continue,
        };
        // RTLD_LOCAL: keep the plugin's symbols out of the global namespace so its
        // copy of `libcubwt_*` can never rebind our own interposed shims.
        let handle = unsafe { dlopen(c_path.as_ptr(), RTLD_NOW | RTLD_LOCAL) };
        if handle.is_null() {
            // A present-but-broken plugin (missing libcudart, wrong arch, bad
            // symbols) and a plugin that simply is not there both end up here. Log
            // WHY, otherwise the two give identical "no plugin found" advice and the
            // broken one is undiagnosable.
            let why = unsafe {
                let e = dlerror();
                if e.is_null() {
                    "unknown error".to_string()
                } else {
                    std::ffi::CStr::from_ptr(e).to_string_lossy().into_owned()
                }
            };
            tracing::debug!("GPU plugin: dlopen({path}) failed: {why}");
            continue;
        }
        let sym = |name: &str| -> *mut c_void {
            let c_name = match CString::new(name) {
                Ok(s) => s,
                Err(_) => return std::ptr::null_mut(),
            };
            unsafe { dlsym(handle, c_name.as_ptr()) }
        };
        let (a, f, b, ba, u) = (
            sym("libcubwt_allocate_device_storage"),
            sym("libcubwt_free_device_storage"),
            sym("libcubwt_bwt"),
            sym("libcubwt_bwt_aux"),
            sym("libcubwt_unbwt"),
        );
        if a.is_null() || f.is_null() || b.is_null() || ba.is_null() || u.is_null() {
            continue; // incomplete plugin — treat as absent (deliberately, not a panic)
        }
        // `b`/`ba` are checked for presence above but never called (decode-only).
        let _ = (b, ba);
        saw_library = true;
        // SAFETY: the symbols were resolved from a library exporting the libcubwt
        // ABI; the signatures mirror `libcubwt.cuh` exactly.
        let fns = unsafe {
            PluginFns {
                allocate_device_storage: std::mem::transmute::<*mut c_void, AllocateFn>(a),
                free_device_storage: std::mem::transmute::<*mut c_void, FreeFn>(f),
                unbwt: std::mem::transmute::<*mut c_void, UnbwtFn>(u),
            }
        };
        if !probe_device(&fns) {
            tracing::debug!("GPU BWT plugin at {path} loaded but no usable device; staying on CPU");
            continue;
        }
        tracing::debug!("GPU BWT plugin loaded from {path}");
        return Backend::Ready(fns);
    }
    if saw_library {
        Backend::NoDevice
    } else {
        Backend::NoLibrary
    }
}

/// Confirm a usable GPU actually exists, by doing a real (small) device allocation.
///
/// Loading the library proves nothing about the hardware: nvcc links the CUDA runtime
/// statically by default, so `libqz_gpu.so` has no CUDA `DT_NEEDED` entry and the
/// driver is only touched lazily at the first CUDA call. `dlopen` therefore succeeds
/// on a driverless, GPU-less host. Without this probe such a host would be told
/// `LIBBSC_FEATURE_CUDA`, and libbsc would then take a process-global lock and retry a
/// doomed allocation for *every* block — it never caches the failure — serializing an
/// otherwise fully parallel decode. Paying one allocation at startup avoids that.
fn probe_device(fns: &PluginFns) -> bool {
    let mut storage: *mut c_void = std::ptr::null_mut();
    // SAFETY: `storage` is a valid out-pointer; the call matches the libcubwt ABI.
    let rc = unsafe { (fns.allocate_device_storage)(&mut storage, PROBE_BYTES) };
    if rc != LIBCUBWT_NO_ERROR {
        return false;
    }
    if !storage.is_null() {
        // SAFETY: `storage` came from a successful `allocate_device_storage`.
        unsafe { (fns.free_device_storage)(storage) };
    }
    true
}

/// The process-wide backend, resolved exactly once.
fn backend() -> &'static Backend {
    static PLUGIN: OnceLock<Backend> = OnceLock::new();
    PLUGIN.get_or_init(load_plugin)
}

/// Why the GPU backend is or isn't usable — for `--gpu require` diagnostics.
pub(crate) fn backend_status() -> BackendStatus {
    match backend() {
        Backend::Ready(_) => BackendStatus::Ready,
        Backend::Disabled => BackendStatus::Disabled,
        Backend::NoLibrary => BackendStatus::NoLibrary,
        Backend::NoDevice => BackendStatus::NoDevice,
    }
}

/// The resolved plugin, if the backend came up ready.
fn plugin() -> Option<&'static PluginFns> {
    match backend() {
        Backend::Ready(fns) => Some(fns),
        _ => None,
    }
}

/// Whether a usable GPU BWT backend is available in this process. Drives
/// `bsc::cuda_feature()` so libbsc is only ever told `LIBBSC_FEATURE_CUDA` when the
/// GPU path can actually run.
pub(crate) fn gpu_backend_available() -> bool {
    plugin().is_some()
}

// ── Interposed libcubwt ABI ────────────────────────────────────────────────────
//
// These five definitions satisfy `bwt.cpp`'s link-time references. Each forwards to
// the plugin, or reports "no GPU" so libbsc takes its CPU path.

/// # Safety
/// Called by libbsc with a valid storage out-pointer; forwards the ABI unchanged.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn libcubwt_allocate_device_storage(
    device_storage: *mut *mut c_void,
    max_length: i64,
) -> i64 {
    match plugin() {
        Some(p) => unsafe { (p.allocate_device_storage)(device_storage, max_length) },
        None => LIBCUBWT_GPU_NOT_SUPPORTED,
    }
}

/// # Safety
/// `device_storage` must have come from `libcubwt_allocate_device_storage`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn libcubwt_free_device_storage(device_storage: *mut c_void) -> i64 {
    match plugin() {
        Some(p) => unsafe { (p.free_device_storage)(device_storage) },
        None => LIBCUBWT_GPU_NOT_SUPPORTED,
    }
}

/// Forward BWT: always CPU in the plugin build (see the module docs — the win is on
/// decode, and libbsc's in-place encode retry is not safe against a mid-call GPU
/// fault). Reporting "no GPU" makes `bsc_bwt_encode` use `libsais_bwt` on a pristine
/// buffer, exactly as a plugin-less build does.
///
/// # Safety
/// Arguments are ignored; the ABI is kept identical to `libcubwt.cuh`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn libcubwt_bwt(
    _device_storage: *mut c_void,
    _t: *const u8,
    _l: *mut u8,
    _n: i64,
) -> i64 {
    LIBCUBWT_GPU_NOT_SUPPORTED
}

/// Forward BWT with auxiliary indexes — always CPU, for the same reason as
/// [`libcubwt_bwt`].
///
/// # Safety
/// Arguments are ignored; the ABI is kept identical to `libcubwt.cuh`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn libcubwt_bwt_aux(
    _device_storage: *mut c_void,
    _t: *const u8,
    _l: *mut u8,
    _n: i64,
    _r: i64,
    _i: *mut u32,
) -> i64 {
    LIBCUBWT_GPU_NOT_SUPPORTED
}

/// # Safety
/// Buffers must be valid for `n` bytes, per the libcubwt contract.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn libcubwt_unbwt(
    device_storage: *mut c_void,
    t: *const u8,
    u: *mut u8,
    n: i64,
    freq: *const i32,
    i: i32,
) -> i64 {
    match plugin() {
        Some(p) => unsafe { (p.unbwt)(device_storage, t, u, n, freq, i) },
        None => LIBCUBWT_GPU_NOT_SUPPORTED,
    }
}

#[cfg(test)]
mod tests {

    /// The probe must be sized with libbsc's INVERSE-BWT formula, not the forward one.
    ///
    /// `bsc_bwt_gpu_decode` (third_party/libbsc/libbsc/bwt/bwt.cpp) computes
    /// `storage_approx_length = (n / 3) | 0x1fffff` and then asks libcubwt for
    /// `storage_approx_length + storage_approx_length / 32`. This plugin is
    /// decode-only, so sizing the probe with the FORWARD formula (`n + n/32`)
    /// over-asked by ~2.5x at the default block and wrongly reported `NoDevice` for a
    /// partially occupied GPU.
    #[test]
    fn probe_is_sized_with_the_decode_formula() {
        // Mirrors bwt.cpp exactly, written out independently of the implementation.
        fn libbsc_decode_request(n: usize) -> i64 {
            let approx = (n / 3) | 0x1f_ffff;
            (approx + approx / 32) as i64
        }
        for n in [
            1usize << 20,
            crate::compression::bsc::BSC_BLOCK_SIZE,
            crate::compression::decompress_impl::BSC_MAX_BLOCK_LEN,
        ] {
            assert_eq!(
                decode_storage_bytes(n),
                libbsc_decode_request(n),
                "probe sizing must match libbsc's inverse-BWT request for a {n}-byte block"
            );
        }

        // And it must be strictly SMALLER than the forward-BWT request it used to use,
        // at the default block — that gap is the over-rejection this fixes.
        let forward = (crate::compression::bsc::BSC_BLOCK_SIZE
            + crate::compression::bsc::BSC_BLOCK_SIZE / 32) as i64;
        assert!(
            PROBE_BYTES < forward,
            "decode probe ({PROBE_BYTES}) must ask for less than the forward BWT ({forward})"
        );
    }
    use super::*;
    use std::sync::{Mutex, MutexGuard};

    /// Serializes every test that touches `QZ_GPU_PLUGIN`. Cargo runs tests on
    /// parallel threads, and mutating the environment while another thread reads it
    /// is both racy and (since edition 2024) unsound — hence the `unsafe` on
    /// `set_var`/`remove_var`. Holding this lock is what makes those calls sound.
    static ENV_LOCK: Mutex<()> = Mutex::new(());

    /// Take the env lock, ignoring poisoning: a panicking test leaves no state we
    /// care about behind, and we would rather report that test's failure than
    /// cascade a poison panic into every sibling.
    fn env_guard() -> MutexGuard<'static, ()> {
        ENV_LOCK.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// With no plugin resolvable, every shim must report "no GPU" rather than
    /// crashing — this is the path every default binary on a GPU-less host takes.
    /// (Uses the shims directly; `plugin()` is `None` unless a real `libqz_gpu.so`
    /// is on the search path.)
    #[test]
    fn shims_report_no_gpu_when_plugin_absent() {
        // `gpu_backend_available()` may resolve the plugin, which reads the env var.
        let _guard = env_guard();
        if gpu_backend_available() {
            // A plugin IS loadable in this environment (e.g. a GPU dev box) — the
            // absent-plugin contract can't be exercised here.
            return;
        }
        let mut storage: *mut c_void = std::ptr::null_mut();
        unsafe {
            assert_eq!(
                libcubwt_allocate_device_storage(&mut storage, 1024),
                LIBCUBWT_GPU_NOT_SUPPORTED
            );
            assert_eq!(
                libcubwt_unbwt(
                    std::ptr::null_mut(),
                    std::ptr::null(),
                    std::ptr::null_mut(),
                    0,
                    std::ptr::null(),
                    0
                ),
                LIBCUBWT_GPU_NOT_SUPPORTED
            );
            assert_eq!(
                libcubwt_free_device_storage(std::ptr::null_mut()),
                LIBCUBWT_GPU_NOT_SUPPORTED
            );
        }
    }

    /// The forward-BWT shims must report "no GPU" *unconditionally* — including on a
    /// host where the plugin loaded and the device probe passed. This is the invariant
    /// that keeps compression on libsais: it avoids libbsc's in-place GPU-encode retry
    /// (which would CPU-BWT a clobbered buffer after a mid-call CUDA fault) and keeps
    /// bz off a measured 2.3x compress regression.
    #[test]
    fn forward_bwt_never_uses_the_gpu() {
        let mut aux_idx: u32 = 0;
        unsafe {
            assert_eq!(
                libcubwt_bwt(
                    std::ptr::null_mut(),
                    std::ptr::null(),
                    std::ptr::null_mut(),
                    0
                ),
                LIBCUBWT_GPU_NOT_SUPPORTED,
                "forward BWT must never be offloaded in the plugin build"
            );
            assert_eq!(
                libcubwt_bwt_aux(
                    std::ptr::null_mut(),
                    std::ptr::null(),
                    std::ptr::null_mut(),
                    0,
                    1,
                    &mut aux_idx,
                ),
                LIBCUBWT_GPU_NOT_SUPPORTED,
                "forward BWT (aux) must never be offloaded in the plugin build"
            );
        }
    }

    /// With no override, the bare soname must always be a candidate so an
    /// ldconfig/LD_LIBRARY_PATH install is found.
    #[test]
    fn soname_is_always_a_candidate_without_override() {
        let _guard = env_guard();
        // SAFETY: `ENV_LOCK` excludes every other env-touching test in this module.
        unsafe { std::env::remove_var("QZ_GPU_PLUGIN") };
        let paths = candidate_paths();
        assert!(
            paths.iter().any(|p| p.ends_with(PLUGIN_SONAME)),
            "the bare soname must always be a candidate"
        );
    }

    /// `QZ_GPU_PLUGIN` is authoritative: exactly one candidate, no fallthrough to the
    /// exe-dir/soname copies. This is what makes "force the no-plugin path" testable
    /// on a host that does have a plugin installed.
    #[test]
    fn explicit_plugin_override_is_authoritative() {
        let _guard = env_guard();
        // SAFETY: `ENV_LOCK` excludes every other env-touching test in this module.
        unsafe { std::env::set_var("QZ_GPU_PLUGIN", "/nonexistent/libqz_gpu.so") };
        let paths = candidate_paths();
        unsafe { std::env::remove_var("QZ_GPU_PLUGIN") };
        assert_eq!(paths, vec!["/nonexistent/libqz_gpu.so".to_string()]);
    }

    /// Set-but-empty means "explicitly no plugin".
    #[test]
    fn empty_plugin_override_means_no_candidates() {
        let _guard = env_guard();
        // SAFETY: `ENV_LOCK` excludes every other env-touching test in this module.
        unsafe { std::env::set_var("QZ_GPU_PLUGIN", "") };
        let paths = candidate_paths();
        unsafe { std::env::remove_var("QZ_GPU_PLUGIN") };
        assert!(paths.is_empty());
    }
}
