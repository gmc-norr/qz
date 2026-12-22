//! Shared plumbing for the four decode fuzz targets.
//!
//! Every target does the same three things: drop the fuzzer's bytes into a private
//! scratch directory as an "archive", hand that path to exactly ONE public decode
//! entry point, and throw the `Result` away. The property under test is that a
//! malformed archive comes back as `Err` — never a panic, never an abort, and never
//! an allocation sized straight from an untrusted length field. libFuzzer turns each
//! of those three into a crash report; a plain `Err` is a pass.
//!
//! Nothing here parses the fuzz input. Interpreting the bytes is the decoder's job,
//! and a harness that pre-validated them would hide exactly the defects this exists
//! to find.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Once, OnceLock};

static SETUP: Once = Once::new();
static SEQ: AtomicU64 = AtomicU64::new(0);
static TRACE: OnceLock<bool> = OnceLock::new();

/// Process-wide setup, run once before the first decode attempt.
fn setup() {
    SETUP.call_once(|| {
        // Two knobs, both about making an iteration reproducible:
        //
        // * `RAYON_NUM_THREADS=1` — the decoders fan out over the rayon global pool,
        //   which defaults to one worker per core (72 here). Under a sanitizer that
        //   multiplies both the memory ceiling libFuzzer enforces and the coverage
        //   noise between two runs of the same input. The qz entry points are passed
        //   `num_threads: 1` as well; this covers the bz ones, which have no such
        //   field, and any pool built before those calls.
        // * `QZ_GPU=off` — stops the decode-only GPU plugin from dlopen()ing a CUDA
        //   library inside the fuzz process. The BWT it would accelerate is the same
        //   BWT either way, so nothing under test is lost.
        //
        // SAFETY: `Once` guarantees this body runs exactly once, on the first
        // libFuzzer iteration, on libFuzzer's single driver thread, and before this
        // process has read either variable (rayon builds its global pool lazily, on
        // first use, which is inside the decode call below).
        unsafe {
            std::env::set_var("RAYON_NUM_THREADS", "1");
            std::env::set_var("QZ_GPU", "off");
        }
    });
}

/// A scratch directory holding one iteration's archive and its output files.
///
/// libFuzzer runs millions of iterations, so the directory is removed on drop: a
/// leaked file per run fills the disk long before the campaign finds anything. The
/// directory is per-process (pid) and per-iteration (counter), so concurrent
/// `cargo fuzz run -jobs=N` workers cannot collide.
pub struct Scratch {
    dir: PathBuf,
}

impl Scratch {
    /// Write `data` as the archive under a fresh scratch directory.
    ///
    /// PANICS if the directory or the file cannot be created. That is deliberate.
    /// Skipping the iteration instead — the earlier `Option` — turns a full disk or
    /// a read-only `TMPDIR` into a campaign that decodes NOTHING while libFuzzer
    /// keeps printing healthy `exec/s` and a green exit code, which is the worst
    /// possible failure mode for a harness whose whole job is to be believed when
    /// it reports nothing. libFuzzer surfaces the panic as a crash, and the message
    /// says in the first clause that it is an environment failure, so it is never
    /// mistaken for a decoder finding.
    pub fn new(data: &[u8]) -> Self {
        setup();
        let dir = std::env::temp_dir()
            .join(format!("qz-fuzz-{}", std::process::id()))
            .join(SEQ.fetch_add(1, Ordering::Relaxed).to_string());
        std::fs::create_dir_all(&dir).unwrap_or_else(|e| {
            panic!("qz-fuzz: scratch dir unavailable — environment failure, not a finding: {e}")
        });
        let me = Self { dir };
        std::fs::write(me.input(), data).unwrap_or_else(|e| {
            panic!("qz-fuzz: scratch file unwritable — environment failure, not a finding: {e}")
        });
        me
    }

    /// Path of the file holding the fuzzer's bytes — the archive under test.
    pub fn input(&self) -> PathBuf {
        self.dir.join("in.archive")
    }

    /// The scratch directory itself, used as `working_dir`.
    pub fn dir(&self) -> &Path {
        &self.dir
    }

    /// A path inside the scratch directory for a decoder output.
    pub fn out(&self, name: &str) -> PathBuf {
        self.dir.join(name)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// The harness no longer forces `detect_leaks=0`.
///
/// It did while a production leak fired on EVERY successful qz decode: four private
/// temp-file guards each disarmed with `std::mem::forget`, which skips the destructor and
/// so leaks the guard's `PathBuf`. With detection on, every run ended in a bogus
/// empty-input "crash" before the campaign started. That leak is fixed (one shared
/// `TmpCleanup` that disarms by flag, `0a8b10f`), and the original reproducer now replays
/// clean.
///
/// **Leak detection is NOT verified to be armed.** Removing the override is necessary but
/// was not shown to be sufficient: a deliberate 4 KiB-per-run leak planted in
/// `qz_decompress` was NOT reported, in single-input replay, under
/// `ASAN_OPTIONS=detect_leaks=1`, or in a 132k-run campaign with `-detect_leaks=1` — even
/// though RSS climbed 39 -> 60 MB and LSan is linked (`__lsan` symbols present in the
/// binary). So a future decode-path leak may still pass silently here.
///
/// Do not treat a clean campaign as evidence of leak-freedom until a planted leak is
/// shown to fail. See `.claude/judgment-gate-cases.md` — a check that reddens nothing is
/// a finding, not a pass.
/// With `QZ_FUZZ_TRACE=1`, print how the decode ended.
///
/// This is what the per-target validation reads: running one crafted input with the
/// variable set shows WHERE the decoder stopped, which is how "this target reaches
/// real decode code" is distinguished from "this target bails on the magic bytes".
/// The `Err` is formatted with `{:?}`, which on an `anyhow::Error` prints the whole
/// `Caused by:` chain rather than just the outermost message.
pub fn trace<T, E: std::fmt::Debug>(target: &str, result: &Result<T, E>) {
    if !*TRACE.get_or_init(|| std::env::var("QZ_FUZZ_TRACE").as_deref() == Ok("1")) {
        return;
    }
    match result {
        Ok(_) => eprintln!("[{target}] Ok"),
        Err(e) => eprintln!("[{target}] Err: {e:?}"),
    }
}
