# `fuzz/` — libFuzzer targets for the four public decode entry points

## The property under test

> A malformed or corrupt archive must produce an `Err`. It must never panic, never
> abort the process, and never size an allocation from an untrusted length field.

That last clause is the one that bites. Several decode paths run on worker threads
whose `join` recovers an unwinding panic but *not* an abort, so an over-large
allocation there takes the whole process down and no `Result` is ever returned. The
limits layer (merged as `99b2482`) exists because of exactly that; these targets are
what check it holds. libFuzzer's default `-rss_limit_mb=2048` doubles as
`-malloc_limit_mb`, so a `malloc(N) exceeds limit` report *is* that defect, not noise.

`Ok` and `Err` are both passes. The harness throws the `Result` away.

## Layout

| path | what it is |
|---|---|
| `Cargo.toml` | its own workspace root; the repo root lists `exclude = ["fuzz"]`, so `cargo build/clippy/test --workspace` never sees this crate and `libfuzzer-sys` never reaches qz-lib/bz-lib/qz-cli/bz-cli |
| `src/lib.rs` | shared plumbing: the per-iteration scratch dir (which **panics** if it cannot be created — a full disk or read-only `TMPDIR` must stop the campaign, not silently skip every iteration while `exec/s` still looks healthy), the one-time `RAYON_NUM_THREADS=1` / `QZ_GPU=off` setup, and the `QZ_FUZZ_TRACE=1` error printer |
| `fuzz_targets/qz_decompress.rs` | `qz_lib::compression::decompress` |
| `fuzz_targets/qz_verify.rs` | `qz_lib::compression::verify` (`fast: false` — the mode that decodes) |
| `fuzz_targets/bz_decompress.rs` | `bz_lib::decompress` |
| `fuzz_targets/bz_verify.rs` | `bz_lib::verify` (`fast: false`) |
| `examples/make_seeds.rs` | rebuilds `seeds/` by calling the public **compress** APIs on tiny inline fixtures |
| `seeds/<target>/` | committed seed archives (see the table below) |
| `corpus/<target>/` | working corpus — **git-ignored**, populated from `seeds/` before a run |
| `artifacts/<target>/` | crash reproducers libFuzzer saves — git-ignored |

Each target does one thing: write the fuzzer's bytes to a fresh scratch directory,
hand that path to one public API, drop the `Result`, delete the directory. Nothing in
`fuzz/` parses the input — interpreting those bytes is the decoder's job, and a
harness that pre-validated them would hide the defects this exists to find.

## Tooling

- `cargo-fuzz 0.13.2`, toolchain `nightly-2026-02-09` (pinned by `rust-toolchain.toml`).
- **Sanitizer: AddressSanitizer** (cargo-fuzz's default; no fallback to `-s none` was
  needed — the vendored C in `third_party/` and `crates/strobealign` is compiled by
  `cc` without instrumentation and links against the ASan runtime fine).
- **The standard library is NOT sanitizer-instrumented, and neither is that vendored
  C.** ASan covers what cargo compiles from source for the fuzz profile — this crate,
  qz-lib, bz-lib and their Rust dependencies — but the targets link the *precompiled*
  `rust-std` shipped with the toolchain, so a bad access that happens entirely inside
  a std routine is caught only when it also touches instrumented memory. Everything
  in this file was measured that way.

  Instrumenting std means cargo-fuzz's `--build-std`, which is **off by default**. In
  cargo-fuzz 0.13.2, `src/options.rs` declares it as a bare flag —

  ```rust
  #[arg(long = "build-std")]
  pub build_std: bool,
  ```

  — with no `default_value`, and `src/project.rs` passes `-Z build-std` to cargo only
  when that flag, `--careful`, or the Memory sanitizer is set. The doc comment on the
  option claims it "defaults to true"; that comment is **stale** and the code does not
  agree with it. Enabling instrumented std therefore takes BOTH halves:

  ```sh
  rustup component add rust-src --toolchain nightly-2026-02-09
  cargo fuzz build --build-std
  ```

  Neither half works alone. `rust-src` on its own changes nothing, because nothing
  asks for `-Z build-std`; `--build-std` on its own aborts before compiling anything:

  ```
  error: ".../nightly-2026-02-09-x86_64-unknown-linux-gnu/lib/rustlib/src/rust/library/Cargo.lock"
         does not exist, unable to build with the standard library, try:
         rustup component add rust-src --toolchain nightly-2026-02-09-x86_64-unknown-linux-gnu
  ```

  Expect a much slower first build and a fresh `fuzz/target/` when you turn it on;
  `cargo fuzz coverage` explicitly disables it (`project.rs` gates on `!coverage`).
- `export PATH="$HOME/.cargo/bin:$PATH"` before any cargo command on this box.
- The first build compiles qz-lib, bz-lib and all the vendored C into `fuzz/target/`
  (~1–2 min, several GB). Run one cargo at a time, and never while the workspace gate
  is running.

## Running

```sh
export PATH="$HOME/.cargo/bin:$PATH"

# 1. (re)build the committed seeds — only needed if the archive format changed
cargo run --manifest-path fuzz/Cargo.toml --example make_seeds --release

# 2. copy the committed seeds into the working corpus
for t in qz_decompress qz_verify bz_decompress bz_verify; do
  mkdir -p fuzz/corpus/$t && cp fuzz/seeds/$t/* fuzz/corpus/$t/
done

# 3. fuzz one target
cargo fuzz run qz_decompress -- -timeout=60
```

`-max_total_time=<seconds>` bounds a smoke run; leave it off for a campaign. Two
different budgets are in use on purpose, and they are not a contradiction:

| where | budget | why |
|---|---:|---|
| the Growth table below | 60 s | the local validation run these numbers came from; a longer window makes the corpus growth easier to read |
| `.github/workflows/ci.yml` (fuzz-smoke lane) | 30 s | a fixed per-target regression budget, deliberately smaller so four targets fit a CI job — it re-checks coverage this crate already reaches, it does not search for new coverage |

CI's 30 s is the number to keep stable; if you re-measure the Growth table, quote the
window you used rather than editing the CI budget to match it. No `ASAN_OPTIONS` or
libFuzzer `-detect_leaks` flag is needed for this or any other invocation below — see
why next.

### Why leak detection is off by default

LeakSanitizer runs at process exit and would report a **known 64-byte leak per
successful qz decompress**: `decompress_streaming_bsc_dispatch` disarms its temp-file
drop guard with `std::mem::forget(guard)`, which leaks the guard's `PathBuf`
(`crates/qz-lib/src/compression/decompress_impl.rs:283`, guard built at `:235`; the
same pattern is at `mod.rs:1362`, `compress_impl.rs:1080`, `merge.rs:433`). It fires
on every valid archive, so with leak detection on, `qz_decompress` would abort within
seconds and the campaign would never start. It is a real (small, bounded-per-call)
leak, not a harness artifact.

Rather than relying on an operator to remember an env var — the three invocations in
an earlier draft of this file disagreed on how — `fuzz/src/lib.rs` exports
`__lsan_default_options`, returning `"detect_leaks=0"`. LeakSanitizer calls that hook
itself at startup if the binary defines it, so every target is leak-detection-off by
construction, with no environment required. Confirm the leak is still there (and that
the hook is what's suppressing it) with:

```sh
# hook active (default): exits 0, no LeakSanitizer report
fuzz/target/x86_64-unknown-linux-gnu/release/qz_decompress \
  fuzz/seeds/qz_decompress/qz_single_end.qz -runs=1

# env var overrides the hook: the report comes back
ASAN_OPTIONS=detect_leaks=1 fuzz/target/x86_64-unknown-linux-gnu/release/qz_decompress \
  fuzz/seeds/qz_decompress/qz_single_end.qz -runs=1
```

Leaks are outside this harness's property anyway; once those `mem::forget`s are
replaced with a disarm that drops the path, delete the hook (or flip its string to
`"detect_leaks=1"`) to bring leak detection back — `ASAN_OPTIONS=detect_leaks=1` also
works without touching the harness, since the env var wins over the hook.

## Seeds

Built by `examples/make_seeds.rs` from a 400-record FASTQ (60 bp reads) and a
400-record coordinate-sorted BAM (20 bp reads, 5 bp stagger, a SNP column every third
read). `chunk_records` / `chunk_size` are forced to 100 so every seed is a **multi-chunk**
archive — the chunk directory and per-chunk framing are decode surface a single-chunk
seed would never reach.

| seed | bytes | mode |
|---|---:|---|
| `qz_single_end.qz` | 6908 | qz single-end, lossless quality (`archive_type` 0) |
| `qz_paired.qz` | 11210 | qz paired-end, lossless quality (`archive_type` 1) |
| `qz_cluster_single.qz` | 4402 | qz cluster single-end, order-drop (`archive_type` 3) |
| `qz_lossy_quality.qz` | 4704 | qz single-end, `IlluminaBin` lossy quality (`archive_type` 0) |
| `bz_lossless.bz` | 4788 | bz lossless BAM |
| `bz_reduce_quality.bz` | 5375 | bz `--reduce-quality` (`FLAG_QUALITY_LOSSY`) |

`qz_decompress` and `qz_verify` get the four `qz_*` seeds; `bz_decompress` and
`bz_verify` get the two `bz_*` ones.

The cluster seed is single-end on purpose: a **paired**-cluster archive is the one
mode that takes two exact `-o` paths, and the targets pass one, so it would be
rejected before any decoding happened.

## Validating a target

A target that finds nothing may be broken rather than clean. Two checks, both of
which must be re-run whenever a target changes:

**(a) Depth** — does it get past the magic bytes? Take a seed, make two copies: one
with byte 0 flipped, one with the byte at `len/2` flipped. Run each through the
target with `QZ_FUZZ_TRACE=1`:

```sh
QZ_FUZZ_TRACE=1 fuzz/target/x86_64-unknown-linux-gnu/release/qz_decompress \
  <dir-with-one-corrupt-file> -runs=0
```

The magic-flip must say "Not a QZ archive" / "Not a BZ archive"; the mid-file flip
must produce a **deep** error (a CRC/size/decode failure), and its `INITED cov:` must
be far above the magic-flip one. Measured at the commit that added this directory:

| target | magic-flip cov | mid-flip cov | mid-flip error |
|---|---:|---:|---|
| `qz_decompress` | 160 | 1615 | `stream headers: columnar block 2: block frame CRC32 mismatch` |
| `qz_verify` | 157 | 1573 | same |
| `bz_decompress` | 126 | 1247 | `Chunk CRC32 mismatch` |
| `bz_verify` | 123 | 651 | same |

**(b) Growth** — a ~60 s run must grow the corpus well past its seeds. Measured at
the same commit (`-max_total_time=60 -timeout=60`, ASan, leak detection off by
harness default, std NOT instrumented). The CI lane runs the same check at
`-max_total_time=30`, so its counts are roughly half these; the 60 s window is the
one these figures were taken in:

| target | seeds | runs | final `cov` | final `corp` |
|---|---:|---:|---:|---:|
| `qz_decompress` | 4 | 5713 | 3464 | 160 / 1149 Kb |
| `qz_verify` | 4 | 5365 | 3430 | 156 / 1217 Kb |
| `bz_decompress` | 2 | 27269 | 2541 | 181 / 276 Kb |
| `bz_verify` | 2 | 104898 | 1994 | 133 / 112 Kb |

## When a target crashes

A crash is a **defect entry, not a fix**. Do not change production code from a fuzz
finding without a separate, reviewed change.

```sh
cargo fuzz tmin <target> fuzz/artifacts/<target>/crash-<hash>
cp fuzz/artifacts/<target>/minimized-from-* <crash-dir>/<target>/
```

Write down: the input path, the message verbatim, the innermost frame under
`crates/`, and the class — panic / abort / alloc-limit / timeout. Symbolize with
`ASAN_SYMBOLIZER_PATH=/usr/bin/llvm-symbolizer-18 ASAN_OPTIONS=symbolize=1`.

Note what the sabotage check for this directory established: a `panic!` planted in
`bsc.rs::verify_block_frame_crc` still surfaced as `libFuzzer: deadly signal` even
though it fired inside a rayon worker wrapped in `catch_unwind` — `libfuzzer-sys`
installs a panic hook that aborts before any handler runs. Panics behind a
`catch_unwind` are visible to these targets.
