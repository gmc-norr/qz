#!/usr/bin/env bash
#
# Build the optional GPU BWT plugin (`libqz_gpu.so`) for qz.
#
# The default `qz` binary links NO CUDA at all and runs everywhere. It picks up the
# GPU inverse BWT (measured ~15% faster decode, ~15% less host RAM) only if this
# plugin is loadable at runtime — see crates/qz-lib/src/compression/gpu_plugin.rs.
#
# The plugin is just libcubwt compiled by nvcc into a shared object exporting the
# five `libcubwt_*` symbols; qz `dlopen`s it and forwards its interposed shims there.
# It is NOT needed to build or run qz.
#
# Usage:
#   scripts/build-gpu-plugin.sh [OUTPUT_DIR]
#
# Then either place the .so next to the qz binary (the default search location),
# point QZ_GPU_PLUGIN at it, or put it on LD_LIBRARY_PATH:
#   QZ_GPU_PLUGIN=/path/to/libqz_gpu.so qz decompress -i in.qz -o out.fastq
#
# Env:
#   CUDA_PATH   CUDA toolkit root (default /usr/local/cuda)
#   CUDA_ARCH   Optional gencode arch, e.g. "sm_75". Default: let nvcc choose.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT_DIR="${1:-$REPO_ROOT/target/release}"
CUDA_PATH="${CUDA_PATH:-/usr/local/cuda}"
NVCC="$CUDA_PATH/bin/nvcc"
LIBCUBWT="$REPO_ROOT/third_party/libbsc/libbsc/bwt/libcubwt/libcubwt.cu"

if [ ! -x "$NVCC" ]; then
  echo "error: nvcc not found at $NVCC (set CUDA_PATH to your CUDA toolkit root)" >&2
  exit 1
fi
if [ ! -f "$LIBCUBWT" ]; then
  echo "error: libcubwt source not found at $LIBCUBWT" >&2
  exit 1
fi

mkdir -p "$OUT_DIR"
OUT_SO="$OUT_DIR/libqz_gpu.so"

ARCH_FLAGS=()
if [ -n "${CUDA_ARCH:-}" ]; then
  ARCH_FLAGS=(-arch="$CUDA_ARCH")
fi

echo "building $OUT_SO"
echo "  nvcc:     $($NVCC --version | tail -1)"
echo "  libcubwt: $LIBCUBWT"

# -Xcompiler -fPIC + --shared: a position-independent shared object.
# The five libcubwt_* symbols are extern "C" in libcubwt.cuh, so they are exported
# with unmangled names — exactly what gpu_plugin.rs dlsym()s.
"$NVCC" -O3 --shared -Xcompiler -fPIC \
  "${ARCH_FLAGS[@]}" \
  -I "$REPO_ROOT/third_party/libbsc/libbsc" \
  -o "$OUT_SO" \
  "$LIBCUBWT"

echo
echo "built: $OUT_SO"
echo "exported libcubwt symbols:"
# Check each symbol individually: a single alternation grep succeeds when ANY one of
# them matches, which would wave through a plugin that qz then rejects as incomplete.
# The table is captured ONCE rather than re-piped per symbol — `grep -q` exits on its
# first match, and the resulting SIGPIPE on `nm` would trip `pipefail`.
symbols="$(nm -D --defined-only "$OUT_SO")"
missing=()
for sym in libcubwt_allocate_device_storage libcubwt_free_device_storage \
           libcubwt_bwt libcubwt_bwt_aux libcubwt_unbwt; do
  if grep -qE "[[:space:]]${sym}\$" <<<"$symbols"; then
    echo "  $sym"
  else
    missing+=("$sym")
  fi
done
if [ ${#missing[@]} -ne 0 ]; then
  echo "error: $OUT_SO is missing required exports: ${missing[*]}" >&2
  exit 1
fi
echo
echo "qz will load it automatically if it sits next to the qz binary,"
echo "or set QZ_GPU_PLUGIN=$OUT_SO"
