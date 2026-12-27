#!/bin/bash
# Build takanawa's CUDA kernels (src/takanawa/native/product.cu, and rows.cu, solve.cu, matrix.cu, cg.cu with `scripts/build_ptx.sh rows`,
# `... solve`, `... matrix`, `... cg`) to PTX:
# src/takanawa/product.ptx, rows.ptx, solve.ptx, matrix.ptx and cg.ptx.  Unlike the C++ library
# of scripts/build_native.sh, the PTX is in git (it is 150 KB of text), so that nobody who runs takanawa, builds the executable
# or runs the tests needs an NVIDIA tool; this script is run when product.cu changes, and a unit test
# (tests/unit/test_gpu_ptx.py) fails when the PTX is not that of the source.
#
# PTX is text that the NVIDIA driver compiles for the card at run time, so the same file serves every card of compute
# capability 6.1 (Pascal) and later; nothing of CUDA goes into takanawa.  nvcc is that of CUDA 12.0: its PTX has `.version 8.0`,
# which the drivers of r525 (CUDA 12.0, 2022) and newer read; the PTX of CUDA 12.9 is the same but for `.version 8.8`, which needs
# r575 (docs/findings/gpu.md).  CUDA 13 cannot make code for Pascal.  nvcc 12.0 takes a host compiler of gcc 12 or older.
# CUDA_TOOLS is the folder of a conda environment made by
#   micromamba create -p .tools/cuda120 -c conda-forge --override-channels cuda-nvcc=12.0 gxx_linux-64=12 cuda-cudart-dev=12.0
# (default .tools/cuda120 of this checkout or of the main checkout when this is a worktree, .claude/worktrees/<name>).
# CUDA_HOST_CXX overrides the host compiler.  Extra flags for experiments: PTX_FLAGS (for instance "-DTK_CHUNK=0").  PTX_OUT
# overrides the output file (an experiment is not given the name of the file that the test looks at).
#
# The first lines of the file say what it was made from and with (the test reads the hash): the SHA-256 of the source with
# its line ends made LF, the compiler, the command.
set -euo pipefail
cd "$(dirname "$0")/.."
tools="${CUDA_TOOLS:-}"
if [ -z "$tools" ]; then
  for candidate in .tools/cuda120 ../../../.tools/cuda120; do
    if [ -x "$candidate/bin/nvcc" ]; then tools="$candidate"; break; fi
  done
fi
[ -n "$tools" ] || { echo "no CUDA 12.0 toolchain: set CUDA_TOOLS (scripts/build_ptx.sh, docs/development.md)" >&2; exit 1; }
host="${CUDA_HOST_CXX:-$tools/bin/x86_64-conda-linux-gnu-g++}"
name="${1:-product}"
source=src/takanawa/native/$name.cu
out="${PTX_OUT:-src/takanawa/$name.ptx}"
flags="-ptx -arch=compute_61 -fmad=false -O3 -Wno-deprecated-gpu-targets"
# -fmad=false: the compiler makes no fused multiply-add of its own; the kernel writes every fmaf it wants (the order of the
# additions is fixed in the source, so that the sums do not depend on the card).  No -use_fast_math, no -ftz.
body=$(mktemp)
trap 'rm -f "$body"' EXIT
"$tools/bin/nvcc" $flags -ccbin "$host" ${PTX_FLAGS:-} "$source" -o "$body"
hash=$(tr -d '\r' < "$source" | sha256sum | cut -d' ' -f1)
release=$("$tools/bin/nvcc" --version | grep "^Cuda compilation tools")
gcc=$("$host" -dumpfullversion)
{
  echo "// takanawa: the PTX of src/takanawa/native/$name.cu, made by scripts/build_ptx.sh (docs/development.md); not to be edited."
  echo "// $name.cu sha256 (line ends LF): $hash"
  echo "// $release; host compiler gcc $gcc (conda-forge)"
  echo "// nvcc $flags -ccbin g++ ${PTX_FLAGS:-} $name.cu"
  cat "$body"
} > "$out"
echo "$out $(wc -c < "$out") bytes, $name.cu sha256 $hash"
