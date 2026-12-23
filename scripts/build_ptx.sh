#!/bin/bash
# Build takanawa's CUDA kernel (src/takanawa/native/product.cu) to PTX: src/takanawa/_product.ptx (git ignores it, like the
# C++ library of scripts/build_native.sh).  PTX is text that the NVIDIA driver compiles for the card at run time, so the
# same file serves every card of compute capability 6.1 (Pascal) and later; nothing of CUDA goes into takanawa.
# nvcc is that of CUDA 12.9 (CUDA 13 cannot make code for Pascal) with a host compiler that it accepts (gcc 14 or older);
# CUDA_TOOLS is the folder of a conda environment with cuda-nvcc=12.9 and gxx_linux-64=14 (default .tools/cuda129, see
# docs/findings/gpu.md).  CUDA_HOST_CXX overrides the host compiler.  Extra flags for experiments: PTX_FLAGS (for instance
# "-DTK_CHUNK=0").  PTX_OUT overrides the output file.
set -euo pipefail
cd "$(dirname "$0")/.."
tools="${CUDA_TOOLS:-}"
if [ -z "$tools" ]; then      # this checkout's .tools, or that of the main checkout when this is a worktree (.claude/worktrees/<name>)
  for candidate in .tools/cuda129 ../../../.tools/cuda129; do
    if [ -x "$candidate/bin/nvcc" ]; then tools="$candidate"; break; fi
  done
fi
[ -n "$tools" ] || { echo "no CUDA 12.9 toolchain: set CUDA_TOOLS (docs/findings/gpu.md)" >&2; exit 1; }
host="${CUDA_HOST_CXX:-$tools/bin/x86_64-conda-linux-gnu-g++}"
out="${PTX_OUT:-src/takanawa/_product.ptx}"
# -fmad=false: the compiler makes no fused multiply-add of its own; the kernel writes every fmaf it wants (the order of the
# additions is fixed in the source, so that the sums do not depend on the card).  No -use_fast_math, no -ftz.
"$tools/bin/nvcc" -ptx -arch=compute_61 -fmad=false -O3 -Wno-deprecated-gpu-targets -ccbin "$host" ${PTX_FLAGS:-} \
    src/takanawa/native/product.cu -o "$out"
echo "$out $(wc -c < "$out") bytes"
