#!/bin/bash
# Build takanawa's C++ kernel (src/takanawa/native/rows.cpp) next to the Python modules: _rows.dylib, _rows.so or
# _rows.dll, and on x86_64 the same with AVX2 (_rows_avx2), which native_rows.py takes where the processor has it.  The two
# give the same bits: the compiler may not reorder or contract the arithmetic (-ffp-contract=off, no -ffast-math).
# The C compiler driver links it (CC, default cc, gcc on Windows), so that nothing of the C++ library goes in: the Linux
# library needs the glibc 2.17 of the other parts of the executable folder and no more.
# VECTOR_REPORT=1 prints the loops that GCC vectorises.
set -euo pipefail
cd "$(dirname "$0")/.."
src=src/takanawa/native/rows.cpp
out=src/takanawa/_rows
hash=$( (sha256sum "$src" 2>/dev/null || shasum -a 256 "$src") | cut -c1-16)
# -fno-trapping-math and -fno-math-errno change no value; GCC does not vectorise the loops with a choice without them
flags="-x c++ -std=c++11 -O3 -ffp-contract=off -fno-trapping-math -fno-math-errno -fno-exceptions -fno-rtti"
flags="$flags -fvisibility=hidden -shared -DTK_SOURCE=\"$hash\""
avx2=-mavx2
case "$(uname -m)" in
  x86_64|amd64) flags="$flags -march=x86-64" ;;      # every x86_64 processor, whatever the compiler's own default is
esac
case "$(uname -s)" in
  Darwin)
    # the oldest macOS of Apple Silicon
    export MACOSX_DEPLOYMENT_TARGET="${MACOSX_DEPLOYMENT_TARGET:-11.0}"
    suffix=dylib; flags="$flags -fPIC"; cc="${CC:-cc}"; libraries= ;;
  MINGW*|MSYS*|CYGWIN*)
    # Nothing of MinGW goes into the DLL (no start-up code, no libgcc): it takes calloc, free, memcpy and memset from
    # the msvcrt.dll of Windows.  The stack of Win64 is aligned to 16 bytes, which GCC forgets for AVX registers (GCC
    # bug 54412), so the AVX2 library moves them without a demand on the alignment.
    suffix=dll; flags="$flags -nostdlib -Wl,--entry,0"; cc="${CC:-gcc}"; libraries=-lmsvcrt-os
    avx2="-mavx2 -Wa,-muse-unaligned-vector-move" ;;
  *)
    suffix=so; flags="$flags -fPIC"; cc="${CC:-cc}"; libraries=-lm ;;
esac
if [ -n "${VECTOR_REPORT:-}" ]; then flags="$flags -fopt-info-vec-optimized"; fi
"$cc" $flags -o "$out.$suffix" "$src" $libraries
echo "$out.$suffix"
case "$(uname -m)" in
  x86_64|amd64)
    "$cc" $flags $avx2 -o "${out}_avx2.$suffix" "$src" $libraries
    echo "${out}_avx2.$suffix" ;;
esac
