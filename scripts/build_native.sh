#!/bin/bash
# Build takanawa's C++ kernel (src/takanawa/native/rows.cpp) next to the Python modules: _rows.dylib, _rows.so or
# _rows.dll, and on x86_64 the same with AVX2 (_rows_avx2), which native_rows.py takes where the processor has it.  The two
# give the same bits: the compiler may not reorder or contract the arithmetic (-ffp-contract=off, no -ffast-math).
# A plain C interface, so any C++11 compiler will do: CXX (default c++, g++ on Windows).
set -euo pipefail
cd "$(dirname "$0")/.."
src=src/takanawa/native/rows.cpp
out=src/takanawa/_rows
flags="-std=c++11 -O3 -ffp-contract=off -fvisibility=hidden -shared"
case "$(uname -s)" in
  Darwin)
    # the oldest macOS of Apple Silicon
    export MACOSX_DEPLOYMENT_TARGET="${MACOSX_DEPLOYMENT_TARGET:-11.0}"
    suffix=dylib; flags="$flags -fPIC"; cxx="${CXX:-c++}" ;;
  MINGW*|MSYS*|CYGWIN*)
    suffix=dll; flags="$flags -static"; cxx="${CXX:-g++}" ;;
  *)
    suffix=so; flags="$flags -fPIC -static-libstdc++ -static-libgcc"; cxx="${CXX:-c++}" ;;
esac
"$cxx" $flags -o "$out.$suffix" "$src"
echo "$out.$suffix"
case "$(uname -m)" in
  x86_64|amd64)
    "$cxx" $flags -mavx2 -o "${out}_avx2.$suffix" "$src"
    echo "${out}_avx2.$suffix" ;;
esac
