#!/bin/bash
# Build takanawa's C++ kernel (src/takanawa/native/rows.cpp) next to the Python modules.
# A plain C interface: any C++11 compiler will do (CXX, default c++).
set -euo pipefail
cd "$(dirname "$0")/.."
case "$(uname -s)" in
  Darwin) out=src/takanawa/_rows.dylib ;;
  MINGW*|MSYS*) out=src/takanawa/_rows.dll; pic=; CXX="${CXX:-g++}"; CXXFLAGS="-static ${CXXFLAGS:-}" ;;
  *)      out=src/takanawa/_rows.so ;;
esac
"${CXX:-c++}" -std=c++11 -O3 -ffp-contract=off -fvisibility=hidden -shared ${pic--fPIC} ${CXXFLAGS:-} -o "$out" src/takanawa/native/rows.cpp
echo "$out"
