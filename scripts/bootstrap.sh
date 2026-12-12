#!/bin/sh
# Create the project-local environment: micromamba in .tools/, package cache in
# .mamba/, conda environment in env/.  Nothing is installed outside the project
# directory except that `micromamba create` appends the env path to
# ~/.conda/environments.txt (a plain list of known environments).
#
# TAKANAWA_PYTHON=3.12 scripts/bootstrap.sh makes the env with that Python in
# place of environment.yml's (the Linux machine whose rule is Python 3.12).
set -eu
cd "$(dirname "$0")/.."
root=$(pwd)
mm="$root/.tools/bin/micromamba"
case "$(uname -s)-$(uname -m)" in
  Darwin-arm64) platform=osx-arm64 ;;
  Linux-x86_64) platform=linux-64 ;;
  *) echo "bootstrap.sh: no micromamba for $(uname -s) $(uname -m)" >&2; exit 1 ;;
esac
if [ ! -x "$mm" ]; then
  mkdir -p .tools/bin
  base=https://github.com/mamba-org/micromamba-releases/releases/latest/download
  curl -sSL -o "$mm" "$base/micromamba-$platform"
  expected=$(curl -sSL "$base/micromamba-$platform.sha256")
  actual=$(shasum -a 256 "$mm" | cut -d' ' -f1)
  if [ "$expected" != "$actual" ]; then
    echo "micromamba checksum mismatch" >&2
    rm -f "$mm"
    exit 1
  fi
  chmod +x "$mm"
fi
export MAMBA_ROOT_PREFIX="$root/.mamba"
spec=environment.yml
if [ -n "${TAKANAWA_PYTHON:-}" ]; then
  mkdir -p .tools
  spec=.tools/environment.yml
  sed "s/^\( *- python=\)[0-9.]*/\1$TAKANAWA_PYTHON/" environment.yml > "$spec"
fi
if [ ! -d env ]; then
  "$mm" create -y -p ./env -f "$spec"
else
  "$mm" install -y -p ./env -f "$spec"
fi
./env/bin/python -m pip install --no-deps --no-build-isolation -e .
# the C++ kernel (the command line tools of Xcode, or gcc); takanawa works without it, more slowly
bash scripts/build_native.sh || echo 'bootstrap.sh: no C++ kernel (is there a compiler?); takanawa runs without it, up to about 2.5 times slower' >&2
