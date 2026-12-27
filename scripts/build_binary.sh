#!/bin/sh
# Build bin/takanawa_applesilicon (Apple Silicon), bin/takanawa_linux_x86_64,
# bin/takanawa_linux_arm64 or bin/takanawa_windows_x86_64: a folder with Python,
# cctbx and takanawa inside, the executable takanawa (takanawa.exe) in it, the
# README.txt of packaging/readme/ for that OS, and licenses/ with the license
# texts of packaging/licenses/ for that OS and THIRD_PARTY_LICENSES.txt for every
# part of the folder (PyInstaller, from the project env; see packaging/).
#
# Then bin/one_file/<platform>/takanawa (takanawa.exe): that folder packed into one executable, which is the file that is
# handed out.  It unpacks the folder into the user's cache at the first start and runs it there (packaging/onefile/).
# ONE_FILE= (empty) leaves it out.
#
#   scripts/build_binary.sh                       the project env (env/bin/python)
#   PYTHON=python scripts/build_binary.sh         the python of another env, as in
#                                                 .github/workflows/build.yml
#
# PyInstaller builds for the OS it runs on, so each folder is built on its own OS
# (on Windows, in Git Bash).  The four folders are built on GitHub Actions runners
# (.github/workflows/build.yml; the Mac one on an arm64 macOS runner) and, for the Mac
# and Linux x86_64 of the project env, also by hand.
set -eu
cd "$(dirname "$0")/.."
system=$(uname -s)-$(uname -m)
case "$system" in
  Darwin-arm64) folder=takanawa_applesilicon; readme=applesilicon; licenses=applesilicon; exe=takanawa ;;
  Linux-x86_64) folder=takanawa_linux_x86_64; readme=linux; licenses=linux_x86_64; exe=takanawa ;;
  Linux-aarch64) folder=takanawa_linux_arm64; readme=linux; licenses=linux_arm64; exe=takanawa ;;
  MINGW*-x86_64|MSYS*-x86_64|CYGWIN*-x86_64)
    folder=takanawa_windows_x86_64; readme=windows_x86_64; licenses=windows_x86_64; exe=takanawa.exe ;;
  *) echo "build_binary.sh: no build for $system" >&2; exit 1 ;;
esac
python=${PYTHON:-./env/bin/python}
# the one-file build left a file of this name, which a folder cannot replace
if [ -f "bin/$folder" ]; then
  rm "bin/$folder"
fi
# the C++ kernel of the folder's platform (and nothing of another build)
rm -f src/takanawa/_rows*.dylib src/takanawa/_rows*.so src/takanawa/_rows*.dll
bash scripts/build_native.sh
"$python" -m PyInstaller packaging/takanawa.spec --noconfirm --clean \
  --distpath bin --workpath out/pyinstaller

# README.txt: the line "Version" is filled in at the build, and for Linux the oldest glibc, for
# the Mac the oldest macOS, that the folder runs on (the highest GLIBC_x.y that its ELF files ask for,
# the highest minos that its Mach-O files declare)
glibc=
macos=
case "$system" in
  Linux-*)
    glibc=$("$python" scripts/dev/glibc_floor.py "bin/$folder" --summary)
    echo "glibc needed: $glibc" ;;
  Darwin-*)
    macos=$("$python" scripts/dev/macos_floor.py "bin/$folder" --summary)
    echo "macOS needed: $macos" ;;
esac
# the version that the executable reports (takanawa.__version__, the same as pyproject.toml); tr drops
# the CR that a Windows python writes
version=$("$python" -c 'import sys; sys.path.insert(0, "src"); import takanawa; print(takanawa.__version__)' | tr -d '\r')
date=$(date -u +%Y-%m-%d)
commit=$(git describe --always --dirty --abbrev=8 2>/dev/null || echo unknown)
pyversion=$("$python" -c 'import sys; print("%d.%d" % sys.version_info[:2])' | tr -d '\r')
sed -e "s|@FOLDER@|$folder|g" -e "s|@BUILD_DATE@|$date|g" -e "s|@COMMIT@|$commit|g" \
    -e "s|@PYTHON@|$pyversion|g" -e "s|@GLIBC@|$glibc|g" -e "s|@MACOS@|$macos|g" \
    -e "s|@VERSION@|$version|g" \
    "packaging/readme/$readme.txt" > "bin/$folder/README.txt"
case "$readme" in
  windows_x86_64)   # CRLF, for every version of Notepad
    sed 's/$/\r/' "bin/$folder/README.txt" > "bin/$folder/README.txt.crlf"
    mv "bin/$folder/README.txt.crlf" "bin/$folder/README.txt" ;;
esac

# licenses/: the license texts and the notices of this OS (packaging/licenses/README.md)
rm -rf "bin/$folder/licenses"
mkdir "bin/$folder/licenses"
cp -R "packaging/licenses/$licenses/." "bin/$folder/licenses/"
# the notice and the license of the data that takanawa holds (every OS)
cp -R packaging/licenses/data/. "bin/$folder/licenses/"
# takanawa's own license
cp LICENSE "bin/$folder/licenses/LICENSE-takanawa.txt"
# licenses/THIRD_PARTY_LICENSES.txt: every part of the folder with its license text, from the
# packages of this python's environment (fails when a part has no text)
"$python" packaging/third_party_licenses.py "bin/$folder" "out/pyinstaller/takanawa"

du -sh "bin/$folder"
echo "executable: bin/$folder/$exe"
ls -l "bin/$folder/$exe"
if [ -n "${ONE_FILE-1}" ]; then
  one="bin/one_file/${folder#takanawa_}/$exe"
  "$python" packaging/onefile/pack.py build "bin/$folder" "$one" --version "$version" --work out/onefile
  ls -l "$one"
fi
