"""Which platforms .github/workflows/build.yml builds (the `plan` job writes this as the matrix of `build`).

    ci_matrix.py --draft true|false --applesilicon true|false      # prints matrix=<json> for $GITHUB_OUTPUT

A draft release (`draft_release=true`) has the four folders: the release is not complete without each of
them.  Without it the archives are artifacts, and a private repository on the Free plan has 500 MB for
those: the four archives are more than that, and a macOS runner minute counts ten times.  So the artifact
mode builds the three Linux and Windows folders, and the Apple Silicon one only when `applesilicon=true`.

Each entry has the fields that the steps of `build` use: platform, os (the runner), arch (what `uname -m`
must say), archive (tar.gz or zip), lgpl (the conda package whose LGPL library is in the folder, which
scripts/dev/lgpl_sources.py is told to expect, or `none`), max_mb (the one file must be smaller than this many MB:
scripts/dev/check_left_out.py).  The limit is 7 to 13 MB above the file of the last build (7 to 12%), less than what ICU adds
back (16 MB or more, estimated), so that a library that was left out and comes back stops the build.  A new library of less
than that does not.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

PLATFORMS = [
    # macos-14 is refused for this repository ("The configuration 'macos-14-arm64-us-xl' is not supported");
    # macos-15 is the standard arm64 macOS runner.  scripts/dev/release_notes.py says "macOS 15".
    {"platform": "applesilicon", "os": "macos-15", "arch": "arm64", "archive": "tar.gz",
     "lgpl": "libgcc", "max_mb": 66},    # libquadmath.0.dylib, from the conda package libgcc
    {"platform": "linux_x86_64", "os": "ubuntu-22.04", "arch": "x86_64", "archive": "tar.gz",
     "lgpl": "libgcc", "max_mb": 113},   # libquadmath.so.0
    {"platform": "linux_arm64", "os": "ubuntu-22.04-arm", "arch": "aarch64", "archive": "tar.gz",
     "lgpl": "none", "max_mb": 104},     # the libgcc package of linux-aarch64 has no libquadmath
    # environment.yml gives win-64 Intel MKL.  OpenBLAS (libblas=*=*openblas in create-args) makes a folder
    # 5 times smaller (140 MB), but python then crashed (access violation in numpy's A.T @ A) on the runners
    # with an AMD EPYC 9V45; see docs/findings/ci-build.md.
    # No LGPL library since libiconv (iconv.dll, charset.dll) is left out (packaging/left_out.py; docs/findings/ci-build.md, 13).
    {"platform": "windows_x86_64", "os": "windows-latest", "arch": "x86_64", "archive": "zip",
     "lgpl": "none", "max_mb": 188},
]


def matrix(draft, applesilicon):
    include = [dict(p) for p in PLATFORMS if p["platform"] != "applesilicon" or draft or applesilicon]
    return {"include": include}


def boolean(text):
    value = text.strip().lower()
    if value not in ("true", "false"):
        raise argparse.ArgumentTypeError("'%s' is not true or false" % text)
    return value == "true"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--draft", type=boolean, required=True)
    parser.add_argument("--applesilicon", type=boolean, required=True)
    args = parser.parse_args(argv)
    line = "matrix=" + json.dumps(matrix(args.draft, args.applesilicon), separators=(",", ":"))
    print(line)
    output = os.environ.get("GITHUB_OUTPUT")
    if output:
        with open(output, "a", encoding="utf-8") as handle:
            handle.write(line + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
