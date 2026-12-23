"""The PTX of the CUDA kernel (src/takanawa/product.ptx, made from native/product.cu by scripts/build_ptx.sh) is in git, so that
nobody needs an NVIDIA tool to run takanawa, build the executable or run the tests.  What these tests keep: the PTX is that of
the source (a change of product.cu without `scripts/build_ptx.sh` fails here), it is the `.version` that the driver table says
and the instructions that fix the order of the additions, and nothing of NVIDIA's libraries is asked for or packed."""

import hashlib
import re
from pathlib import Path

from takanawa import gpu

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "src/takanawa/native/product.cu"
PTX = ROOT / "src/takanawa/product.ptx"


def header(name):
    """The value of a line of the header that scripts/build_ptx.sh writes (`// product.cu sha256 (line ends LF): <hex>`)."""
    text = PTX.read_text(encoding="latin-1")
    found = re.search(r"^// %s[^:\n]*: *(.+)$" % re.escape(name), text, re.M)
    assert found, "the header of product.ptx has no line `%s`" % name
    return found.group(1).strip()


def test_the_ptx_is_that_of_the_source():
    """The hash in the header is that of product.cu with its line ends made LF, so that a checkout with CRLF (Windows) has the
    same hash.  Fails when product.cu was changed and `scripts/build_ptx.sh` was not run (on a machine with CUDA 12.0's nvcc:
    docs/development.md)."""
    text = SOURCE.read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(text).hexdigest() == header("product.cu sha256"), "run scripts/build_ptx.sh: product.cu changed"


def test_the_hash_does_not_depend_on_the_line_ends_of_the_checkout():
    text = SOURCE.read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(text.replace(b"\n", b"\r\n").replace(b"\r\n", b"\n")).hexdigest() == hashlib.sha256(text).hexdigest()
    assert b"\r" not in text, "product.cu has a lone CR, which the hash of the header would count"


def test_the_ptx_is_text_with_a_header_that_says_how_it_was_made():
    data = PTX.read_bytes()
    assert b"\r" not in data and b"\0" not in data
    data.decode("ascii")
    assert len(data) < 120_000
    text = PTX.read_text(encoding="latin-1")
    assert re.search(r"^// nvcc -ptx -arch=compute_61 -fmad=false -O3 ", text, re.M)
    assert re.search(r"^// Cuda compilation tools, release 12\.0, V12\.0\.\d+; host compiler gcc 12\.", text, re.M)   # the older nvcc: PTX that r525 reads


def test_the_version_of_the_ptx_is_one_whose_driver_is_known():
    """`.version 8.0` (PTX ISA 8.0, CUDA 12.0) is read by the drivers of r525 and later (the PTX ISA documentation, Release
    History); `gpu.PTX_DRIVER` is what the message names to a user whose driver is older."""
    version = gpu.ptx_version()
    assert version == "8.0"
    assert gpu.PTX_DRIVER[version] == 525
    text = PTX.read_text(encoding="latin-1")
    assert re.search(r"^\.target sm_61$", text, re.M) and re.search(r"^\.address_size 64$", text, re.M)


def test_the_ptx_fixes_the_order_of_the_additions():
    """Every addition and multiplication of the kernel has its rounding written (`.rn`), so the driver's compiler has no
    instruction to fuse or reorder: the sums do not depend on the card.  Counted in the PTX: the fused multiply-adds and the
    additions of the float chunks and of the double sum."""
    text = PTX.read_text(encoding="latin-1")
    instructions = re.findall(r"^\s+((?:add|sub|mul|fma|div|mad)[.\w]*(?:f32|f64))\b", text, re.M)
    assert instructions
    assert all(".rn." in name for name in instructions), sorted(set(instructions))
    assert set(instructions) == {"fma.rn.f32", "add.rn.f32", "add.rn.f64"}
    assert not re.search(r"\b(?:atom|red)\.", text)                   # no atomic: one thread block writes an element of D


def test_the_kernels_and_the_configuration_are_there():
    text = PTX.read_text(encoding="latin-1")
    for name in ("tk_product_upper", "tk_add_upper_double", "tk_config"):
        assert re.search(r"\b%s\b" % name, text), name
    assert len(re.findall(r"^\.visible \.entry ", text, re.M)) == 2


def test_the_ptx_is_in_git_and_taken_into_the_executable():
    """Not ignored by git (a generated file that is committed), written with LF, and a data file of the PyInstaller folder."""
    assert "product.ptx" not in (ROOT / ".gitignore").read_text()
    attributes = (ROOT / ".gitattributes").read_text()
    assert re.search(r"^\*\.cu +text +eol=lf$", attributes, re.M) and "src/takanawa/product.ptx text eol=lf" in attributes
    spec = (ROOT / "packaging/takanawa.spec").read_text()
    assert "product.ptx" in spec and '"takanawa"' in spec
    assert gpu.PTX == PTX


def test_no_nvidia_package_or_library_is_imported_or_named_by_takanawa():
    """Only the driver (libcuda.so.1, nvcuda.dll) by ctypes: no CUDA runtime, cuBLAS, cuda-python, cupy, numba, pycuda."""
    source = "\n".join(path.read_text(errors="replace") for path in (ROOT / "src/takanawa").rglob("*.py"))
    for name in ("cupy", "pycuda", "numba", "cuda-python", "cuda.bindings", "cuda.cuda", "nvidia.cuda", "libcudart", "cudart64", "libcublas",
                 "cublas64", "libnvrtc", "nvrtc64"):
        assert not re.search(r"(?m)^\s*(?:from|import)\s+%s\b" % re.escape(name), source), name
        if name.startswith(("lib", "cudart", "cublas", "nvrtc")):
            assert name not in source, name
    assert "libcuda.so.1" in source and "nvcuda.dll" in source
