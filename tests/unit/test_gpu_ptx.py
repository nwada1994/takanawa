"""The PTX of the CUDA kernels (src/takanawa/product.ptx, rows.ptx, solve.ptx, matrix.ptx and cg.ptx, made from native/product.cu, rows.cu,
solve.cu and matrix.cu by scripts/build_ptx.sh) is in git, so that nobody needs an NVIDIA tool to run takanawa, build the executable or run the tests.
What these tests keep: the PTX is that of the source (a change of a .cu without `scripts/build_ptx.sh` fails here), it is the
`.version` that the driver table says and the instructions that fix the order of the additions, and nothing of NVIDIA's
libraries is asked for or packed."""

import hashlib
import re
from pathlib import Path

import pytest

from takanawa import gpu, gpu_cg, gpu_matrix, gpu_rows, gpu_solve

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "src/takanawa/native/product.cu"
PTX = ROOT / "src/takanawa/product.ptx"
KERNELS = ["product", "rows", "solve", "matrix", "cg"]


def paths(name):
    return ROOT / ("src/takanawa/native/%s.cu" % name), ROOT / ("src/takanawa/%s.ptx" % name)


def header(name, kernel="product"):
    """The value of a line of the header that scripts/build_ptx.sh writes (`// product.cu sha256 (line ends LF): <hex>`)."""
    text = paths(kernel)[1].read_text(encoding="latin-1")
    found = re.search(r"^// %s[^:\n]*: *(.+)$" % re.escape(name), text, re.M)
    assert found, "the header of %s.ptx has no line `%s`" % (kernel, name)
    return found.group(1).strip()


@pytest.mark.parametrize("kernel", KERNELS)
def test_the_ptx_is_that_of_the_source(kernel):
    """The hash in the header is that of the source with its line ends made LF, so that a checkout with CRLF (Windows) has the
    same hash.  Fails when a .cu was changed and `scripts/build_ptx.sh` (`scripts/build_ptx.sh rows`) was not run (on a machine
    with CUDA 12.0's nvcc: docs/development.md)."""
    text = paths(kernel)[0].read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(text).hexdigest() == header("%s.cu sha256" % kernel, kernel), \
        "run scripts/build_ptx.sh%s: %s.cu changed" % ("" if kernel == "product" else " " + kernel, kernel)


@pytest.mark.parametrize("kernel", KERNELS)
def test_the_hash_does_not_depend_on_the_line_ends_of_the_checkout(kernel):
    text = paths(kernel)[0].read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(text.replace(b"\n", b"\r\n").replace(b"\r\n", b"\n")).hexdigest() == hashlib.sha256(text).hexdigest()
    assert b"\r" not in text, "%s.cu has a lone CR, which the hash of the header would count" % kernel


@pytest.mark.parametrize("kernel", KERNELS)
def test_the_ptx_is_text_with_a_header_that_says_how_it_was_made(kernel):
    data = paths(kernel)[1].read_bytes()
    assert b"\r" not in data and b"\0" not in data
    data.decode("ascii")
    assert len(data) < 200_000
    text = paths(kernel)[1].read_text(encoding="latin-1")
    assert re.search(r"^// nvcc -ptx -arch=compute_61 -fmad=false -O3 ", text, re.M)
    assert re.search(r"^// Cuda compilation tools, release 12\.0, V12\.0\.\d+; host compiler gcc 12\.", text, re.M)   # the older nvcc: PTX that r525 reads


def test_the_version_of_the_ptx_is_one_whose_driver_is_known():
    """`.version 8.0` (PTX ISA 8.0, CUDA 12.0) is read by the drivers of r525 and later (the PTX ISA documentation, Release
    History); `gpu.PTX_DRIVER` is what the message names to a user whose driver is older."""
    version = gpu.ptx_version()
    assert version == "8.0"
    assert gpu.PTX_DRIVER[version] == 525
    for kernel in KERNELS:
        text = paths(kernel)[1].read_text(encoding="latin-1")
        assert re.search(r"^\.version 8\.0$", text, re.M), kernel
        assert re.search(r"^\.target sm_61$", text, re.M) and re.search(r"^\.address_size 64$", text, re.M), kernel


def test_the_ptx_fixes_the_order_of_the_additions():
    """Every addition and multiplication of the kernel has its rounding written (`.rn`), so the driver's compiler has no
    instruction to fuse or reorder: the sums do not depend on the card.  Counted in the PTX: the fused multiply-adds and the
    additions of the float chunks and of the double sum."""
    text = PTX.read_text(encoding="latin-1")
    instructions = re.findall(r"^\s+((?:add|sub|mul|fma|div|mad)[.\w]*(?:f32|f64))\b", text, re.M)
    assert instructions
    assert all(".rn." in name for name in instructions), sorted(set(instructions))
    assert set(instructions) == {"fma.rn.f32", "add.rn.f32", "sub.rn.f32", "add.rn.f64"}
    assert not re.search(r"\b(?:atom|red)\.", text)                   # no atomic: one thread block writes an element of D
    # the TwoSum of the kernel of the final su is all there (four subtractions and two additions for each of the 32 elements of a
    # thread, where a chain ends: 4 times in a step of 16 rows, and after the last row): a compiler that took it for an identity of
    # real numbers would leave none of them
    exact = text[text.index(".entry tk_product_exact"):text.index(".entry tk_add_band_double")]
    assert len(re.findall(r"^\s+sub\.rn\.f32", exact, re.M)) == 4 * 32 * 5
    assert len(re.findall(r"^\s+fma\.rn\.f32", exact, re.M)) == 32 * 16
    assert not re.search(r"\b(?:mul|mad)[.\w]*f(?:32|64)\b|\bfma\.(?!rn)", exact)       # (no multiplication of floats but the fmaf)


def test_the_ptx_of_the_rows_fixes_the_rounding_of_every_operation():
    """The rows are made in float with the series of rows.cpp: every addition, multiplication, division, fused multiply-add and
    root of the PTX has its rounding written, and there is no approximate sine, cosine, exponential, reciprocal or root of the
    card (nor an atomic addition, a function of NVIDIA's library, or an instruction that a card of another make would round
    another way): the rows are the same bits on every card."""
    text = paths("rows")[1].read_text(encoding="latin-1")
    instructions = re.findall(r"^\s+((?:add|sub|mul|fma|div|mad|sqrt|rcp)[.\w]*(?:f32|f64))\b", text, re.M)
    assert instructions
    assert all(".rn." in name for name in instructions), sorted(set(instructions))
    assert not re.search(r"\.approx|\bsin\.|\bcos\.|\bex2\.|\blg2\.|\brsqrt\.|\b(?:atom|red)\.|\.func\b|\.ftz", text)
    assert len(re.findall(r"^\.visible \.entry ", text, re.M)) == 4
    for name in ("tk_rows_f", "tk_rows_heavy", "tk_rows_gather", "tk_rows_sums"):
        assert re.search(r"\b%s\b" % name, text), name


def test_the_ptx_of_the_solution_fixes_the_rounding_of_every_operation():
    """The sweep of the card's matrix is the same bits on every card: every addition, subtraction, multiplication, division and fused
    multiply-add has its rounding written, there is no approximate function, and the only atomic is the OR of a flag (whose result does
    not depend on the order)."""
    text = paths("solve")[1].read_text(encoding="latin-1")
    instructions = re.findall(r"^\s+((?:add|sub|mul|fma|div|mad|sqrt|rcp)[.\w]*(?:f32|f64))\b", text, re.M)
    assert instructions
    assert all(".rn." in name for name in instructions), sorted(set(instructions))
    assert not re.search(r"\.approx|\bsin\.|\bcos\.|\bex2\.|\blg2\.|\brsqrt\.|\.func\b|\.ftz|\bred\.", text)
    assert set(re.findall(r"\batom\.[\w.]+", text)) == {"atom.global.or.b32"}
    assert len(re.findall(r"^\.visible \.entry ", text, re.M)) == len(gpu_solve.FUNCTIONS) == 7
    assert not re.search(r"\bfma\.rn\.f64", text)       # (F in double has no fused multiply-add: the CPU's has none)
    for name in gpu_solve.FUNCTIONS:
        assert re.search(r"\b%s\b" % name.decode(), text), name
    assert re.search(r"\btk_solve_config\b", text)


def test_the_ptx_of_the_matrix_fixes_the_rounding_of_every_operation():
    """The matrix that stays on the card is the host's to the last bit: every product, sum and quotient of doubles has its rounding
    written (nothing for the compiler to fuse), the conversion to float is round-to-nearest, and the only atomic is the OR of a flag."""
    text = paths("matrix")[1].read_text(encoding="latin-1")
    instructions = re.findall(r"^\s+((?:add|sub|mul|fma|div|mad|sqrt|rcp)[.\w]*(?:f32|f64))\b", text, re.M)
    assert instructions
    assert set(instructions) == {"add.rn.f64", "mul.rn.f64", "div.rn.f64"}
    assert set(re.findall(r"\bcvt[.\w]*f(?:32|64)\b", text)) == {"cvt.rn.f32.f64"}
    assert not re.search(r"\.approx|\.func\b|\.ftz|\bred\.", text)
    assert set(re.findall(r"\batom\.[\w.]+", text)) == {"atom.global.or.b32"}
    assert len(re.findall(r"^\.visible \.entry ", text, re.M)) == len(gpu_matrix.FUNCTIONS) == 7
    for name in gpu_matrix.FUNCTIONS:
        assert re.search(r"\b%s\b" % name.decode(), text), name
    assert re.search(r"\btk_matrix_config\b", text)


def test_the_kernels_and_the_configuration_are_there():
    text = PTX.read_text(encoding="latin-1")
    for name in ("tk_product_upper", "tk_product_exact", "tk_add_band_double", "tk_config"):
        assert re.search(r"\b%s\b" % name, text), name
    assert len(re.findall(r"^\.visible \.entry ", text, re.M)) == 3


def test_the_ptx_is_in_git_and_taken_into_the_executable():
    """Not ignored by git (a generated file that is committed), written with LF, and a data file of the PyInstaller folder."""
    attributes = (ROOT / ".gitattributes").read_text()
    spec = (ROOT / "packaging/takanawa.spec").read_text()
    assert re.search(r"^\*\.cu +text +eol=lf$", attributes, re.M)
    for kernel in KERNELS:
        assert "%s.ptx" % kernel not in (ROOT / ".gitignore").read_text()
        assert "src/takanawa/%s.ptx text eol=lf" % kernel in attributes
        assert "%s.ptx" % kernel in spec and "%s.ptx" % kernel in (ROOT / "pyproject.toml").read_text()
    assert '"takanawa"' in spec
    assert gpu.PTX == PTX and gpu_rows.PTX == paths("rows")[1] and gpu_solve.PTX == paths("solve")[1]
    assert gpu_matrix.PTX == paths("matrix")[1] and gpu_cg.PTX == paths("cg")[1]


def test_no_nvidia_package_or_library_is_imported_or_named_by_takanawa():
    """Only the driver (libcuda.so.1, nvcuda.dll) by ctypes: no CUDA runtime, cuBLAS, cuda-python, cupy, numba, pycuda."""
    source = "\n".join(path.read_text(errors="replace") for path in (ROOT / "src/takanawa").rglob("*.py"))
    for name in ("cupy", "pycuda", "numba", "cuda-python", "cuda.bindings", "cuda.cuda", "nvidia.cuda", "libcudart", "cudart64", "libcublas",
                 "cublas64", "libnvrtc", "nvrtc64"):
        assert not re.search(r"(?m)^\s*(?:from|import)\s+%s\b" % re.escape(name), source), name
        if name.startswith(("lib", "cudart", "cublas", "nvrtc")):
            assert name not in source, name
    assert "libcuda.so.1" in source and "nvcuda.dll" in source
