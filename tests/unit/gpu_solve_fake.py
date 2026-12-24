"""The kernels of native/solve.cu on the CPU, for the fake driver of gpu_fake.py (`FakeDriver(solve=True)`): the block Gauss-Jordan sweep of
the card's matrix (the upper triangle in bands of 128 rows of floats, the rows padded to a multiple of 4), made with numpy in double precision
and stored in float, and the products with the matrix.  Not the arithmetic of the card (the sums differ in the last bits): the order of the
launches, the memory that they touch and the answers that they give are what the tests check."""

import ctypes

import numpy as np

from takanawa import gpu, gpu_solve


def _floats(address, count):
    return np.ctypeslib.as_array((ctypes.c_float * count).from_address(address))


def read_matrix(address, p):
    """(the floats of the matrix of the card, its upper triangle as a p x p float32 array)."""
    ld = gpu_solve.pad4(p)
    flat = _floats(address, gpu.band_elements(ld))
    square = np.zeros((p, p), dtype=np.float32)
    for band in range(-(-p // gpu.TILE_ROWS)):
        top = band * gpu.TILE_ROWS
        rows = min(gpu.TILE_ROWS, p - top)
        start = gpu_solve.band_offset(band, p)
        square[top:top + rows, top:] = flat[start:start + gpu.TILE_ROWS * (ld - top)].reshape(gpu.TILE_ROWS, ld - top)[:rows, :p - top]
    return flat, square


def write_matrix(flat, square, p):
    ld = gpu_solve.pad4(p)
    for band in range(-(-p // gpu.TILE_ROWS)):
        top = band * gpu.TILE_ROWS
        rows = min(gpu.TILE_ROWS, p - top)
        start = gpu_solve.band_offset(band, p)
        flat[start:start + gpu.TILE_ROWS * (ld - top)].reshape(gpu.TILE_ROWS, ld - top)[:rows, :p - top] = square[top:top + rows, top:]


def symmetric(square):
    return np.triu(square) + np.triu(square, 1).T


def copy_of(params, function):
    """The arguments of a launch as numbers (the driver copies them when the kernel is launched)."""
    kinds = ARGUMENTS[function]
    return [kind.from_address(params[i]).value for i, kind in enumerate(kinds)]


P64 = ctypes.c_uint64
I32 = ctypes.c_int
ARGUMENTS = {
    "tk_sweep_gather": (P64, P64, I32, I32, I32),
    "tk_sweep_pivot": (P64, P64, I32, I32, I32, P64),
    "tk_sweep_scale": (P64, P64, P64, I32, I32),
    "tk_sweep_update": (P64, P64, P64, P64, I32, I32, I32),
    "tk_symv_rows": (P64, P64, P64, I32),
    "tk_symv_columns": (P64, P64, P64, I32),
    "tk_fc_double": (P64,) * 19 + (I32,) * 7,
}


def touches(function, arguments):
    return tuple(a for a, kind in zip(arguments, ARGUMENTS[function]) if kind is P64 and a)


def launch(function, a):
    {"tk_sweep_gather": gather, "tk_sweep_pivot": pivot, "tk_sweep_scale": scale, "tk_sweep_update": update,
     "tk_symv_rows": symv_rows, "tk_symv_columns": symv_columns, "tk_fc_double": fc_double}[function](*a)


def gather(matrix, x, p, k0, nbk):
    _, square = read_matrix(matrix, p)
    _floats(x, nbk * p)[:] = symmetric(square)[k0:k0 + nbk].ravel()


def pivot(x, block, p, k0, nbk, flag):
    rows = _floats(x, nbk * p).reshape(nbk, p)[:, k0:k0 + nbk].astype(np.float64)
    out = np.zeros((gpu_solve.NB, gpu_solve.NB))
    bad = 0
    try:
        np.linalg.cholesky(rows)
        minus_inverse = -np.linalg.inv(rows)
    except np.linalg.LinAlgError:
        minus_inverse, bad = -np.eye(nbk), 1
    if not np.all(np.isfinite(minus_inverse)):
        minus_inverse, bad = -np.eye(nbk), bad | 2
    out[:nbk, :nbk] = minus_inverse
    out[np.arange(nbk, gpu_solve.NB), np.arange(nbk, gpu_solve.NB)] = -1.0
    _floats(block, gpu_solve.NB * gpu_solve.NB)[:] = out.astype(np.float32).ravel()
    if bad:
        word = np.ctypeslib.as_array((ctypes.c_int * 1).from_address(flag))
        word[0] |= bad


def scale(block, x, w, p, nbk):
    minus_inverse = _floats(block, gpu_solve.NB * gpu_solve.NB).reshape(gpu_solve.NB, gpu_solve.NB)[:nbk, :nbk].astype(np.float64)
    rows = _floats(x, nbk * p).reshape(nbk, p).astype(np.float64)
    _floats(w, nbk * p)[:] = (-(minus_inverse @ rows)).astype(np.float32).ravel()


def update(matrix, x, w, block, p, k0, nbk):
    flat, square = read_matrix(matrix, p)
    rows = _floats(x, nbk * p).reshape(nbk, p).astype(np.float64)
    columns = _floats(w, nbk * p).reshape(nbk, p)
    new = (square.astype(np.float64) - rows.T @ columns.astype(np.float64)).astype(np.float32)
    minus_inverse = _floats(block, gpu_solve.NB * gpu_solve.NB).reshape(gpu_solve.NB, gpu_solve.NB)
    new[k0:k0 + nbk, :] = columns                       # (the rows of K: W; the part left of the diagonal is not used)
    new[:, k0:k0 + nbk] = columns.T                     # (the columns of K)
    new[k0:k0 + nbk, k0:k0 + nbk] = minus_inverse[:nbk, :nbk]
    write_matrix(flat, np.triu(new), p)


def symv_rows(matrix, vector, out, p):
    _, square = read_matrix(matrix, p)
    v = np.ctypeslib.as_array((ctypes.c_double * p).from_address(vector))
    np.ctypeslib.as_array((ctypes.c_double * p).from_address(out))[:] = np.triu(square).astype(np.float64) @ v


def symv_columns(matrix, vector, out, p):
    _, square = read_matrix(matrix, p)
    v = np.ctypeslib.as_array((ctypes.c_double * p).from_address(vector))
    np.ctypeslib.as_array((ctypes.c_double * p).from_address(out))[:] += np.triu(square, 1).astype(np.float64).T @ v


def fc_double(hkl, f0, d_star_sq, add, x, y, z, u, u_iso, occ, weight, type_start, fp, fdp, rot, trans, t_inv, f_out, i_out,
              n, na, ns, nt, centric, n_ltr, any_iso):
    """F in double: the CPU's own kernel (rows.cpp tk_rows without the derivatives), which the card's makes bit for bit."""
    from takanawa import native_rows
    model = native_rows._Model(n_atoms=na, n_ops=ns, n_types=nt, centric=centric, n_ltr=n_ltr, x=x, y=y, z=z, u=u, u_iso=u_iso, occ=occ,
                               weight=weight, type_start=type_start, fp=fp, fdp=fdp, rot=rot, trans=trans, t_inv=t_inv, any_iso=any_iso)
    code = native_rows.LIB.tk_rows(ctypes.addressof(model), n, hkl, f0, d_star_sq, add or None, f_out, i_out, None, None, None)
    assert code == 0
