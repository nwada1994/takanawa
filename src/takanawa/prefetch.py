"""The extension modules of cctbx that every run imports, loaded by a thread of their own while the main thread imports the Python modules
(issue #10, the start of a small structure).

Importing the ~40 Boost.Python extension modules of cctbx, scitbx, smtbx and iotbx takes about a third of the time of the imports of a run, and
most of it is the loader's (mapping the library, its relocations and the dependent libraries), which the main thread does in turn while
it could compile and run the Python modules.  `ctypes.CDLL` releases the interpreter lock while the loader works, so a thread that opens
the extension modules ahead of the import makes the loader's part overlap with the Python part: on macOS the imports of a run take 0.45 s
without it and 0.36 s with it.  The import of a module that the thread has opened finds it loaded and only runs its start-up function, in the
order, and with the flags, that the import has always had; what the thread does is only the opening of the file, not the import.

The thread is joined before the main thread imports the first module of cctbx (`cli.main` imports numpy beside it, then waits).  Opening an
extension module runs its static initializers, which enter types in the one registry of Boost.Python, and the start-up functions of the
modules enter theirs in the same registry, which has no lock: the two must not run at the same time.  So there is also no thread in
the loader when the workers of `-t` are forked, which would leave the loader's lock held in the child.

Only on macOS.  On Linux the loader is quick (the imports of a run take no less time with the thread: docs/findings/speed.md), so
there is nothing to overlap, and the thread would only be a risk; Windows was not tried (the DLLs are found by the folders that the import adds,
which this thread does not).

`MODULES` are the modules ending in `_ext` that `import takanawa.job` loads, in the order it loads them (tests/unit/test_prefetch.py says so).
"""

import importlib.machinery
import sys
import threading

MODULES = (
    "boost_python_meta_ext", "boost_optional_ext", "std_pair_ext", "scitbx_array_family_flex_ext", "scitbx_stl_set_ext",
    "scitbx_stl_vector_ext", "scitbx_stl_map_ext", "scitbx_random_ext", "cctbx_array_family_flex_ext", "cctbx_adptbx_ext",
    "scitbx_array_family_shared_ext", "scitbx_math_ext", "scitbx_linalg_ext", "boost_rational_ext", "cctbx_covariance_ext",
    "cctbx_uctbx_ext", "cctbx_eltbx_attenuation_coefficient_ext", "cctbx_eltbx_tiny_pse_ext", "cctbx_eltbx_xray_scattering_ext",
    "cctbx_sgtbx_ext", "cctbx_miller_ext", "cctbx_asymmetric_map_ext", "cctbx_crystal_ext", "cctbx_geometry_ext",
    "scitbx_cubicle_neighbors_ext", "cctbx_maptbx_ext", "scitbx_fftpack_ext", "cctbx_xray_ext", "cctbx_math_ext",
    "cctbx_eltbx_neutron_ext", "scitbx_lbfgs_ext", "cctbx_eltbx_wavelengths_ext", "iotbx_shelx_ext",
    "smtbx_refinement_constraints_ext", "scitbx_sparse_ext", "smtbx_refinement_least_squares_ext",
    "scitbx_lstbx_normal_equations_ext", "smtbx_structure_factors_direct_ext", "smtbx_refinement_restraints_ext",
    "cctbx_adp_restraints_ext", "cctbx_geometry_restraints_ext", "cctbx_eltbx_covalent_radii_ext",
)


def _open_all():
    import ctypes
    mode = ctypes.DEFAULT_MODE        # (boost_adaptbx's import_ext gives the modules RTLD_GLOBAL | RTLD_NOW on Linux only)
    for name in MODULES:
        try:
            spec = importlib.machinery.PathFinder.find_spec(name)
            if spec is not None and spec.origin:
                ctypes.CDLL(spec.origin, mode=mode)
        except Exception:       # noqa: BLE001 - the import that follows says what is wrong, if anything is
            pass


def start():
    """The thread that opens the extension modules (started), or None where none is made."""
    if sys.platform != "darwin":
        return None
    thread = threading.Thread(target=_open_all, name="takanawa-prefetch", daemon=True)
    thread.start()
    return thread
