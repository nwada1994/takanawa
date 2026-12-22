import os
import sys

if sys.platform == "win32":
    # The BLAS of the Windows folder is Intel MKL, which opens the DLL of its threading layer by name when it first needs it.
    # The folder has the Intel OpenMP layer only (packaging/left_out.py), so a MKL_THREADING_LAYER of the user's (TBB, GNU,
    # SEQUENTIAL) would stop the first matrix product with "Intel MKL FATAL ERROR: Cannot load mkl_tbb_thread.2.dll".  It is
    # set to INTEL whatever it was, before numpy is loaded; MKL_NUM_THREADS and OMP_NUM_THREADS (which -t sets) still count.
    os.environ["MKL_THREADING_LAYER"] = "INTEL"

from takanawa.cli import main  # noqa: E402

sys.exit(main())
