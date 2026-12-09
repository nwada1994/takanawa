# Test data (not in git)

SHELXL CIFs downloaded by hand from the CCDC go here as `<CCDC number>.cif`.
They must embed `_shelx_res_file` and `_shelx_hkl_file`. Only this README and
`cases.toml` are committed; the CIFs and anything extracted from them stay
local (CCDC data are not redistributed).

`env/bin/python scripts/extract.py tests/data/X.cif` writes `X.res`/`X.hkl` next to it.
