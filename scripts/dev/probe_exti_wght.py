"""WGHT suggestion of an extinction run on the scale of Fo^2/(K m) and the uncorrected Fc^2
(tuning data only).  Usage: probe_exti_wght.py COD-NUMBER"""
import sys
from pathlib import Path

import numpy as np

from takanawa import extinction, job, weighting
from takanawa.dev import cifref, shelxl

original = job.refine_files
job.refine_files = lambda *a, **kw: original(*a, **{**kw, 'strict': False})
number = sys.argv[1]
deposit = cifref.read_deposit(Path('tests/data/cod/stage4') / (number + '.cif'))
text = shelxl.with_disp(shelxl.edited(deposit.res_text, drop={'ACTA'}, ls_cycles=100),
                        deposit.reference.dispersion)
work = Path('out/exti/wght') / number
work.mkdir(parents=True, exist_ok=True)
(work / 't.ins').write_text(text, encoding='latin-1')
(work / 't.hkl').write_text(deposit.hkl_text, encoding='latin-1')
result = job.refine_files(work / 't.ins', work / 't.hkl', work / 't.res')
r = result.refinement
fo = r.ls.observations.fo_sq
fo_sq, sigma = fo.data().as_numpy_array(), fo.sigmas().as_numpy_array()
corrected = r.ls.fc_sq.data().as_numpy_array()
k = r.ls.scale_factor()
m = extinction.multipliers(r.extinction, r.model.xray_structure.unit_cell(), r.model.wavelength,
                           fo.indices(), corrected)
n = r.n_parameters
print('current      ', weighting.suggest(fo_sq, sigma, corrected, k, n))
print('Fo/(Km), raw ', weighting.suggest(fo_sq / m, sigma / m, corrected / m, k, n))
