"""Bounded SIMU/ISOR observations; output remains outside git."""
from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl

base = survey.micro().replace('90 90 90', '90 110 90', 1)
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
cases = {
    'simu': ['SIMU .004 .008 2 C1 C2'],
    'isor': ['ISOR .005 .01 C2'],
    'all': ['SIMU'],
    'dist_below': ['SIMU .004 .008 1.449 C1 C2'],
    'dist_above': ['SIMU .004 .008 1.451 C1 C2'],
    'overlap': ['SIMU .004 .008 2 C1 C2', 'SIMU .002 .006 2 C1 C2'],
    'simu_small1': ['SIMU .00001 .00001 2 C1 C2'],
    'simu_small2': ['SIMU .00002 .00002 2 C1 C2'],
    'isor_small1': ['ISOR .00001 .00001 C2'],
    'isor_small2': ['ISOR .00002 .00002 C2'],
}
for name, lines in cases.items():
    text = shelxl.edited(base, ls_cycles=1 if 'small' in name else 0, add=['MORE 3'] + lines)
    survey.run_one(Path('out/simu-isor/core'), name, text, hkl)
