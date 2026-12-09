"""Test five hypotheses for SIMU/ISOR overlap selection."""
from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl

base = survey.micro()
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
cases = {
    'same_simu_first': ['SIMU .004 .008 2 C1 C2', 'ISOR .005 .01 C2'],
    'same_isor_first': ['ISOR .005 .01 C2', 'SIMU .004 .008 2 C1 C2'],
    'different': ['SIMU .004 .008 2 C1 C2', 'ISOR .005 .01 C6'],
    'same_strong_isor': ['SIMU .1 .1 2 C1 C2', 'ISOR .001 .001 C2'],
    'same_rigu': ['RIGU .004 .008 C1 C2', 'ISOR .005 .01 C2'],
    'simu_rigu': ['SIMU .004 .008 2 C1 C2', 'RIGU .004 .008 C1 C2'],
}
for name, commands in cases.items():
    survey.run_one(Path('out/simu-isor/interaction'), name, shelxl.edited(base, ls_cycles=0, add=['MORE 3']+commands), hkl)
