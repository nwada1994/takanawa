"""SIMU and ISOR selection, numeric boundary and overlap probes."""
from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl

base = survey.micro()
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
part = base.replace('C1 1 ', 'PART 1\nC1 1 ').replace('C2 1 ', 'PART 2\nC2 1 ').replace('C3 1 ', 'PART 0\nC3 1 ')
isolated = ['CONN 0 C2']
cases = {
    'equal': (base, ['SIMU .004 .008 1.45 C1 C2']),
    'negative': (base, ['SIMU -.004 -.008 2 C1 C2', 'ISOR -.005 -.01 C2']),
    'zero': (base, ['SIMU 0 0 2 C1 C2', 'ISOR 0 0 C2']),
    'part': (part, ['SIMU .004 .008 2 C1 C2']),
    'isor_overlap': (base, ['ISOR .005 .01 C2', 'ISOR .002 .004 C2']),
    'simu_isolated': (base, isolated + ['SIMU .004 .008 2 C1 C2']),
    'isor_isolated': (base, isolated + ['ISOR .005 .01 C2']),
    'isor_all': (base, ['ISOR']),
}
for name, (source, commands) in cases.items():
    survey.run_one(Path('out/simu-isor/rules'), name, shelxl.edited(source, ls_cycles=0, add=['MORE 3']+commands), hkl)
