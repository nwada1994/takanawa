"""Probe SIMU and ISOR selection of isotropic atoms against SHELXL."""
from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl

base = survey.micro()
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
lines = base.splitlines()
i = next(i for i, line in enumerate(lines) if line.startswith('C2 1 '))
lines[i] = ' '.join(lines[i].split()[:6] + ['0.035'])
del lines[i + 1]
iso = '\n'.join(lines) + '\n'
out = Path('out/simu-isor/selection')
for name, source, instruction in [
    ('simu_aniso', base, 'SIMU .004 .008 2 C1 C2'),
    ('simu_mixed', iso, 'SIMU .004 .008 2 C1 C2'),
    ('isor_aniso', base, 'ISOR .005 .01 C2'),
    ('isor_iso', iso, 'ISOR .005 .01 C2'),
]:
    text = shelxl.edited(source, ls_cycles=0, add=['MORE 3', instruction])
    survey.run_one(out, name, text, hkl)
    listing = shelxl.read_listing((out / name / 't.lst').read_text(encoding='latin-1'))
    print(name, 'restraints=', listing.n_restraints, 'goof=', listing.restrained_goof,
          'errors=', listing.errors, flush=True)
