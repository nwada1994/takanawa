"""Observe SHELXL special-position restraint rows using one locked VM at a time."""
from pathlib import Path
import json
import re
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path('out/special-restraints/observe')

def main():
    base = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    base = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', base, flags=re.M)
    base = re.sub(r'^(C2 1) \S+ \S+ \S+', r'\1 .100000 .133333333 .020000', base, flags=re.M)
    base = re.sub(r'^(C3 1) \S+ \S+ \S+', r'\1 .190000 .180000 .020000', base, flags=re.M)
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    commands = {'delu': 'DELU C1 C2 C3', 'rigu': 'RIGU C1 C2 C3',
                'rigu_all': 'RIGU', 'simu': 'SIMU C1 C2 C3', 'simu_all': 'SIMU',
                'isor': 'ISOR C1', 'flat': 'FLAT C1 C2 C3 C4',
                'chiv': 'CHIV C1', 'same': 'SAME C1 C2 C3'}
    results = {}
    for name, command in commands.items():
        d = (OUT / name).resolve()
        d.mkdir(parents=True, exist_ok=True)
        text = shelxl.edited(base, ls_cycles=0, add=['MORE 3', command])
        (d/'t.ins').write_text(text, encoding='latin-1')
        (d/'t.hkl').write_text(hkl, encoding='latin-1')
        result = shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=240)
        (d/'stdout.txt').write_text(result.stdout + result.stderr)
        listing = (d/'t.lst').read_text(encoding='latin-1')
        parsed = shelxl.read_listing(listing)
        results[name] = {'returncode': result.returncode, 'errors': parsed.errors,
                         'n_restraints': parsed.n_restraints,
                         'restrained_goof': parsed.restrained_goof,
                         'lines': [line for line in listing.splitlines() if re.search(
                             r'DELU|RIGU|SIMU|ISOR|FLAT|SAME|CHIV|restraint|Warning', line)]}
        (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, json.dumps(results[name]), flush=True)

if __name__ == '__main__':
    main()
