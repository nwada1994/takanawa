"""Additional converged and zero-cycle CHIV comparisons, sequential SHELXL."""
from pathlib import Path
import argparse
import re
import numpy as np
import probe_dfix_weights as p
import probe_dfix_final as final
import probe_sadi_final  # audit independent parameter coverage
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):

    OUT = Path('out/chiv/extra')
    base = p.micro()
    hkl = p.data(base, dmin=1.1)
    r, eq = p.state(base, hkl)
    base = p.base.scenarios.with_osf(base, np.sqrt(eq['k']))
    special = base.replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    coordinates = {'C2': (0, .1333333, 0), 'C3': (.1, .1333333, 0),
                   'C4': (.1, .23, 0), 'C5': (.1, .1333333, .09)}
    def shift(match):
        fields = match.group().split()
        if fields[0] in coordinates:
            fields[2:5] = map(str, coordinates[fields[0]])
        return ' '.join(fields)
    special = re.sub(r'^C\d+ 1 [^\n]+', shift, special, flags=re.M)
    cases = [
        ('fvar_positive', re.sub(r'^(FVAR \S+)', r'\1 .7', base, flags=re.M), ['CHIV 21.5 .1 C3'], 100),
        ('fvar_negative', re.sub(r'^(FVAR \S+)', r'\1 .7', base, flags=re.M), ['CHIV -21.5 .1 C3'], 100),
        ('eqiv', base.replace('C4 1 0.392857143 0.206666667 0.125000000', 'C4 1 0.607142857 0.793333333 0.875000000'), ['CHIV .05 .02 C3'], 100),
        ('residue', base.replace('C1 1', 'RESI 1 LIG\nC1 1'), ['CHIV_LIG .05 .02 C3'], 100),
        ('defs', base, ['DEFS .03 .2', 'CHIV .05 C3'], 100),
        ('reorder', base.replace('C2 1', 'TEMP 1').replace('C4 1', 'C2 1').replace('TEMP 1', 'C4 1'), ['CHIV .05 .02 C3'], 100),
        ('special_neighbour', special, ['CHIV .05 .02 C3'], 100),
        ('ls_zero', base, ['CHIV .05 .02 C3'], 0),
    ]
    parser = argparse.ArgumentParser()
    parser.add_argument('--cases', nargs='*')
    args = parser.parse_args()
    if args.cases is not None:
        unknown = set(args.cases) - {case[0] for case in cases}
        if not args.cases or unknown:
            parser.error('Unknown or empty case selection: ' + ', '.join(sorted(unknown)))
    for name, text, extra, cycles in cases:
        if args.cases and name not in args.cases:
            continue
        case_hkl = hkl
        if name == 'special_neighbour':
            case_hkl = p.data(text, dmin=1.1)
            _, special_eq = p.state(text, case_hkl)
            text = p.base.scenarios.with_osf(text, np.sqrt(special_eq['k']))
        text = p.shelxl.edited(text, ls_cycles=cycles, add=extra+['MORE 3'])
        result = final.run_case(OUT, name, text, case_hkl, statistics_only=cycles == 0)
        if result['failures'] or (cycles and not result['converged']):
            print('FAILED OR NOT CONVERGED', name, flush=True)
