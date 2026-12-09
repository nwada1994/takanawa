"""Bounded SHELXL CHIV observations; sequential runs in out/chiv."""
from pathlib import Path
import sys
import json
import re
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path(__file__).resolve().parents[2] / 'out/chiv/observe'


def main():
    base = survey.micro()
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    lines = base.splitlines(keepends=True)
    i = next(i for i, line in enumerate(lines) if line.startswith('C2 1 '))
    j = next(i for i, line in enumerate(lines) if line.startswith('C4 1 '))
    lines[i:i+2], lines[j:j+2] = lines[j:j+2], lines[i:i+2]
    swapped = ''.join(lines)
    cases = {
        'riding_h': (base.replace('SFAC C', 'SFAC C H').replace('UNIT 12', 'UNIT 12 2').replace(' 0.041000 0.004000 0.001000 0.001000\n', ' 0.041000 0.004000 0.001000 0.001000\nAFIX 13\nH1 2 0.303571429 0.213333333 0.200000000 11 -1.2\nAFIX 0\n'), ['CHIV 1 .1 C3']),
        'special_centre': (base.replace('LATT 1', 'LATT 1\nSYMM -x,y,-z').replace('C3 1 0.303571429 0.213333333 0.136250000', 'C3 1 0 0.213333333 0'), ['CHIV 1 .1 C3']),
        'baseline': (base, ['CHIV 1 .1 C3']),
        'file_order': (swapped, ['CHIV 1 .1 C3']),
        'residue': (base.replace('C1 1', 'RESI 1 LIG\nC1 1'), ['CHIV_LIG 1 .1 C3']),
        'res_all': (base.replace('C1 1', 'RESI 1 LIG\nC1 1'), ['CHIV_* 1 .1 C3']),
        'threshold2': (base, ['CHIV .189 .1 C3']),
        'threshold3': (base, ['CHIV .289 .1 C3']),
        'threshold4': (base, ['CHIV .389 .1 C3']),

        'part_one': (base.replace('C2 1', 'PART 1\nC2 1').replace('C4 1', 'PART 2\nC4 1').replace('C5 1', 'PART 0\nC5 1'), ['CHIV 1 .1 C3']),
        'eqiv': (base.replace('C4 1 0.392857143 0.206666667 0.125000000', 'C4 1 0.607142857 0.793333333 0.875000000'), ['CHIV 1 .1 C3']),
        'sigma_floor': (base, ['CHIV 1 .00001 C3']),

        'reorder': (base.replace('C2 1', 'TEMPATOM 1').replace('C4 1', 'C2 1').replace('TEMPATOM 1', 'C4 1'), ['CHIV 1 .1 C3']),
        'numeric_names': (base.replace('C2 1', 'C10 1'), ['CHIV 1 .1 C3']),
        'two': (base, ['FREE C3 C5', 'CHIV 1 .1 C3']),
        'four': (base, ['BIND C3 C1', 'CHIV 1 .1 C3']),
        'duplicate': (base, ['CHIV 1 .1 C3 C3']),
        'negative': (base, ['CHIV -1 .1 C3']),
        'defs': (base, ['DEFS .03 .2 .005 .06', 'CHIV 1 C3']),
        'zero_sigma': (base, ['CHIV 1 0 C3']),
        'negative_sigma': (base, ['CHIV 1 -.1 C3']),
        'fvar': (base.replace('FVAR .8', 'FVAR .8 .7'), ['CHIV 21.5 .1 C3']),
        'fvar_negative': (base.replace('FVAR .8', 'FVAR .8 .7'), ['CHIV -21.5 .1 C3']),
        'table_swap': (base.replace('C2 1', 'C2TMP 1').replace('C4 1', 'C2 1').replace('C2TMP 1', 'C4 1').replace('C2 1 0.392857143 0.206666667 0.125000000', 'C2TMP 1 0.392857143 0.206666667 0.125000000').replace('C4 1 0.246428571 0.133333333 0.125000000', 'C2 1 0.246428571 0.133333333 0.125000000').replace('C2TMP 1', 'C4 1'), ['CHIV 1 .1 C3']),
        'explicit_h': (base.replace('SFAC C', 'SFAC C H').replace('UNIT 12', 'UNIT 10 2').replace('C6 1 0.428571429 0.333333333 0.312500000', 'H1 2 0.303571429 0.213333333 0.200000000'), ['CHIV 1 .1 C3']),
        'zero': (base, ['CHIV C3']),

    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT/'results-selected.json').unlink(missing_ok=True)
    unknown = set(sys.argv[1:]) - cases.keys()
    if unknown:
        raise SystemExit('Unknown cases: ' + ', '.join(sorted(unknown)))
    results = {}
    for name, (text, lines) in cases.items():
        if len(sys.argv) > 1 and name not in sys.argv[1:]:
            continue
        directory = OUT / name
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(shelxl.edited(text, ls_cycles=0, add=([] if name.startswith('threshold') else ['MORE 3'])+lines), encoding='latin-1')
        (directory/'t.hkl').write_text(hkl, encoding='latin-1')
        result = shelxl.run(directory.resolve(), 't', flags=('-t1',), mem='2g', timeout=240)
        (directory/'stdout.txt').write_text(result.stdout+result.stderr)
        lst = (directory/'t.lst').read_text(encoding='latin-1')
        parsed = shelxl.read_listing(lst)
        results[name] = {'returncode': result.returncode, 'errors': parsed.errors,
                         'restraints': parsed.n_restraints, 'goof': parsed.goof,
                         'restrained_goof': parsed.restrained_goof,
                         'lines': [line for line in lst.splitlines() if re.search(r'CHIV|restraint|[Ww]arning', line)]}
        print(name, json.dumps(results[name]), flush=True)
    (OUT/'results-selected.json').write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    main()
