"""Compare the tables of the atoms and of the cycles of takanawa's listings with shelxl's saved ones (step L-6c).

usage: probe_listing_atoms.py LABEL [CASE...]         per input: the three tables against shelxl's
       probe_listing_atoms.py LABEL --details [CASE...]   and every difference

takanawa's listings come from out/<LABEL>/<case>/takanawa/t.lst (run `probe_listing_format.py LABEL` first);
shelxl's from the saved runs of the listing survey (out/l6survey of the main checkout and
out/listing-survey).  The criteria are those of docs/spec.md section 2 (takanawa/dev/listing_atoms_check.py).
"""
from pathlib import Path
import sys

from takanawa.dev import listing_atoms_check as lac

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')
SHELXL_DIRS = (MAIN / 'out/l6survey', MAIN / 'out/listing-survey')


def shelxl_text(case):
    for base in SHELXL_DIRS:
        p = base / case / 'shelxl' / 't.lst'
        if p.exists():
            return p.read_text(encoding='latin-1')
    return None


def takanawa_text(label, case):
    p = ROOT / 'out' / label / case / 'takanawa' / 't.lst'
    return p.read_text(encoding='latin-1') if p.exists() else None


def main():
    args = sys.argv[1:]
    label = args.pop(0)
    details = '--details' in args
    only = [a for a in args if not a.startswith('--')]
    cases = sorted({p.name for base in SHELXL_DIRS for p in base.iterdir() if p.is_dir()})
    totals = {}
    print('%-16s %-24s %-24s %-22s' % ('case', 'atoms (v/ok su/ok first)', 'parameters (rows ok su)',
                                       'correlation'))
    for case in cases:
        if only and case not in only:
            continue
        s, t = shelxl_text(case), takanawa_text(label, case)
        if s is None or t is None:
            continue
        sa, ta = lac.read_atom_table(s), lac.read_atom_table(t)
        diff_a, ca = lac.atom_differences(sa, ta) if sa is not None else ([], {})
        sp, tp = lac.read_parameter_tables(s), lac.read_parameter_tables(t)
        diff_p, cp = lac.parameter_differences(sp, tp)
        sc, tc = lac.read_correlations(s), lac.read_correlations(t)
        diff_c, cc = lac.correlation_differences(sc, tc)
        atoms = ('%d/%d %d/%d %d/%d' % (ca['values_ok'], ca['values'], ca['su_ok'], ca['su'], ca['first_ok'],
                                        ca['first'])) if ca else '-'
        params = ('%d/%d %d/%d' % (cp['values_ok'], cp['rows'], cp['su_ok'], cp['su_judged'])) if cp['rows'] else \
            ('tables %d/%d' % (len(sp), len(tp)))
        corr = ('%d/%d p%d d%.3f' % (cc['ok'], cc['pairs'], cc['same_place'], cc['max_diff'])) if cc['pairs'] else \
            'tables %d/%d' % (len(sc), len(tc))
        print('%-16s %-24s %-24s %-22s  diffs %d/%d/%d' % (case, atoms, params, corr,
                                                           len(diff_a), len(diff_p), len(diff_c)))
        for key in ('values', 'values_ok', 'su', 'su_ok', 'first', 'first_ok'):
            totals['atoms.' + key] = totals.get('atoms.' + key, 0) + ca.get(key, 0)
        for key in ('rows', 'values_ok', 'su_judged', 'su_ok'):
            totals['params.' + key] = totals.get('params.' + key, 0) + cp.get(key, 0)
        for key in ('pairs', 'ok', 'same_place', 'same_set'):
            totals['corr.' + key] = totals.get('corr.' + key, 0) + cc.get(key, 0)
        if details:
            for name, diffs in (('atoms', diff_a), ('parameters', diff_p), ('correlations', diff_c)):
                for d in diffs[:40]:
                    print('    %s: %s' % (name, d))
    print(totals)


if __name__ == '__main__':
    main()
