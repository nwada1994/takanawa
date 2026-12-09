"""Acceptance cases for ISOR after controlling boundary connectivity (D-22)."""
import argparse
import json
from pathlib import Path

from takanawa.dev import cifref, shelxl
from takanawa.shelx import insfile
import probe_dfix_final as final
import probe_isor_triclinic as diagnostic
import probe_restraint_combo_synthetic as combo


def inputs():
    for command, name, extra in [
        ('ISOR .02 .04 C5', 'bind', ['BIND C4 C5']),
        ('ISOR .02 .02 C5', 'equal-02', []),
        ('ISOR .04 .04 C5', 'equal-04', []),
        ('SIMU .01 .02 2 C1 C2', 'simu', []),
    ]:
        for cycles in (0, 1, 100):
            text, hkl = diagnostic.case(diagnostic.ANGLES['triclinic'], cycles, command, extra)
            yield f'{name}-{cycles}', text, hkl, cycles, 6
    for angle in ('orthogonal', 'beta', 'triclinic'):
        for cycles in (0, 100):
            text, hkl = combo.case(diagnostic.ANGLES[angle], cycles)
            yield f'mixed-{angle}-{cycles}', text, hkl, cycles, 17
    for cycles in (0, 100):
        text, hkl = combo.case(diagnostic.ANGLES['triclinic'], cycles,
                               drop={'DFIX', 'DANG', 'SADI', 'FLAT', 'CHIV', 'SIMU', 'XNPD'})
        yield f'twelve-isor-only-{cycles}', text, hkl, cycles, 6
    # Inventory of all deposited inputs found no original ISOR in a triclinic
    # COD structure. Add ISOR to independent, centrosymmetric triclinic data.
    for number in ('2023294', '2023249'):
        path, = Path('tests/data/cod').rglob(number+'.cif')
        dep = cifref.read_deposit(path)
        parsed = insfile.read(dep.res_text)
        assert parsed.cell[3:] != (90., 90., 90.)
        for cycles in (0, 100):
            text = shelxl.edited(dep.res_text, drop={'ACTA'}, ls_cycles=cycles,
                                 add=['MORE 3', 'ISOR .01 .01'])
            text = shelxl.with_disp(text, dep.reference.dispersion)
            # Equal s and st isolate the tensor test from undocumented default
            # radii; no existing restraint or constraint is removed.
            yield f'cod-{number}-{cycles}', text, dep.hkl_text, cycles, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, default=diagnostic.OUT/'verified')
    ap.add_argument('--cases', nargs='*')
    ap.add_argument('--reuse', action='store_true')
    args = ap.parse_args()
    results, failed = [], False
    for name, text, hkl, cycles, count in inputs():
        if args.cases and name not in args.cases:
            continue
        result = final.run_case(args.output, name, text, hkl, reuse=args.reuse,
                                statistics_only=cycles < 2)
        result['compared'] = sum(row.get('ok') is True and not row.get('summary')
                                 for row in result['rows'])
        result['diagnostic_only'] = cycles == 1
        if name == 'bind-1':
            listing = (args.output/'shelxl'/name/'t.lst').read_text(encoding='latin-1')
            result['diagnostic'] = diagnostic.diagnostic(text, hkl, listing)
        result['passed'] = (result['n_restraints'] == result['shelxl']['n_restraints'] > 0
                            and (count is None or result['n_restraints'] == count)
                            and (cycles == 1 or not result['failures'])
                            and (cycles < 2 or (result['converged'] and result['compared'] > 0)))
        results.append(result)
        (args.output/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(json.dumps({k: result[k] for k in ('name', 'passed', 'n_restraints',
                         'converged', 'last_shift', 'shelxl_last_shift', 'compared')}), flush=True)
        failed |= not result['passed']
    if not results:
        raise RuntimeError('No acceptance cases selected')
    raise SystemExit(1 if failed else 0)


if __name__ == '__main__':
    main()
