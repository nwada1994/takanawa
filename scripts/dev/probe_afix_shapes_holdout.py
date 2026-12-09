"""Compare independent L.S. 0 AFIX shape inputs with SHELXL."""
import math
from pathlib import Path

from cctbx import uctbx
from smtbx.refinement.constraints.rigid import idealised_fragment

from takanawa.dev import cifref, compare, shelxl
from takanawa.shelx import insfile, policy

ROOT = Path('out/afix-shapes/holdout')
SHAPES = {5: 'Cp', 6: 'Ph', 10: 'Cp*', 11: 'Naphthalene'}


def main():
    fragment = idealised_fragment()
    for path in sorted(ROOT.iterdir()):
        if not path.is_dir():
            continue
        m, n, _ = map(int, path.name.split('_'))
        source = insfile.read((path / 'job.ins').read_text())
        group = source.afix_groups[0]
        cell = uctbx.unit_cell(source.cell)
        lengths = (group.d, group.d * 1.063) if m == 10 else (group.d,)
        ideal = fragment.generate_fragment(SHAPES[m], lengths)
        coords = [cell.orthogonalize(tuple(c.written for c in source.atoms[i].site))
                  for i in group.atoms]
        fit = fragment.fit(ideal, coords)
        p = shelxl.run(path, 'job', flags=('-t1',), mem='2g', timeout=120)
        result = path / 'job.res'
        if not result.exists() or not result.stat().st_size:
            print(path.name, 'NO RES', p.returncode, p.stdout[-300:], flush=True)
            continue
        reference = insfile.read(result.read_text())
        diffs = [math.dist(cell.orthogonalize(tuple(c.written for c in a.site)), target)
                 for a, target in zip(reference.atoms, fit)]
        afix = [line for line in result.read_text().splitlines() if line.startswith('AFIX')]
        print(path.name, 'max_A', '%.8f' % max(diffs), 'afix', afix, flush=True)
    control = ROOT.parent / 'rigid-control'
    if (control / 'job.ins').exists():
        result = compare.compare((control / 'job.ins').read_text(),
                                 (control / 'job.hkl').read_text(),
                                 control / 'comparison', mem='2g')
        print(compare.format_comparison(result), flush=True)
    source_path = Path('tests/data/cod/stage3/2023025.cif')
    if source_path.exists():
        deposit = cifref.read_deposit(source_path)
        text = shelxl.edited(deposit.res_text, drop=('ACTA', 'DELU'), ls_cycles=60)
        text = shelxl.with_disp(text, deposit.reference.dispersion)
        check = policy.check

        def exploratory_check(ins):
            verdict = check(ins)
            verdict.errors[:] = [e for e in verdict.errors
                                 if not e.startswith('takanawa does not fit this AFIX 66 group')]
            return verdict

        # Probe the otherwise refused combination without enabling it in the product.
        policy.check = exploratory_check
        try:
            result = compare.compare(text, deposit.hkl_text,
                                     ROOT.parent / 'cod-2023025-comparison', mem='2g')
            print(compare.format_comparison(result), flush=True)
        finally:
            policy.check = check


if __name__ == '__main__':
    main()
