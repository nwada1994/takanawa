"""Compare tuning partial-coordinate cases against SHELXL."""
from contextlib import contextmanager
from pathlib import Path
import sys
from takanawa.dev import compare
from takanawa.shelx.insfile import FIXED_COORDINATE_TOLERANCE
sys.path.insert(0, 'scripts/dev')
import probe_restraints_survey as survey


@contextmanager
def check_fixed_columns():
    original = compare._parameters

    def checked(result, lst, ins_s, ins_t, tk):
        original(result, lst, ins_s, ins_t, tk)
        su = compare.takanawa_su(tk.refinement)
        scatterers = tk.refinement.stored_structure().scatterers()
        for i, (source, written) in enumerate(zip(ins_s.atoms, ins_t.atoms)):
            for j, (axis, code, output) in enumerate(zip('xyz', source.site, written.site)):
                if code.kind not in ('fixed', 'zero'):
                    continue
                expected = code.value(ins_s.fvar)
                actual = scatterers[i].site[j]
                result.rows.append(compare.Row('%s %s fixed value' % (source.label, axis),
                    expected, actual, '%.1e (print + fixed)' % FIXED_COORDINATE_TOLERANCE,
                    abs(expected - actual) <= FIXED_COORDINATE_TOLERANCE + 1e-12))
                result.rows.append(compare.Row('%s %s fixed code' % (source.label, axis),
                    code.written, output.written, '%.1e' % FIXED_COORDINATE_TOLERANCE,
                    abs(code.written - output.written) <= FIXED_COORDINATE_TOLERANCE + 1e-12))
                if lst.parameters:
                    actual_su = su.get(i, {}).get(axis, 0)
                    shelxl_su = lst.atoms[i].su[j]
                    result.rows.append(compare.Row('%s %s fixed su' % (source.label, axis),
                        shelxl_su, actual_su, 'zero', shelxl_su in (None, 0) and
                        (actual_su is None or abs(actual_su) < 1e-12)))

    compare._parameters = checked
    try:
        yield
    finally:
        compare._parameters = original

def run(case, root):
    ls0 = case.endswith('_ls0')
    case = case.removesuffix('_ls0')
    axes = {'x': (0,), 'y': (1,), 'z': (2,), 'xy': (0, 1),
            'xz': (0, 2), 'yz': (1, 2)}[case]
    base = survey.micro()
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    lines = base.replace('L.S. 1', 'L.S. 40\nDAMP 0.7 15').splitlines()
    if ls0:
        lines = [line.replace('L.S. 40', 'L.S. 0') for line in lines]
    i = next(i for i, line in enumerate(lines) if line.startswith('C1 1 '))
    parts = lines[i].split()
    for axis in axes:
        parts[2 + axis] = str(float(parts[2 + axis]) + 10)
    lines[i] = ' '.join(parts)
    with check_fixed_columns():
        return compare.compare('\n'.join(lines) + '\n', hkl,
                               root / (case + ('_ls0' if ls0 else '')), mem='2g')

if __name__ == '__main__':
    result = run(sys.argv[1], Path('out/partly-fixed/compare'))
    print(compare.format_comparison(result, all_rows=False), flush=True)
