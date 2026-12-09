"""Compare first-cycle tables for saved special-position refinement inputs."""
from pathlib import Path
import json
import re
from restraint_table_parity_runner import run

root = Path.cwd()
base = root / 'out/special-restraints'
out = base / 'all-tables'
cases = [('compare', n) for n in ('isor', 'simu', 'simu_all', 'rigu', 'rigu_all', 'flat')]
cases += [('symmetries', n) for n in ('inversion', 'mirror', 'fourfold')]
cases += [('delu-comparison', n) for n in ('axis', 'inversion')]
cases += [('same-compare', n) for n in ('reference', 'target')]
cases += [('part', n) for n in ('isor', 'simu')]
cases += [('mixed', 'special'), ('chiv-neighbour', 'special')]
cases += [('product-heldout', n) for n in ('cod-1569852', 'cod-2022833',
    'cod-pairs-1569852-delu', 'cod-pairs-1569852-rigu', 'cod-pairs-1569852-simu',
    'cod-flat-2022795')]

def extract(path):
    text = path.read_text(encoding='latin-1')
    first = text.split('Disagreeable restraints before cycle', 1)[1]
    table, summary = first.split('Summary of restraints applied in cycle', 1)
    rows = [line.strip() for line in table.splitlines() if re.search(
        r'\b(?:ISOR|SIMU|RIGU|FLAT|DELU|SAME/SADI|CHIV)\b', line)]
    lines = [line.strip() for line in summary.splitlines()
             if re.match(r'\s*(?:Number|rms sigma|rms deviation)\b', line)][:3]
    warnings = [line.strip() for line in text.splitlines() if 'takanawa restraint table' in line]
    return rows, lines, warnings

result = {}
for group, name in cases:
    src = base / group / 'shelxl' / name
    dest = out / (group + '-' + name)
    dest.mkdir(parents=True, exist_ok=True)
    text = (src / 't.ins').read_text(encoding='latin-1')
    text, count = re.subn(r'(?im)^(L\.S\.|CGLS)\s+\d+', r'\g<1> 1', text)
    if count != 1:
        raise ValueError(f'{src}: expected one cycle instruction, found {count}')
    (dest / 't.ins').write_text(text, encoding='latin-1')
    (dest / 't.hkl').write_bytes((src / 't.hkl').read_bytes())
    try:
        run(root / 'src', dest, fixed_time=True)
        expected, actual = extract(src / 't.lst'), extract(dest / 't.lst')
        result[dest.name] = {'rows_equal': expected[0] == actual[0],
                             'summary_equal': expected[1] == actual[1],
                             'shelxl_rows': expected[0], 'takanawa_rows': actual[0],
                             'shelxl_summary': expected[1], 'takanawa_summary': actual[1],
                             'warnings': actual[2]}
    except Exception as exc:
        result[dest.name] = {'exception': repr(exc)}
    (out / 'summary.json').write_text(json.dumps(result, indent=2) + '\n')
    print(dest.name, result[dest.name].get('rows_equal'),
          result[dest.name].get('summary_equal'), result[dest.name].get('exception', ''), flush=True)
