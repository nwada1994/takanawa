"""Compare first-cycle restraint rows and summary against saved SHELXL output."""
from pathlib import Path
import json
import re
from restraint_table_parity_runner import run
root = Path.cwd()
out = root/'out/special-restraints/tables'
out.mkdir(parents=True, exist_ok=True)
cases = {
    'isor': root/'out/special-restraints/observe/isor',
    'simu': root/'out/special-restraints/observe/simu',
    'rigu': root/'out/special-restraints/observe/rigu',
    'flat': root/'out/special-restraints/observe/flat',
    'delu': root/'out/special-restraints/delu-comparison/shelxl/axis',
    'same': root/'out/special-restraints/same/reference',
    'chiv': root/'out/special-restraints/chiv-neighbour/shelxl/special',
}
result = {}
for name, src in cases.items():
    dest = out/name
    dest.mkdir(parents=True, exist_ok=True)
    for ext in ('ins', 'hkl'):
        (dest/('t.'+ext)).write_bytes((src/('t.'+ext)).read_bytes())
    run(root/'src', dest, fixed_time=True)
    def extract(path):
        text = path.read_text(encoding='latin-1')
        before = text.split('Disagreeable restraints before cycle', 1)[1]
        before, summary = before.split('Summary of restraints applied in cycle', 1)
        rows = [line.strip() for line in before.splitlines() if re.search(
            r'\b(?:ISOR|SIMU|RIGU|FLAT|DELU|SAME/SADI|CHIV)\b', line)]
        lines = [line.strip() for line in summary.splitlines()
                 if re.match(r'\s*(?:Number|rms sigma|rms deviation)\b', line)][:3]
        return rows, lines, [line.strip() for line in text.splitlines()
                             if 'takanawa restraint table' in line]
    expected, actual = extract(src/'t.lst'), extract(dest/'t.lst')
    result[name] = {'rows_equal': expected[0] == actual[0], 'summary_equal': expected[1] == actual[1],
                    'shelxl_rows': expected[0], 'takanawa_rows': actual[0],
                    'warnings': actual[2]}
    (out/'summary.json').write_text(json.dumps(result, indent=2)+'\n')
    print(name, 'rows', result[name]['rows_equal'], 'summary', result[name]['summary_equal'],
          'warnings', len(actual[2]), flush=True)
