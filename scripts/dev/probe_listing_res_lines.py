"""Count the lines that differ between SHELXL's .res and takanawa's .res of the 40 saved inputs (step L-6d,
docs/findings/listing-geometry.md): the HTAB lines that takanawa appends are compared by this count before and after.

usage: probe_listing_res_lines.py LABEL [LABEL ...]     e.g. l6d/before l6d/after (out/<LABEL>/<case>/takanawa/t.res,
                                                        made by probe_listing_format.py)
The .res of SHELXL is read from out/l6survey/<case>/shelxl/ or out/listing-survey/<case>/shelxl/ of the main checkout.
Prints, per label, the number of differing lines (the lines that only one of the two has, by difflib) and the cases
whose number changed between the first label and the last.
"""
from pathlib import Path
import difflib
import sys

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')


def shelxl_res(case):
    for base in (MAIN / 'out/l6survey', MAIN / 'out/listing-survey'):
        p = base / case / 'shelxl' / 't.res'
        if p.exists():
            return p
    return None


def differing_lines(label):
    cases = {}
    for d in sorted((ROOT / 'out' / label).iterdir()):
        t, s = d / 'takanawa' / 't.res', shelxl_res(d.name)
        if not t.exists() or s is None:
            continue
        a = s.read_text(encoding='latin-1').split('\n')
        b = t.read_text(encoding='latin-1').split('\n')
        cases[d.name] = sum(1 for line in difflib.unified_diff(a, b, lineterm='', n=0)
                            if line[:1] in '+-' and not line.startswith(('---', '+++')))
    return cases


if __name__ == '__main__':
    results = {label: differing_lines(label) for label in sys.argv[1:]}
    for label, cases in results.items():
        print(label, sum(cases.values()), 'differing lines in', len(cases), 'cases')
    first, last = sys.argv[1], sys.argv[-1]
    for case in sorted(results[first]):
        if results[first][case] != results[last].get(case):
            print(' ', case, results[first][case], '->', results[last].get(case))
