"""Score the BOND tables and the connectivity tables of takanawa against SHELXL's for the inputs of the
tuning comparisons in out/bond-listing (the SHELXL .lst files stay as they are).  Without --existing,
takanawa runs again on every input; with it, the takanawa .lst files that are there are scored.  A
table in one program only is a failure, no table in either passes.  The held-out directories and the
pytest directories are skipped.

usage: probe_bond_listing_rescore.py [--existing] [ROOT ...]   (default out/bond-listing)
"""
import io
import json
import re
import sys
from pathlib import Path

from takanawa import job

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bond_listing_score as scoring  # noqa: E402

SKIP = ('holdout', 'holdout-final', 'pytest', 'full-tmp', 'main-tree', 'retest')


def connectivity(text):
    if ' Covalent radii and connectivity table' not in text:
        return None
    head = text.split(' Covalent radii and connectivity table', 1)[1]
    table, _, rest = head.partition('\n\n\n')
    rows = [line.split() for line in table.splitlines() if re.match(r' \S+ - ', line)]
    legend = [line.split() for line in re.findall(r'^ \$\d+ .*$', rest.lstrip('\n').split('\n\n')[0], flags=re.M)] \
        if rest.lstrip('\n').startswith(' Operators') else []
    return rows, legend


def main(roots, existing=False):
    totals = dict(inputs=0, with_bond=0, pass_bond=0, missing_table=0, without_bond=0,
                  pass_without_bond=0, extra_table=0, same_rows=0, same_used_legend=0)
    for root in roots:
        for shelxl_lst in sorted(Path(root).rglob('shelxl/t.lst')):
            directory = shelxl_lst.parent.parent
            if any(part in SKIP for part in directory.parts) or not (directory / 'takanawa/t.ins').exists():
                continue
            if not existing:
                try:
                    job.run(directory / 'takanawa' / 't', threads=1, stream=io.StringIO())
                except Exception as error:      # noqa: BLE001
                    print(directory, 'ERROR', error)
                    continue
            theirs = shelxl_lst.read_text(encoding='latin-1')
            ours = (directory / 'takanawa/t.lst').read_text(encoding='latin-1')
            totals['inputs'] += 1
            a, b = scoring.extract(theirs), scoring.extract(ours)
            result = scoring.score(a, b)
            if a is not None:
                totals['with_bond'] += 1
                totals['pass_bond'] += bool(result['passes'])
                totals['missing_table'] += b is None
            else:
                totals['without_bond'] += 1
                totals['pass_without_bond'] += bool(result['passes'])
                totals['extra_table'] += b is not None
            c, d = connectivity(theirs), connectivity(ours)
            row = dict(directory=str(directory), bond=a is not None, takanawa_bond=b is not None)
            row.update({k: v for k, v in result.items() if k in (
                'rows_shelxl', 'rows_takanawa', 'value_outside', 'su_outside', 'su_presence_mismatch',
                'row_name_mismatch', 'table_missing', 'passes')})
            if c and d:
                totals['same_rows'] += c[0] == d[0]
                used = {m for r in c[0] for t in r for m in re.findall(r'_\$(\d+)', t)}
                totals['same_used_legend'] += [x for x in c[1] if x[0][1:] in used] == [x for x in d[1] if x[0][1:] in used]
                row['same_rows'] = c[0] == d[0]
            print(json.dumps(row), flush=True)
    print(json.dumps(totals))


args = sys.argv[1:]
main([arg for arg in args if arg != '--existing'] or ['out/bond-listing'], existing='--existing' in args)
