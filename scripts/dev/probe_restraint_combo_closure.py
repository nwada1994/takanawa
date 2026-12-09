"""Repeat step 19-3 and report exact tables and rounding-boundary omissions."""
import io
import json
import re
from pathlib import Path

import probe_dfix_final as final
import probe_restraint_combo_extra as extra
import probe_restraint_combo_synthetic as synthetic
from takanawa import job, listing
from takanawa.dev import shelxl

ROOT = Path('out/restraint-combinations')
OUT = ROOT / 'closure'
BLOCK = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)


def near_boundary(value):
    return abs((abs(value) * 10000) % 1 - .5) <= .2 + 1e-9


def table_compare(left, right, rows, ins, warnings=''):
    if left is None or right is None:
        status = ('not-applicable' if left is None and right is None else
                  'omitted' if right is None and 'restraint tables omitted' in warnings else 'different')
        return {'status': status, 'rows_compared': 0, 'rows_omitted': 0}
    norm = lambda text: re.sub(r'(before cycle|in cycle)\s+\d+', r'\1 N', text)
    left_lines, right_lines = norm(left).splitlines(), norm(right).splitlines()
    candidates = []
    for row in rows:
        if row.kind in ('DFIX', 'DANG'):
            line = next((x for x in listing.restraint_table([row], ins, 1, 3)
                         if '    ' + row.kind + ' ' in x), None)
            if line:
                candidates.append((line, row))

    def is_row(line):
        return bool(re.match(r'^.{40}    (?:BUMP|DFIX|DANG|SAME/SADI|CHIV|FLAT|DELU|RIGU|SIMU|ISOR|SUMP)\b', line))

    compared = omitted = 0
    different = len(left_lines) != len(right_lines)
    for lhs, rhs in zip(left_lines, right_lines):
        if lhs == rhs:
            compared += int(is_row(rhs))
            # Consume the corresponding row even when it matches exactly.
            match = next((i for i, (line, _) in enumerate(candidates) if line == rhs), None)
            if match is not None:
                candidates.pop(match)
            continue
        match = next((i for i, (line, _) in enumerate(candidates) if line == rhs), None)
        allowed = False
        if match is not None and lhs[10:20] == rhs[10:20] and lhs[30:] == rhs[30:]:
            row = candidates[match][1]
            try:
                values = [(float(lhs[start:start+10]), float(rhs[start:start+10]), actual)
                          for start, actual in ((0, row.value), (20, row.value - row.target))]
                allowed = all(a == b or (near_boundary(actual)
                              and abs(a-b) <= .00010001
                              and abs(a-actual) <= .00007001
                              and abs(b-actual) <= .00007001)
                              for a, b, actual in values)
            except ValueError:
                pass
        if allowed:
            candidates.pop(match)
            omitted += 1
        else:
            different = True
            compared += int(is_row(rhs))
    status = 'different' if different else 'omitted-boundary' if omitted else 'equal'
    return {'status': status, 'rows_compared': compared, 'rows_omitted': omitted}


def cases():
    for angles, name in [('90 90 90', 'orthogonal'), ('90 110 90', 'monoclinic'), ('75 105 80', 'triclinic')]:
        for cycles in (0, 100):
            yield name, cycles, *synthetic.case(angles, cycles)
    for name in ('disorder', 'residue_eqiv', 'strong_defs', 'multi_simu'):
        for cycles in (0, 100):
            yield name, cycles, *extra.case(name, cycles)
    for name in ('1569231', '1569852', '2022795'):
        source = ROOT / 'shelxl' / (name + '-100')
        text = (source / 't.ins').read_text(encoding='latin-1')
        hkl = (source / 't.hkl').read_text(encoding='latin-1')
        for cycles in (0, 100):
            yield name, cycles, shelxl.edited(text, ls_cycles=cycles), hkl


def main():
    reports = []
    for name, cycles, text, hkl in cases():
        key = f'{name}-{cycles}'
        result = final.run_case(OUT, key, text, hkl, reuse=True, statistics_only=cycles == 0)
        dest = OUT / 'takanawa' / key
        # job.run supplies the actual listing and refinement separately captures exact display rows.
        stream = io.StringIO()
        job.run(str(dest / 't'), threads=1, stream=stream)
        tk = job.refine_files(dest / 't.ins', strict=True)
        left = (OUT / 'shelxl' / key / 't.lst').read_text(encoding='latin-1')
        right = (dest / 't.lst').read_text(encoding='latin-1')
        def select(content):
            parts = content.split('Final Structure Factor', 1)
            first = BLOCK.findall(parts[0])
            last = BLOCK.findall(parts[1]) if len(parts) > 1 else []
            cycle_one = next((block for block in first
                              if re.search(r'in cycle\s+1\b', block)), None)
            return (cycle_one, last[0] if last else None)
        a, b = select(left), select(right)
        first_rows = tk.cycles[0].display_rows if tk.cycles else tk.refinement.display_rows()
        tables = [table_compare(a[0], b[0], first_rows, tk.refinement.model.ins, stream.getvalue()),
                  table_compare(a[1], b[1], tk.refinement.display_rows(), tk.refinement.model.ins, stream.getvalue())]
        report = {'name': key, 'shelxl_n': result['shelxl']['n_restraints'], 'takanawa_n': result['n_restraints'],
                  'failures': len(result['failures']), 'converged': result['converged'] if cycles else None,
                  'shelxl_shift': result['shelxl_last_shift'], 'takanawa_shift': result['last_shift'], 'tables': tables}
        reports.append(report)
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / 'report.json').write_text(json.dumps(reports, indent=2) + '\n')
        print(json.dumps(report), flush=True)
    if any(r['failures'] or r['shelxl_n'] != r['takanawa_n'] or r['converged'] is False
           or any(t['status'] == 'different' for t in r['tables']) for r in reports):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
