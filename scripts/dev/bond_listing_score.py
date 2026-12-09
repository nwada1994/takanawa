"""Score the BOND tables of a takanawa .lst against SHELXL's by the criteria of spec section 2.

For every printed field (a distance, or an angle) of the two programs:
 * the value must agree within 0.05 of the SHELXL su plus one unit of the last printed digit; a field
   without an su (riding atoms) must agree within that one unit;
 * an su must be present in both or in neither;
 * the su must agree within 1 % plus one unit of the last printed digit.  An su whose 1 % is smaller
   than that unit cannot be judged to 1 % by the printed digits: it still fails when the two differ by
   more than the rounding, but it is counted apart ("su_judgeable" counts the ones that can be judged).
The part of the .lst that is read ends at the end of the BOND section.

usage: bond_listing_score.py DIR [DIR ...]   (each DIR holds shelxl/t.lst and takanawa/t.lst)
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

NUMBER = r'[-+]?\d+\.\d+'
FIELD = re.compile(r'\s+(' + NUMBER + r')(?:\s+\((' + NUMBER + r')\))?')
HEADER = re.compile(r'^\s+(\S+)\s+-\s+Distance\s+Angles')
ROW = re.compile(r'^ (\S+)\s+(' + NUMBER + r'.*)$')


def section(text):
    """The text of the BOND section (None when there is none): from the heading to the first line
    that is not part of it (a second blank line, a warning, the next section)."""
    if ' Bond lengths and angles\n' not in text:
        return None
    body = text.split(' Bond lengths and angles\n', 1)[1]
    # a block ends with one blank line; the section ends with a second one or a line of another kind
    body = re.split(r'\n\n(?=[^ \n]| ?\*\*| R1 =| Selected| Specified| Hydrogen| FMAP)|\n\n\n|'
                    r'\n(?: R1 =| \*\*|\s*Selected torsion angles|\s*Specified hydrogen bonds|'
                    r'\s*Hydrogen bonds with|\s*FMAP and GRID)', body, maxsplit=1)[0]
    return body


def extract(text):
    body = section(text)
    if body is None:
        return None
    entries, centre = [], None
    for line in body.splitlines():
        m = HEADER.match(line)
        if m:
            centre = m[1]
            continue
        m = ROW.match(line)
        if centre and m and not line.startswith('  '):
            fields = [(float(a), float(b) if b else None) for a, b in FIELD.findall(' ' + m[2])]
            if fields:
                entries.append(((centre, m[1]), fields))
    return entries


def score(a, b):
    """The counts of the comparison of the entries of SHELXL (a) and takanawa (b).  A table in one of
    the two only fails; with no table in either there is nothing to compare, and that passes."""
    if a is None or b is None:
        passes = a is None and b is None
        return {'table_missing': not passes, 'shelxl_has_table': a is not None,
                'takanawa_has_table': b is not None, 'passes': passes,
                'outside': [] if passes else [('table', a is not None, b is not None)]}
    result = dict(rows_shelxl=len(a), rows_takanawa=len(b), row_name_mismatch=0, shape_mismatch=0,
                  values=0, value_outside=0, values_without_su=0, su_pairs=0, su_judgeable=0,
                  su_outside=0, su_presence_mismatch=0)
    differences, outside = [], []
    for (ak, av), (bk, bv) in zip(a, b):
        if ak != bk:
            result['row_name_mismatch'] += 1
            continue
        if len(av) != len(bv):
            result['shape_mismatch'] += 1
            continue
        for i, ((v, s), (w, t)) in enumerate(zip(av, bv)):
            quantum = .0001 if i == 0 else .01
            result['values'] += 1
            limit = (.05 * s if s is not None else 0) + quantum
            if s is None:
                result['values_without_su'] += 1
            if abs(v - w) > limit + 1e-9:
                result['value_outside'] += 1
                outside.append(('value', ak, i, v, w))
            if (s is None) != (t is None):
                result['su_presence_mismatch'] += 1
                outside.append(('su presence', ak, i, s, t))
            if s is not None and t is not None:
                result['su_pairs'] += 1
                if .01 * s > quantum:
                    result['su_judgeable'] += 1
                    differences.append((t - s) / s)
                if abs(s - t) > .01 * s + quantum + 1e-9:
                    result['su_outside'] += 1
                    outside.append(('su', ak, i, s, t))
    if differences:
        result['su_mean_relative_difference'] = round(sum(differences) / len(differences), 5)
        result['su_takanawa_smaller'] = sum(d < 0 for d in differences)
        result['su_takanawa_larger'] = sum(d > 0 for d in differences)
    result['outside'] = outside
    result['passes'] = (result['row_name_mismatch'] == 0 and result['shape_mismatch'] == 0
                        and result['rows_shelxl'] == result['rows_takanawa']
                        and result['value_outside'] == 0 and result['su_outside'] == 0
                        and result['su_presence_mismatch'] == 0)
    return result


def score_directory(directory):
    directory = Path(directory)
    texts = [(directory / program / 't.lst').read_text(encoding='latin-1') for program in ('shelxl', 'takanawa')]
    return score(*(extract(text) for text in texts))


def su_bias(directories, minimum=(.003, .15)):
    """The mean relative difference (takanawa - shelxl) / shelxl of the su over the fields whose su is
    at least `minimum` (distance, angle), so that the rounding of the printed digits averages out."""
    differences = []
    for directory in directories:
        a, b = (extract((Path(directory) / program / 't.lst').read_text(encoding='latin-1'))
                for program in ('shelxl', 'takanawa'))
        if a is None or b is None or len(a) != len(b):
            continue
        for (ak, av), (bk, bv) in zip(a, b):
            if ak != bk or len(av) != len(bv):
                continue
            for i, ((v, s), (w, t)) in enumerate(zip(av, bv)):
                if s is not None and t is not None and s >= minimum[i > 0]:
                    differences.append((t - s) / s)
    if not differences:
        return None
    return dict(n=len(differences), mean=sum(differences) / len(differences),
                smaller=sum(d < 0 for d in differences), larger=sum(d > 0 for d in differences),
                equal=sum(d == 0 for d in differences))


if __name__ == '__main__':
    for name in sys.argv[1:]:
        print(name, json.dumps(score_directory(name)), flush=True)
