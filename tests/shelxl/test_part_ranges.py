"""Ranges `A > B` over atoms of different PARTs, compared with shelxl at the initial structure (L.S. 0) and after refinement.

shelxl takes every atom (not H) from the first start to the last end in the file, whatever its PART, for ISOR, SIMU, DELU, RIGU and
EADP.  FLAT puts them in one plane when no name is in two PARTs, and makes a plane for each PART when a name is in two of them.
A start or an end that is in two PARTs makes shelxl order the atoms of a FLAT in a way of its own, so takanawa stops there
(docs/findings/owner-reports.md).  The structures are the synthetic chains of residue_synth.disordered_chain.
"""
import io
import re
import sys
from pathlib import Path

import pytest
from takanawa import job
from takanawa.dev import compare, shelxl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / 'scripts/dev'))
import probe_restraints_survey as survey
from residue_synth import disordered_chain

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

SIGMA = {'ISOR': '0.0002', 'SIMU': '0.0002', 'DELU': '0.001', 'RIGU': '0.004', 'FLAT': '0.0001'}
NUMBER = re.compile(r'^-?\d+\.\d+$')
BLOCK = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                   r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)

RANGES = {
    'distinct': ['A1 > B2', 'B3 > D2', 'B1 > C2', 'C1 > D2', 'A2 > D2', 'B2 > C3', 'A1 > D3', 'B1 > B4', 'C1 > C4', 'B4 > C1'],
    'interleaved': ['B1 > B4', 'C1 > C4', 'B2 > C3', 'B1 > D1', 'A1 > B4', 'A1 > D3'],
    'repeated': ['B1 > B4', 'A1 > B2', 'B2 > D2', 'A1 > D3', 'A2 > D2', 'A1 > B2^a', 'A1 > B2^b', 'B2^a > D2', 'B2^b > D2', 'B1^a > B4^a', 'B1^a > B4^b',
                 'B3^a > B3^b', 'A3 > B1^a', 'A3 > B1^b'],
}
LISTS = {'distinct': ['B1 B2 B3 B4 C1 C2', 'A1 A2 B1 B2 C1 C2'],
         'repeated': ['A1 B1 B2 B3 B4', 'A1 A2 A3 B1 B2', 'B1 B2 B3 B4', 'B1^a B2^a B3^b B4^b A1']}
# the two ends of a range in two PARTs: shelxl lists the atoms of a FLAT in an order of its own
STOPPED = {'repeated': ['B1 > B4', 'A1 > B2', 'B2 > D2']}


def rows(text):
    """The rows of the last restraint table and the lines of the Summary, with the numbers apart (takanawa's own warnings dropped)."""
    table, summary, in_summary = {}, [], False
    for block in BLOCK.findall(text)[:1]:
        for line in block.splitlines():
            words = line.split()
            if not words or words[0] in ('Disagreeable', 'Observed') or '** Warning: takanawa' in line:
                continue
            in_summary = in_summary or words[0] == 'Summary'
            if in_summary:
                summary.append(words)
            else:
                label = ' '.join(w for w in words if not NUMBER.match(w))
                table.setdefault(label, []).append(sorted(float(w) for w in words if NUMBER.match(w)))
    return table, summary


def same_rows(expected, actual, tolerance=1.6e-4):
    """The same rows to the last printed digit (the order of the rows of several pairs is a known difference: restraint-table.md)."""
    (table_a, summary_a), (table_b, summary_b) = rows(expected), rows(actual)
    if len(summary_a) != len(summary_b) or table_a.keys() != table_b.keys():
        return False
    for x, y in zip(summary_a, summary_b):
        if len(x) != len(y) or any((abs(float(p) - float(q)) > 2.1e-4) if NUMBER.match(p) else p != q for p, q in zip(x, y)):
            return False
    return all(len(table_a[k]) == len(table_b[k]) and all(
        len(p) == len(q) and all(abs(u - v) <= tolerance for u, v in zip(p, q))
        for p, q in zip(sorted(table_a[k]), sorted(table_b[k]))) for k in table_a)


def run_both(tmp_path, name, layout, restraint):
    truth = disordered_chain(layout, shake=0.0).text()
    hkl = survey.probe.hkl_text(truth, d_min=0.9, seed=5)
    text = disordered_chain(layout, shake=0.02).text([restraint], more=3)
    result = survey.run_one(tmp_path / 'shelxl', name, text, hkl)
    dest = tmp_path / 'takanawa' / name
    dest.mkdir(parents=True)
    (dest / 't.ins').write_text(text, encoding='latin-1')
    (dest / 't.hkl').write_text(hkl, encoding='latin-1')
    assert job.run(str(dest / 't'), threads=1, stream=io.StringIO()) == 0
    return (tmp_path / 'shelxl' / name / 't.lst').read_text(encoding='latin-1'), (dest / 't.lst').read_text(encoding='latin-1'), result


def cases():
    for layout, ranges in RANGES.items():
        for position, names in enumerate(ranges):
            # every command for the first four ranges of a structure, the three that differ most for the others
            for kind in (SIGMA if position < 4 else ('FLAT', 'ISOR', 'SIMU')):
                yield pytest.param(layout, kind, names, id='%s-%s-%s' % (layout, kind, names.replace(' ', '').replace('>', 'to')))
    for layout, lists in LISTS.items():
        for names in lists:
            yield pytest.param(layout, 'FLAT', names, id='%s-FLAT-%s' % (layout, names.replace(' ', '_')))


@pytest.mark.parametrize('layout,kind,names', [c for c in cases()
                                              if not (c.values[1] == 'FLAT' and c.values[2] in STOPPED.get(c.values[0], []))])
def test_selection_agrees_with_shelxl(layout, kind, names, tmp_path):
    """The atoms and the number of restraints, from the table of the first cycle and the Summary."""
    restraint = '%s %s %s' % (kind, SIGMA[kind], names)
    expected, actual, result = run_both(tmp_path, 'case', layout, restraint)
    count = re.search(r'Restrained GooF =\s+\S+ for\s+(\d+) restraints', actual)
    assert int(count[1]) == result['n_restraints']
    assert same_rows(expected, actual), restraint


@pytest.mark.parametrize('layout,names', [(layout, names) for layout, lists in STOPPED.items() for names in lists])
def test_flat_range_with_an_end_in_two_parts_stops_by_name(layout, names, tmp_path):
    truth = disordered_chain(layout, shake=0.0).text()
    hkl = survey.probe.hkl_text(truth, d_min=0.9, seed=5)
    dest = tmp_path / 'takanawa'
    dest.mkdir()
    (dest / 't.ins').write_text(disordered_chain(layout, shake=0.02).text(['FLAT 0.0001 ' + names], more=3), encoding='latin-1')
    (dest / 't.hkl').write_text(hkl, encoding='latin-1')
    job.run(str(dest / 't'), threads=1, stream=io.StringIO())
    lst = (dest / 't.lst').read_text(encoding='latin-1')
    assert 'FLAT range with an end that is in several PARTs' in lst
    assert 'C1^a > C6^a' in lst


@pytest.mark.slow
@pytest.mark.parametrize('layout,names', [('distinct', 'A2 > B2'), ('distinct', 'B2 > C3'), ('interleaved', 'B1 > B4'),
                                          ('repeated', 'B1 > B4'), ('repeated', 'A1 > B2'), ('repeated', 'B1^a > B4^b')])
def test_eadp_over_parts_agrees_after_refinement(layout, names, tmp_path):
    """EADP of a range across PARTs links every atom between the ends; the refinement agrees with shelxl (spec §2)."""
    truth = disordered_chain(layout, shake=0.0).text()
    hkl = survey.probe.hkl_text(truth, d_min=0.85, seed=11)
    text = disordered_chain(layout, shake=0.03, cycles=8).text(['EADP ' + names])
    c = compare.compare(text, hkl, tmp_path, name='t', mem='2g')
    failures = [r for r in c.failures if not (r.item in ('wR2', 'GooF', 'Restrained GooF', 'R1(Fo>4sig)', 'R1(all)') and abs(
        r.shelxl - r.takanawa) <= 1.0001 * 10 ** -(4 if r.item.startswith(('R1', 'wR2')) else 3))]
    assert not failures, compare.format_comparison(c)
