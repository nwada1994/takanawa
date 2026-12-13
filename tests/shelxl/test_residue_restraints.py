"""Two components of a guest, in two residues and two PARTs (or one residue, or none), refined with shelxl and with takanawa.

The guest is toluene with its ring hydrogen atoms as AFIX 43 groups (tests/shelxl/residue_synth.py): PART 1 with sof 21 and
PART 2 with sof -21, anisotropic, in P-1.  Every instruction that the owner's crystalline-sponge refinements use is written
with a residue number, a class, `*`, or atom names, and the converged results are compared (spec §2).

Slow (a few minutes) and only where shelxl is installed:  env/bin/python -m pytest -m slow tests/shelxl/test_residue_restraints.py
"""
import sys
from pathlib import Path

import pytest
from takanawa.dev import compare, shelxl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / 'scripts/dev'))
import probe_restraints_survey as survey
from residue_synth import disordered_guests

pytestmark = [pytest.mark.shelxl, pytest.mark.slow,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

ALL = ['SADI_TOL 0.02 C1 C2 C2 C3', 'DFIX_TOL 1.4 0.02 C1 C2', 'DANG_TOL 2.4 0.04 C1 C3', 'FLAT_TOL C1 > C6',
       'SIMU_TOL', 'RIGU_TOL', 'DELU_TOL', 'ISOR_TOL']
# with the names of both PARTs in one residue a range is not accepted (shelxl lists the atoms of such a range in an order of its own)
NAMES = [x.replace('C1 > C6', 'C1 C2 C3 C4 C5 C6') for x in ALL]
CASES = {
    # (layout, restraints written before the atoms, lines written inside the second component)
    'two_residues_same_class': ('two_residues', ['SAME_TOL .02 C1 > C7'], ()),
    'two_residues_same_star': ('two_residues', ['SAME_* .02 C1 > C7'], ()),
    'two_residues_same_number': ('two_residues', [], ['SAME_1 .02 C1 > C7']),
    'two_residues_star': ('two_residues', ['SADI_* 0.02 C1 C2 C2 C3 C3 C4', 'DFIX_* 1.4 0.02 C1 C2 C2 C3', 'FLAT_* C1 > C6'], ()),
    'two_residues_all': ('two_residues', ['SAME_TOL .02 C1 > C7', *ALL, 'EADP C7_1 C7_2'], ()),
    'negative_parts_all': ('numbered_negative', ['SAME_TOL .02 C1 > C7', *ALL, 'EADP C7_1 C7_2'], ()),
    # CONN, BIND and FREE that leave the bonds of the parents of the riding hydrogen atoms alone (shelxl places the hydrogen atoms
    # with the table that they edit; takanawa with its own, so the others are refused)
    'controls_with_riding_hydrogen': ('two_residues', ['BIND C7_1 C7_2', 'FREE C7_1 C1_1', 'BIND C7_2 C1_1', 'CONN 1 C7_2',
                                                       'SIMU_TOL', 'RIGU_TOL', 'DELU_TOL', 'ISOR_TOL'], ()),
    'one_residue_all': ('one_residue', NAMES + ['EADP C7_1^a C7_1^b'], ['SAME_1 .02 C1^a > C7^a']),
    'two_parts_without_residues_all': ('no_residues', [x.replace('_TOL', '') for x in NAMES] + ['EADP C7^a C7^b'],
                                       ['SAME .02 C1^a > C7^a']),
}


def noise(row):
    """wR2 and the like at the last printed digit: the rounding boundary of one unit is a known difference (spec §2)."""
    return (row.item in ('wR2', 'GooF', 'Restrained GooF', 'R1(Fo>4sig)', 'R1(all)')
            and abs(row.shelxl - row.takanawa) <= 1.0001 * 10 ** -(4 if row.item.startswith(('R1', 'wR2')) else 3))


@pytest.mark.parametrize('name', sorted(CASES))
def test_guest_agrees_with_shelxl(name, tmp_path):
    layout, restraints, inside = CASES[name]
    truth = disordered_guests(layout, shake=0.0, latt=1).text()
    hkl = survey.probe.hkl_text(truth, d_min=0.85, seed=11)
    text = disordered_guests(layout, shake=0.04, cycles=40, latt=1, inside=inside).text(restraints)
    c = compare.compare(text, hkl, tmp_path, name='t', mem='2g')
    failures = [r for r in c.failures if not noise(r)]
    assert not failures, compare.format_comparison(c)
