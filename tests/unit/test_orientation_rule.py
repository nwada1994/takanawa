"""The substituent Z of X that orients a CH3, =CH2 or OH (docs/findings/cif-inputs.md, 2.1.4; takanawa.shelx.orientation).  The rule was read
from the output of SHELXL 2025/1 on made-up atoms; tests/shelxl/test_cif_inputs.py compares it with SHELXL, nothing here needs SHELXL."""
import math

import numpy as np
import pytest

from takanawa.shelx import build, hydrogens, insfile, orientation, policy
from takanawa.shelx.orientation import PLACED, PLANE, orient

PARENT = (0.0, 0.0, 0.0)
X = (1.5, 0.0, 0.0)          # P at the origin, X 1.5 A along the first axis


def candidate(z, distance, element):
    return (distance, tuple(float(v) for v in z), element == "C")


def substituent(distance, cosine, element="C", azimuth=0.0):
    """(distance from X, position, is a carbon) of a substituent of X nearly in line with P and X, beyond X: the cosine of its angle X-P-Z at
    P (the angle at P is small and grows with the angle at X: found by bisection)."""
    lo, hi = 0.0, 0.5
    for _ in range(80):
        t = 0.5 * (lo + hi)
        z = np.array(X) + distance * np.array([math.cos(t), math.sin(t), 0.0])
        lo, hi = (t, hi) if z[0] / np.linalg.norm(z) > cosine else (lo, t)
    t, a = 0.5 * (lo + hi), math.radians(azimuth)
    return candidate(np.array(X) + distance * np.array([math.cos(t), math.sin(t) * math.cos(a), math.sin(t) * math.sin(a)]), distance, element)


def cis(distance, element="C", azimuth=0.0, angle=110.0):
    """A substituent of X at the angle P-X-Z `angle` (degrees): far from in line."""
    t, a = math.radians(180.0 - angle), math.radians(azimuth)
    return candidate(np.array(X) + distance * np.array([math.cos(t), math.sin(t) * math.cos(a), math.sin(t) * math.sin(a)]), distance, element)


def cosine_of(candidate):
    z = np.array(candidate[1])
    return float(z[0] / np.linalg.norm(z))


def test_the_helper_puts_a_substituent_at_the_cosine():
    for c in (0.99, 0.9951, 0.99905):
        assert cosine_of(substituent(1.4, c)) == pytest.approx(c, abs=1e-9)


# ------------------------------------------------------------------ the plane of a =CH2 and a CH3 with coordinates

@pytest.mark.parametrize("cosine,in_line", [(0.9989, False), (0.9991, True)])
def test_a_substituent_is_in_line_with_a_plane_above_the_cosine_0_999(cosine, in_line):
    chosen = orient(PLANE, PARENT, X, [substituent(1.4, cosine)])
    assert chosen.stop is in_line and bool(chosen.order) is not in_line


def test_the_plane_is_that_of_the_nearest_substituent_that_is_not_in_line_whatever_its_element():
    in_line, near, far = substituent(1.30, 0.9999, "N"), cis(1.40, "O"), cis(1.50, "C")
    assert orient(PLANE, PARENT, X, [in_line, far, near]).order == [2, 0, 1]
    assert orient(PLANE, PARENT, X, [far, in_line, near]).order == [2, 1, 0]
    assert not orient(PLANE, PARENT, X, [far, in_line, near]).stop


def test_a_plane_stops_where_every_substituent_is_in_line():
    chosen = orient(PLANE, PARENT, X, [substituent(1.3, 0.9995, "N"), substituent(1.5, 0.9999, "C")])
    assert chosen.stop and chosen.order == []


# ------------------------------------------------------------------ a CH3 or an OH that takanawa places

@pytest.mark.parametrize("first,second,expected", [("O", "C", 0), ("N", "S", 0), ("C", "N", 0), ("S", "C", 0)])
def test_the_nearest_substituent_is_the_reference_whatever_its_element(first, second, expected):
    chosen = orient(PLACED, PARENT, X, [cis(1.21, first), cis(1.50, second, 180.0)])
    assert chosen.order[0] == expected and not chosen.stop


@pytest.mark.parametrize("cosine,stops", [(0.9949, False), (0.9951, True)])
def test_a_lone_substituent_in_line_stops_above_the_cosine_0_995(cosine, stops):
    assert orient(PLACED, PARENT, X, [substituent(1.14, cosine, "N")]).stop is stops


def test_a_carbon_of_the_two_nearest_decides_the_stop():
    # N in line, C second and out of line: no stop (the carbon is the one SHELXL tests); C in line stops with the carbon first in the message
    n_in_line, c_out = substituent(1.30, 0.997, "N"), cis(1.50, "C", 40.0)
    chosen = orient(PLACED, PARENT, X, [n_in_line, c_out])
    assert not chosen.stop and chosen.order == [0, 1]
    c_in_line = substituent(1.50, 0.997, "C", 40.0)
    o_out = cis(1.30, "O")
    chosen = orient(PLACED, PARENT, X, [o_out, c_in_line])
    assert chosen.stop and chosen.listed == [1, 0]
    assert orient(PLACED, PARENT, X, [substituent(1.30, 0.997, "N"), cis(1.50, "O", 40.0)]).stop


def test_a_nearest_that_is_not_a_carbon_and_lies_beyond_0_999_gives_way_to_a_carbon_of_the_two_nearest():
    for cosine, first in ((0.9989, 0), (0.9991, 1)):
        chosen = orient(PLACED, PARENT, X, [substituent(1.30, cosine, "N"), cis(1.50, "C", 40.0)])
        assert chosen.order[0] == first and not chosen.stop


def test_only_the_two_nearest_are_looked_at():
    # N in line, O, then the carbon: the carbon is the third and does not count (SHELXL stops)
    chosen = orient(PLACED, PARENT, X, [substituent(1.30, 0.9999, "N"), cis(1.45, "O", 40.0), cis(1.50, "C", 160.0)])
    assert chosen.stop and chosen.listed == [0, 1, 2]
    # the third in line does not matter either
    assert not orient(PLACED, PARENT, X, [cis(1.30, "N"), cis(1.45, "O", 40.0), substituent(1.50, 0.9999, "C")]).stop


def test_the_message_names_the_atom_that_decided_first_and_then_the_others_nearest_first():
    cands = [cis(1.30, "N"), substituent(1.45, 0.9999, "C", 40.0), cis(1.50, "C", 160.0)]
    assert orient(PLACED, PARENT, X, cands).listed == [1, 0, 2]


def test_distances_within_a_millionth_of_an_angstrom_are_equal_and_keep_their_order():
    a, b = cis(1.5, "N"), cis(1.5 + 4e-7, "C", 180.0)
    assert orient(PLACED, PARENT, X, [a, b]).order[0] == 0
    assert orient(PLACED, PARENT, X, [b, a]).order[0] == 0
    c = cis(1.5 + 3e-6, "C", 180.0)
    assert orient(PLACED, PARENT, X, [c, a]).order[0] == 1


def test_no_substituent_has_no_reference_and_no_stop():
    for rule in (PLACED, PLANE):
        chosen = orient(rule, PARENT, X, [])
        assert chosen.order == [] and not chosen.stop


@pytest.mark.parametrize("m,no_coordinates,rule", [(3, True, PLACED), (3, False, PLANE), (9, True, PLANE), (9, False, PLANE), (8, True, PLACED),
                                                  (13, True, PLACED), (14, False, PLACED)])
def test_the_rule_of_a_group(m, no_coordinates, rule):
    assert orientation.rule_for(m, no_coordinates) == rule
