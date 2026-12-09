"""The comparison of CH3 and OH groups after refinement modulo symmetry (tests/shelxl/test_hfix_cod.py):
a group on a mirror plane has two minima of its torsion angle, mirror images of each other."""

from cctbx import sgtbx, uctbx
import pytest

import test_hfix_cod as t

CELL = uctbx.unit_cell((10.0, 8.0, 12.0, 90, 105.0, 90))
PM = sgtbx.space_group_info("P 1 m 1").group()          # the mirror x, -y, z
P1 = sgtbx.space_group_info("P 1").group()
H = {"H2A": [0.20, -0.10, 0.30], "H2B": [0.18, 0.05, 0.38], "H2C": [0.30, 0.04, 0.28]}


def group(sites, parent=(0.25, 0.0, 0.30), mn=137):
    return (mn, list(parent), {k: list(v) for k, v in sites.items()})


def mirrored(sites, order="CBA"):
    """The mirror images, named in another order."""
    images = [[x, -y, z] for x, y, z in sites.values()]
    return dict(zip(["H2" + c for c in order], images))


def test_a_mirror_image_with_other_names_is_the_same_group():
    assert t.same_up_to_symmetry(group(H), group(mirrored(H)), PM, CELL)


def test_a_group_turned_a_little_is_not_the_same():
    turned = {k: [x + 0.01, y, z] for k, (x, y, z) in H.items()}        # 0.1 A
    assert not t.same_up_to_symmetry(group(H), group(turned), PM, CELL)
    assert not t.same_up_to_symmetry(group(H), group(mirrored(turned)), PM, CELL)


def test_a_parent_off_the_mirror_does_not_allow_the_mirror_image():
    # the operator has to keep the parent where it is
    off = (0.25, 0.1, 0.30)
    assert not t.same_up_to_symmetry(group(H, off), group(mirrored(H), off), PM, CELL)


def test_without_symmetry_renaming_is_not_accepted():
    renamed = dict(zip(["H2B", "H2C", "H2A"], H.values()))
    assert not t.same_up_to_symmetry(group(H), group(renamed), P1, CELL)
    assert not t.same_up_to_symmetry(group(H), group(renamed), PM, CELL)
    assert not t.same_up_to_symmetry(group(H), group(mirrored(H)), P1, CELL)


@pytest.mark.parametrize("mn", [147, 93, 23])
def test_the_mirror_exception_requires_a_methyl_group(mn):
    assert not t.same_up_to_symmetry(group(H, mn=mn), group(mirrored(H), mn=mn), PM, CELL)


def test_the_mirror_exception_requires_three_hydrogens_with_the_same_names():
    missing = dict(list(mirrored(H).items())[:2])
    renamed = {"H9" + name[-1]: site for name, site in mirrored(H).items()}
    assert not t.same_up_to_symmetry(group(H), group(missing), PM, CELL)
    assert not t.same_up_to_symmetry(group(H), group(renamed), PM, CELL)


def test_inversion_and_rotation_are_not_the_mirror_exception():
    parent = (0.0, 0.0, 0.0)
    for symbol, op in (("P -1", "-x,-y,-z"), ("P 1 2 1", "-x,y,-z")):
        transformed = {n: sgtbx.rt_mx(op) * tuple(site) for n, site in H.items()}
        assert not t.same_up_to_symmetry(group(H, parent), group(transformed, parent),
                                         sgtbx.space_group_info(symbol).group(), CELL)


def test_the_groups_of_a_res_with_their_parent():
    res = """\
TITL x
CELL 0.71073 10 8 12 90 105 90
SFAC C H
UNIT 2 6
C1 1 0.25 0.00 0.30 10.5 0.03
AFIX 137
H2A 2 0.20 -0.10 0.30 10.5 -1.5
H2B 2 0.18 0.05 0.38 10.5 -1.5
AFIX 0
C2 1 0.50 0.00 0.30 10.5 0.03
AFIX 43
H3 2 0.55 0.10 0.30 10.5 -1.2
AFIX 0
HKLF 4
END
"""
    groups = t.torsion_groups(res)
    assert len(groups) == 1
    mn, parent, sites = groups[0]
    assert mn == 137 and parent == [0.25, 0.0, 0.30] and list(sites) == ["H2A", "H2B"]
