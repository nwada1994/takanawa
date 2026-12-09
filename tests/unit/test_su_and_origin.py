"""su scale for unmerged Friedel opposites and origin-fixing restraints
(docs/findings/cod-comparison.md), on COD structures kept in git."""

import math
from pathlib import Path

import pytest

from takanawa import job
from takanawa.dev import cifref

COD = Path(__file__).parents[1] / "data" / "cod"


def refined(cod_id, tmp_path):
    d = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    (tmp_path / "x.ins").write_text(d.res_text, encoding="latin-1")
    (tmp_path / "x.hkl").write_text(d.hkl_text, encoding="latin-1")
    return job.refine_files(tmp_path / "x.ins", n_cycles=0)


@pytest.mark.parametrize("cod_id, n_origin", [
    ("2244206", 0),     # P2(1)2(1)2(1)
    ("2244034", 3),     # P1
    ("2243787", 2),     # Cc
    ("2243994", 1),     # Pna2(1)
    ("1573263", 0),     # P2(1)/c
])
def test_origin_fixing_counts_as_restraints(cod_id, n_origin, tmp_path):
    r = refined(cod_id, tmp_path).refinement
    assert r.n_origin_fixing == n_origin
    assert r.n_restraints == 0
    r.cycle()
    assert r.n_restraints == n_origin


def test_restrained_goof_with_origin_fixing_only(tmp_path):
    result = refined("2244034", tmp_path)
    s = result.final
    expected = s.goof * math.sqrt((s.n_all - s.n_parameters)
                                  / (s.n_all - s.n_parameters))
    assert result.refinement.restrained_goof(s) == pytest.approx(expected)


def test_su_scale_counts_friedel_pairs_once(tmp_path):
    # shelxl's .lst: 3786 data, 2182 after merging Friedel opposites, 221 parameters
    r = refined("2244206", tmp_path).refinement
    assert r.su_scale() == pytest.approx(math.sqrt((3786 - 220) / (2182 - 221)))


def test_su_scale_when_centrosymmetric(tmp_path):
    # only smtbx's parameter count without the scale factor: 4816 data, 94 parameters
    r = refined("1573263", tmp_path).refinement
    assert r.su_scale() == pytest.approx(math.sqrt((4816 - 93) / (4816 - 94)))
