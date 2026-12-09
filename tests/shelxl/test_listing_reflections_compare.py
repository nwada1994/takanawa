"""The sections of name.lst about the reflections against shelxl's (step L-6b,
docs/findings/listing-reflections.md): `Why rejected` and the counts of the rejected reflections,
`Reflections read` with the range and Max. 2-theta, the absence violations, the inconsistent
equivalents, `Unique reflections`, R(int), the memory line and `Reflection statistics`, line for line with
the blank lines (listing_reflections_check.differences).  Runs shelxl only where it is installed.
"""

from pathlib import Path
import re
import sys

import pytest
from cctbx import miller
from cctbx.array_family import flex

from takanawa.dev import cifref, listing_reflections_check as check, shelxl
from takanawa.shelx import build, insfile

import probe

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import probe_twin_general_refine

COD = Path(__file__).parents[1] / "data" / "cod"

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

DROP = {"ACTA", "BOND", "CONF", "HTAB", "MORE", "LIST", "FMAP", "PLAN", "MERG", "EXTI", "MPLA", "RTAB", "EQIV"}


def assert_agrees(tmp_path, ins, hkl, name, flags=("-t1",)):
    out = check.run_both(ins, hkl, tmp_path, name, mem="2g", flags=flags)
    shelxl_listing, takanawa_listing = out["shelxl"][1], out["takanawa"][1]
    assert check.block(shelxl_listing), "no reflection sections in shelxl's listing"
    diff = check.differences(shelxl_listing, takanawa_listing)
    assert diff == [], "\n".join(diff)
    return out


def listing_of(out, program):
    return out[program][1]


def test_probe_input_has_the_reflection_sections_of_shelxl(tmp_path):
    base = probe.ins_text(ls_cycles=0)
    out = assert_agrees(tmp_path, base, probe.hkl_text(base), "probe_reflections")
    assert "Reflections read, of which" in listing_of(out, "shelxl")


@pytest.fixture(scope="module")
def deposit_1573263():
    return cifref.read_deposit(COD / "1573263.cif")


@pytest.mark.parametrize("more", [-2, -1, 0, 1, 2, 3, 4])
def test_synthetic_input_with_every_reason_for_every_more(tmp_path, deposit_1573263, more):
    # reflections in a random order, SHEL and OMIT's limit together, 133 absent measurements above 3 sigma,
    # twelve classes of two or three equivalents with an esd of the mean of 4.6 ... 5.4 sigma
    d = deposit_1573263
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=0, add=["MORE %d" % more, "SHEL 8 0.8", "OMIT -2 40"])
    out = assert_agrees(tmp_path, ins, check.synthetic_hkl(d.hkl_text), "synthetic_more%s" % str(more).replace("-", "m"))
    text = listing_of(out, "shelxl")
    assert "Reflections outside SHEL resolution limits rejected" in text
    assert "Reflections outside OMIT resolution limit rejected" in text
    assert ("Why rejected" in text) == (more != 0)
    assert ("resolution outside SHEL limits" in text) == (more >= 3)
    assert ("Inconsistent equivalents (first 50 only)" in text) == (more >= 3)
    # the standard output: the number of bad equivalents
    assert "Bad equivalents:    6" in out["shelxl"][0] and "Bad equivalents:    6" in out["takanawa"][0]


def test_exactly_the_data_with_equivalents_at_five_sigma_boundary_are_split_as_shelxl_splits_them(tmp_path,
                                                                                                    deposit_1573263):
    # the synthetic input's six flagged groups have 5.1, 5.2 and 5.4 sigma; 4.6, 4.8 and 4.9 are not
    d = deposit_1573263
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=0, add=["MORE 3", "SHEL 8 0.8", "OMIT -2 40"])
    out = check.run_both(ins, check.synthetic_hkl(d.hkl_text), tmp_path, "boundary")
    assert "6  Inconsistent equivalents" in out["shelxl"][1]
    assert "6  Inconsistent equivalents" in out["takanawa"][1]


def friedel_half(hkl_text, ins_text):
    """The reflections of the file, one of each pair of Friedel opposites of a non-centrosymmetric group."""
    cs = build.crystal_symmetry(insfile.read(ins_text))
    lines = [line for line in hkl_text.splitlines() if line.strip()]
    rows = []
    for line in lines:
        h = (int(line[0:4]), int(line[4:8]), int(line[8:12]))
        if h == (0, 0, 0):
            break
        rows.append((h, line))
    indices = flex.miller_index([r[0] for r in rows])
    mates = flex.miller_index([tuple(-v for v in r[0]) for r in rows])
    here = miller.set(cs, indices, anomalous_flag=True).map_to_asu().indices()
    there = miller.set(cs, mates, anomalous_flag=True).map_to_asu().indices()
    return "\n".join(line for (h, line), a, b in zip(rows, here, there) if tuple(a) <= tuple(b)) + "\n" + \
        "   0   0   0    0.00    0.00\n"


@pytest.mark.parametrize("basf", [True, False])
def test_inversion_twin_statistics(tmp_path, basf):
    # an inversion twin: with BASF the statistics are of component 1, without it all the components are
    # combined and every Laue class counts as found with its Friedel opposite (half of the data are left out
    # so that the two differ)
    d = cifref.read_deposit(COD / "2244206.cif")
    add = ["TWIN"] + (["BASF 0.2"] if basf else [])
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=1, add=add)      # TWIN needs L.S. 1 or more
    out = assert_agrees(tmp_path, ins, friedel_half(d.hkl_text, ins), "twin_%s" % ("basf" if basf else "plain"))
    heading = "twin component 1 only (TWST 1 set)" if basf else "all twin components combined (TWST 0 set)"
    assert heading in listing_of(out, "shelxl")
    assert heading in listing_of(out, "takanawa")


def test_non_centrosymmetric_data_have_the_friedel_rows(tmp_path):
    d = cifref.read_deposit(COD / "2244206.cif")
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=0)
    out = assert_agrees(tmp_path, ins, d.hkl_text, "noncentro_rows")
    assert "Unique Friedel pairs found" in listing_of(out, "shelxl")


def test_a_twin_law_other_than_the_inversion_keeps_the_absent_reflections_in_the_merging(tmp_path):
    # TWIN 0 1 0 1 0 0 0 0 -1 (a = b, P2(1)2(1)2(1)), the law takanawa verifies: shelxl does not reject the
    # absent reflections (nothing counted, no violations), R(int) and the inconsistent equivalents have them, and
    # the unique reflections do not.  Strong and weak measurements of the axial absences are added.
    ins, hkl = probe_twin_general_refine.make_input("plain")
    ins = ins.replace("L.S. 40", "L.S. 1\nMORE 3")
    extra = []
    for h, k, l in [(1, 0, 0), (3, 0, 0), (0, 1, 0), (0, 3, 0), (0, 0, 1), (0, 0, 3)]:
        extra.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, 60.0, 1.0))
        extra.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, 1.5, 1.0))
    hkl = "\n".join(extra) + "\n" + hkl
    out = assert_agrees(tmp_path, ins, hkl, "twin_composite")
    assert "Systematic absence violations (I>3sig(I)) before merging" in listing_of(out, "shelxl")
    assert "0  Systematic absence violations" in listing_of(out, "shelxl")
    assert "Bad equivalents:    6" in out["shelxl"][0] and "Bad equivalents:    6" in out["takanawa"][0]


R_SIGMA = re.compile(r"R\(sigma\) =\s*(-?[\d.]+)")


@pytest.mark.parametrize("name,omit,fraction,shift", [
    ("omit_minus_4", ["OMIT -4"], 0.4, 1.5),        # half the measurements negative, many classes below -2 sigma
    ("negative_sum", [], 0.9, 3.0),                  # the clipped intensities sum below zero
])
def test_r_sigma_of_weak_data_with_many_negative_intensities_is_shelxls(tmp_path, deposit_1573263, name, omit,
                                                                         fraction, shift):
    # step L-6s: R(sigma) = sum sigma / sum I of the merged reflections, with I as OMIT s leaves it (below
    # s sigma / 2 it stands at that value).  The data are 0.05 times the saved input's, shifted below zero and
    # noised so that the sum of the sigmas is of the order of the sum of the intensities and the internal
    # sigma of the classes is the larger one; the unclipped ratio is 0.98 and -0.31 where shelxl has
    # 0.8939 and -1.5376 (the printed lines are compared as they are, a negative R(sigma) with no space
    # after the `=`)
    d = deposit_1573263
    hkl = check.shifted_hkl(d.hkl_text, scale=0.05, shift=shift, fraction=fraction, noise=2)
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=0, add=["MORE 1"] + omit)
    out = assert_agrees(tmp_path, ins, hkl, "r_sigma_%s" % name)
    shelxl_value = R_SIGMA.findall(listing_of(out, "shelxl"))
    assert len(shelxl_value) == 1 and R_SIGMA.findall(listing_of(out, "takanawa")) == shelxl_value
    assert float(shelxl_value[0]) < 0 or "OMIT -4" in omit
    shelxl_data = [line for line in out["shelxl"][0].splitlines() if line.startswith(" Data:")]
    assert shelxl_data and shelxl_data == [line for line in out["takanawa"][0].splitlines()
                                           if line.startswith(" Data:")]
