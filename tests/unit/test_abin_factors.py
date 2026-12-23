"""ABIN alone (step T-3, issue takanawa_private#14, D-130, docs/findings/hklf5-abin-twst.md): the reading of name.fab, the A + iB of a class at any
index of it, the policy, the derivative rows with A + iB added to F, the stop of the first structure-factor calculation, and a
refinement that finds the parameters back.  No shelxl; what shelxl does is in tests/shelxl/test_abin.py."""

import io
import random
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx import crystal, miller, sgtbx, xray
from cctbx.array_family import flex
from smtbx.refinement.constraints import reparametrisation
from smtbx.structure_factors import direct
from smtbx.utils import connectivity_table

from takanawa import abin, job, normal_eqns, reflections
from takanawa.shelx import build, insfile, policy

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                    # noqa: E402

CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)


# ---- the reading of name.fab -----------------------------------------------------------------------------------------------

def rows(text):
    indices, values = abin.read(text)
    return [(tuple(int(v) for v in h), complex(z)) for h, z in zip(indices, values)]


def test_the_layouts_that_shelxl_reads_are_read_alike():
    want = [((1, -2, 3), 12.34 - 5.6j), ((-10, 0, 4), -0.5 + 0.0j)]
    texts = ["    1   -2    3     12.34     -5.60\n  -10    0    4     -0.50      0.00\n",       # 3I5, 2F10.2
             "   1  -2   3   12.34   -5.60\n -10   0   4   -0.50    0.00\n",                # 3I4, 2F8.2
             "1 -2 3 12.34 -5.6\n-10 0 4 -0.5 0\n",                                         # blanks
             "1\t-2\t3\t12.34\t-5.6\n-10\t0\t4\t-0.5\t0\n",
             "1,-2,3,12.34,-5.6\n-10,0,4,-0.5,0\n",
             "1 -2 3 1.234E+01 -5.6E+00\n-10 0 4 -5D-01 0.0D0\n",
             "1.0 -2.0 3.0 12.34 -5.6\n-10 0 4 -0.5 0\n",
             "1 -2 3 12.34 -5.6\r\n-10 0 4 -0.5 0\r\n",
             "\n\n   1 -2 3 12.34 -5.6\n\n\n-10 0 4 -0.5 0\n\n",
             "1 -2 3 12.34 -5.6\n-10 0 4 -0.5 0\n0 0 0 0.00 0.00\n",
             "1 -2 3 12.34 -5.6\n-10 0 4 -0.5 0",
             "1 -2 3 12.34 -5.6 extra words 7\n-10 0 4 -0.5 0 6.0\n"]
    for text in texts:
        got = rows(text)
        assert [h for h, _ in got] == [h for h, _ in want], text
        assert [z for _, z in got] == pytest.approx([z for _, z in want]), text


def test_the_reading_ends_at_the_line_of_zero_indices_and_at_the_end_of_the_file():
    body = "1 2 3 1 1\n"
    assert rows(body + "0 0 0 0.00 0.00\n4 5 6 1 1\n") == [((1, 2, 3), 1 + 1j)]
    assert rows(body + "0 0 0 5.00 5.00\n4 5 6 1 1\n") == [((1, 2, 3), 1 + 1j)]       # whatever its A and B
    assert rows(body + "0 0 0\n") == rows(body + "0 0 0 0.0 0.0") == [((1, 2, 3), 1 + 1j)]
    assert rows(body + "4 5 6 1\n") == [((1, 2, 3), 1 + 1j)]                           # a last line that is cut: the end
    assert rows("") == rows("0 0 0 0 0\n") == rows("\n  \n") == []
    # the report that PLATON's SQUEEZE writes after the terminator is not read
    assert rows(body + "0 0 0 0 0\n# SQUEEZE RESULTS (Version = 100117)\n1 = 2\n") == [((1, 2, 3), 1 + 1j)]


def test_a_line_with_fewer_numbers_takes_the_rest_from_the_next_lines_as_shelxl_does():
    # shelxl's list-directed reading: five numbers for each line, the numbers after the one it takes from the next line are dropped
    got = rows("1 2 3 1.0\n7 8 9 2 2\n4 5 6 3 3\n")
    assert got == [((1, 2, 3), 1.0 + 7j), ((4, 5, 6), 3 + 3j)]
    # numbers beyond the fifth of a line are left out
    assert rows("1 2 3 1 1 9 9 9\n4 5 6 2 2\n") == [((1, 2, 3), 1 + 1j), ((4, 5, 6), 2 + 2j)]


@pytest.mark.parametrize("text", ["1 2 abc 1 1\n", "1 2 3 1 x\n", "1.5 2 3 1 1\n", "1 2 3 nan 1\n", "1 2 3 -1234.56-5678.12 7\n"])
def test_what_is_no_number_or_no_index_is_refused_in_takanawas_words(text):
    with pytest.raises(abin.FabError, match="name.fab line"):
        abin.read(text)


# ---- A + iB of a class ------------------------------------------------------------------------------------------------------

def structure(symbol, seed=3, n=5, volume=1500):
    sgi = sgtbx.space_group_info(symbol)
    symmetry = crystal.symmetry(unit_cell=sgi.any_compatible_unit_cell(volume=volume), space_group_info=sgi)
    rng = random.Random(seed)
    xs = xray.structure(crystal_symmetry=symmetry)
    for i in range(n):
        xs.add_scatterer(xray.scatterer("C%d" % i, site=tuple(rng.random() for _ in range(3)), u=0.03, scattering_type="C"))
    return xs


def f_at(xs, indices):
    ms = miller.set(xs.crystal_symmetry(), flex.miller_index([tuple(h) for h in indices]), anomalous_flag=True)
    return np.array(ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().data())


def classes_of(xs, d_min=1.6):
    """One index of each class of the data (the asymmetric unit) and all the indices of that class, the opposite ones too."""
    symmetry = xs.crystal_symmetry()
    group = symmetry.space_group()
    asu = miller.build_set(symmetry, anomalous_flag=False, d_min=d_min)
    asu = asu.select(~asu.sys_absent_flags().data())
    out = []
    for h in asu.indices():
        members = {tuple(int(v) for v in e.h()) for e in miller.sym_equiv_indices(group, tuple(h)).indices()}
        members |= {tuple(-v for v in m) for m in members}
        out.append((tuple(h), sorted(members)))
    return out


GROUPS = ["P -1", "P 21/c", "C 2/c", "R -3 :H", "I 41/a :2", "F d d d :2", "P b c a", "P 42/n :2", "I 4/m", "I a -3 d"]


@pytest.mark.parametrize("symbol", GROUPS)
def test_a_line_at_any_index_of_a_class_gives_the_true_factor_at_every_index_of_it(symbol):
    """The lines are the true F of an atom set that has the symmetry of the group, written at a random index of each class
    (the opposite one too); A + iB at every index of every class is the true F there (the phase of the translation of a screw axis
    or a glide moves it, the inversion and the Friedel law are the same for a real F)."""
    xs = structure(symbol)
    symmetry = xs.crystal_symmetry()
    rng = random.Random(1)
    classes = classes_of(xs)
    chosen = [rng.choice(members) for _, members in classes]
    truth = f_at(xs, chosen)
    text = "".join("%d %d %d %.6f %.6f\n" % (*h, z.real, z.imag) for h, z in zip(chosen, truth)) + "0 0 0 0 0\n"
    indices, values = abin.read(text)
    partial = abin.PartialFactors(indices, values, symmetry, symm=symm_of(symmetry))
    assert partial.n_lines == len(classes)
    everything = [m for _, members in classes for m in members]
    got = partial.at(everything)
    expected = f_at(xs, everything)
    assert np.max(np.abs(got - expected)) < 1e-4 * max(1.0, np.max(np.abs(expected)))
    assert partial.missing(np.array([h for h, _ in classes])) == []


def symm_of(symmetry):
    """The SYMM lines of an .ins for the group, in cctbx's order (without the identity): what `job` hands to `PartialFactors`."""
    return [op.as_xyz() for op in list(symmetry.space_group().smx())[1:]]


def anomalous_structure(symbol, seed=3, n=4, volume=1500):
    """`structure` with f'' on every atom: F of the part is not real in a group with a centre."""
    xs = structure(symbol, seed=seed, n=n, volume=volume)
    for scatterer in xs.scatterers():
        scatterer.fp, scatterer.fdp = 0.1, 2.0
        scatterer.flags.set_use_fp_fdp(True)
    return xs


def written_symm(xs, seed):
    """The SYMM lines of the group in another order than cctbx's, in a group with a centre a part of them as the product with the inversion."""
    rng = random.Random(seed)
    lines = [op for op in xs.space_group().smx()][1:]
    rng.shuffle(lines)
    inversion = sgtbx.rt_mx(sgtbx.rot_mx((-1, 0, 0, 0, -1, 0, 0, 0, -1)), sgtbx.tr_vec((0, 0, 0)))
    centric = xs.space_group().is_centric()
    return [(inversion.multiply(op) if centric and rng.random() < 0.5 else op) for op in lines]


def last_operation(lines, g, h):
    """(k, product): the last of the identity and the lines, each with its product with the inversion (the Friedel opposite: in a group with no
    centre too), that takes the index g to h: the index of the line (the identity is 0) and whether it is the product with the inversion.
    Written out in the plainest way."""
    operations = [sgtbx.rt_mx("x,y,z")] + list(lines)
    for k in range(len(operations) - 1, -1, -1):
        rotation = np.array(operations[k].r().num()).reshape(3, 3) // operations[k].r().den()
        image = tuple(int(v) for v in np.array(g) @ rotation)
        if image == tuple(h):
            return k, False
        if tuple(-v for v in image) == tuple(h):
            return k, True
    return None


REFERENCE_GROUPS = GROUPS + ["P 63/m", "P 21", "C 2", "P 21 21 21", "P 4", "P 41 21 2", "R 3 :H", "P 61", "P 21 3"]


@pytest.mark.parametrize("symbol", REFERENCE_GROUPS)
@pytest.mark.parametrize("seed", [1, 2])
def test_a_line_is_carried_to_an_index_of_its_class_by_the_last_operation_of_the_ins_that_takes_it_there(symbol, seed):
    """The part has f'' (F is complex in a group with a centre, and F(-h) is not the conjugate of F(h) in a group with no centre) and its true
    F is written at one index of each class.  shelxl carries the line to another index of the class by the last of the identity and the
    SYMM lines of the .ins, each with its product with the inversion (a Friedel pair in a group with no centre), that takes the one to the
    other: a proper operation gives the true F at the index, the product with the inversion the conjugate of the true F at the opposite
    index (the Friedel law of a density; in a group with a centre it is the conjugate of the true F there too).  A proper operation and
    one with the inversion both reach h from g in a zone whose indices a proper operation carries to their opposites (h0l of P2(1)/c and
    P2(1), hk0 of Pbca and P4, the zones of Pa-3 and P6(3)/m), and then the later in the file decides: the SYMM lines of the .ins in any
    order, in a group with a centre a part of them as the product with the inversion.  HKLF 5 lines (`lines=True`) take the line carried
    to the index they are written at; merged data (HKLF 4) the line carried to the representative index of the class (the index of the
    class and its images by the SYMM lines, and their opposites in a group with a centre), and from there to the index of the data by the
    group (a phase, no conjugate): tests/shelxl/test_abin.py and test_abin_hklf5.py hold shelxl to this."""
    xs = anomalous_structure(symbol, seed=seed)
    symmetry = xs.crystal_symmetry()
    centric = symmetry.space_group().is_centric()
    lines = written_symm(xs, seed)
    rng = random.Random(seed)
    classes = classes_of(xs) if centric else acentric_classes(xs)
    seen, kept = set(), []
    for h, members in classes:                          # (a class and its opposite are one for the lines)
        if tuple(members) not in seen:
            seen.add(tuple(members))
            kept.append((h, members))
    chosen = [rng.choice(members) for _, members in kept]
    truth = f_at(xs, chosen)
    text = "".join("%d %d %d %.9f %.9f\n" % (*h, z.real, z.imag) for h, z in zip(chosen, truth)) + "0 0 0 0 0\n"
    indices, values = abin.read(text)
    partial = abin.PartialFactors(indices, values, symmetry, symm=[op.as_xyz() for op in lines])
    pairs = [(g, h) for g, (_, members) in zip(chosen, kept) for h in members]
    everything = [h for _, h in pairs]
    true_at = f_at(xs, everything)
    true_opposite = f_at(xs, [tuple(-v for v in h) for h in everything])
    got = partial.at(everything, lines=True)
    flagged = 0
    for (g, h), t, t_minus, value in zip(pairs, true_at, true_opposite, got):
        k, product = last_operation(lines, g, h)
        expected = np.conj(t_minus) if product else t
        assert value == pytest.approx(expected, abs=1e-5 * max(1.0, abs(t))), (symbol, g, h, k, product)
        flagged += product and abs(t_minus.imag) > 0.1
    assert flagged                                                  # the conjugate is seen: B is not 0 where it is taken
    # merged data: the reflection is at the representative index r of its class, whose line is carried there and then moved to the index
    # of the data by the group without a conjugate (F(h) and F(r) differ by a phase only), so that |F + A + iB| is the same at every index
    sg = symmetry.space_group()
    reps = {h: reflections.representative(h, sg, centric) for h in everything}
    f_rep = f_at(xs, [reps[h] for h in everything])
    f_rep_minus = f_at(xs, [tuple(-v for v in reps[h]) for h in everything])
    merged = partial.at(everything)
    checked = 0
    for (g, h), fh, fr, fr_minus, value in zip(pairs, true_at, f_rep, f_rep_minus, merged):
        k, product = last_operation(lines, g, reps[h])
        at_r = np.conj(fr_minus) if product else fr
        if abs(fr) < 1.0:
            continue
        checked += 1
        assert value == pytest.approx(at_r * fh / fr, abs=1e-5 * max(1.0, abs(fh))), (symbol, g, h, reps[h])
    assert checked


def test_the_symm_lines_are_needed_for_a_group_with_more_than_the_identity_and_a_list_that_lacks_an_operation_is_refused():
    pbca = crystal.symmetry(unit_cell=(7, 8, 9, 90, 90, 90), space_group_symbol="P b c a")
    with pytest.raises(ValueError, match="SYMM lines"):
        abin.PartialFactors(np.zeros((0, 3)), np.zeros(0), pbca)
    lines = symm_of(pbca)
    assert abin.PartialFactors(np.zeros((0, 3)), np.zeros(0), pbca, symm=lines).centric
    with pytest.raises(abin.FabError, match="SYMM lines"):
        abin.PartialFactors(np.zeros((0, 3)), np.zeros(0), pbca, symm=lines[:2])
    # (the identity alone needs no list; the lines may be the products of the operations with the inversion)
    assert abin.PartialFactors(np.zeros((0, 3)), np.zeros(0), crystal.symmetry(unit_cell=(7, 8, 9, 90, 95, 100), space_group_symbol="P -1")).centric
    flipped = [sgtbx.rt_mx(sgtbx.rot_mx((-1, 0, 0, 0, -1, 0, 0, 0, -1)), sgtbx.tr_vec((0, 0, 0))).multiply(sgtbx.rt_mx(line)).as_xyz() for line in lines]
    assert abin.PartialFactors(np.zeros((0, 3)), np.zeros(0), pbca, symm=flipped).centric


def test_the_symm_lines_of_the_ins_in_the_order_written_reach_the_factors_through_the_job(tmp_path):
    """Pbca with the SYMM lines of the .ins in another order (the last one first) and a line of name.fab for each class of the data at a
    random index of it: `job._partial_factors` hands `ins.symm` to `PartialFactors`, and A + iB of a line of HKLF 5 data at each index of a
    class is what the last operation of the file that reaches it gives (the plain `last_operation` of this file)."""
    s = hs.structure("P b c a", seed=11, d_min=1.8, anomalous=3.0, elements={0: "S", 5: "S"})
    keep = (0, 1, 2, 3, 4)
    ins = hs.subset_ins(s, list(keep), ls=0, hklf="HKLF 5", extra_lines=["ABIN"], fvar="0.99", lists=("LIST 4",))
    rows = ins.splitlines()
    at = [i for i, line in enumerate(rows) if line.startswith("SYMM")]
    block = [rows[i] for i in at][::-1]
    for i, line in zip(at, block):
        rows[i] = line
    ins = "\n".join(rows) + "\n"
    parsed = insfile.read(ins)
    written = [sgtbx.rt_mx("".join(line.split())) for line in parsed.symm]
    assert [op.as_xyz() for op in written] != [op.as_xyz() for op in list(s.xs.space_group().smx())[1:]]
    rng = random.Random(4)
    members = {}
    for h in s.indices:
        if not hs.is_absent(s, h):
            m = tuple(sorted({tuple(int(v) for v in e.h()) for e in miller.sym_equiv_indices(s.xs.space_group(), tuple(h)).indices()}
                             | {tuple(-int(v) for v in e.h()) for e in miller.sym_equiv_indices(s.xs.space_group(), tuple(h)).indices()}))
            members[m] = m
    chosen = [rng.choice(m) for m in members]
    _, omitted = hs.partial_factors(s, list(keep), chosen)
    (tmp_path / "t.fab").write_text(fab_of(chosen, omitted))
    model = build.build(ins)
    partial = job._partial_factors(tmp_path / "t.fab", model)
    pairs = [(g, h) for g, m in zip(chosen, members) for h in m]
    everything = [h for _, h in pairs]
    f_omit_at = hs.partial_factors(s, list(keep), everything)[1]
    got = partial.at(everything, lines=True)
    conjugated = 0
    for (g, h), t, value in zip(pairs, f_omit_at, got):
        k, product = last_operation(written, g, h)
        assert value == pytest.approx(np.conj(t) if product else t, abs=1e-4 * max(1.0, abs(t))), (g, h, k, product)
        conjugated += product
    assert conjugated


ACENTRIC_GROUPS = ["P 1", "P 21", "C 2", "P 21 21 21", "P n a 21", "P 41 21 2", "R 3 :H", "P 61", "P 21 3"]


def acentric_classes(xs, d_min=1.6):
    """One index of each class of the data of a group with no centre (the Friedel opposite is another class, except in a centric
    zone) and the indices of the class, and those of its Friedel opposite too."""
    symmetry = xs.crystal_symmetry()
    group = symmetry.space_group()
    asu = miller.build_set(symmetry, anomalous_flag=True, d_min=d_min)
    asu = asu.select(~asu.sys_absent_flags().data())
    out = []
    for h in asu.indices():
        members = {tuple(int(v) for v in e.h()) for e in miller.sym_equiv_indices(group, tuple(h)).indices()}
        members |= {tuple(-v for v in m) for m in members}
        out.append((tuple(h), sorted(members)))
    return out


@pytest.mark.parametrize("symbol", ACENTRIC_GROUPS)
def test_a_line_at_any_index_of_a_class_or_of_its_friedel_opposite_gives_the_true_factor_in_a_group_with_no_centre(symbol):
    """The lines are the true F of an atom set that has the symmetry of the group (no anomalous scattering, as the density of
    SQUEEZE: F(-h) is the conjugate of F(h)), written at one index of each class of the data, or at the opposite of it; A + iB at
    every index of the class and of its opposite is the true F there (the Friedel law gives the opposite, the phase of the translation
    of a screw axis or a glide the equivalents).  docs/findings/sponge-combinations.md, B."""
    xs = structure(symbol)
    symmetry = xs.crystal_symmetry()
    assert not symmetry.space_group().is_centric()
    rng = random.Random(2)
    classes = acentric_classes(xs)
    chosen = [rng.choice(members) for _, members in classes]
    truth = f_at(xs, chosen)
    text = "".join("%d %d %d %.6f %.6f\n" % (*h, z.real, z.imag) for h, z in zip(chosen, truth)) + "0 0 0 0 0\n"
    indices, values = abin.read(text)
    partial = abin.PartialFactors(indices, values, symmetry, symm=symm_of(symmetry))
    assert not partial.centric
    everything = [m for _, members in classes for m in members]
    expected = f_at(xs, everything)
    assert np.max(np.abs(partial.at(everything) - expected)) < 1e-4 * max(1.0, np.max(np.abs(expected)))
    assert partial.missing(np.array([h for h, _ in classes])) == []


def test_a_line_of_a_friedel_pair_gives_the_conjugate_to_the_other_and_the_later_line_counts_in_a_group_with_no_centre():
    """P2(1)2(1)2(1): the line at h gives A + iB at h as written and at -h the conjugate; a line at -h that comes later counts at -h
    (and so the conjugate of it at h), one that comes earlier does not (shelxl, tests/shelxl/test_sponge_combinations.py and
    scripts/dev/probe_sponge_abin.py, `exp_order`)."""
    symmetry = crystal.symmetry(unit_cell=(7, 8, 9, 90, 90, 90), space_group_symbol="P 21 21 21")
    h, minus = (1, 2, 3), (-1, -2, -3)
    only = abin.PartialFactors(np.array([h]), np.array([3 + 4j]), symmetry, symm=symm_of(symmetry))
    assert only.at(np.array([h]))[0] == pytest.approx(3 + 4j)
    assert only.at(np.array([minus]))[0] == pytest.approx(3 - 4j)
    later = abin.PartialFactors(np.array([h, minus]), np.array([3 + 4j, 1 + 1j]), symmetry, symm=symm_of(symmetry))
    assert later.at(np.array([minus]))[0] == pytest.approx(1 + 1j)
    assert later.at(np.array([h]))[0] == pytest.approx(1 - 1j)
    earlier = abin.PartialFactors(np.array([minus, h]), np.array([1 + 1j, 3 + 4j]), symmetry, symm=symm_of(symmetry))
    assert earlier.at(np.array([h]))[0] == pytest.approx(3 + 4j)
    assert earlier.at(np.array([minus]))[0] == pytest.approx(3 - 4j)


def test_a_class_without_a_line_is_missing_and_the_last_line_of_a_class_counts():
    xs = structure("P 21/c")
    symmetry = xs.crystal_symmetry()
    classes = classes_of(xs)
    heads = [h for h, _ in classes]
    lines = [(h, 1.0 + 0j) for h in heads[:-3]]
    partial = abin.PartialFactors(np.array([h for h, _ in lines]), np.array([z for _, z in lines]), symmetry, symm=symm_of(symmetry))
    assert partial.missing(np.array(heads)) == [len(heads) - 3, len(heads) - 2, len(heads) - 1]
    # the same class twice, once at an equivalent index: the last line counts
    members = classes[5][1]
    lines = [(members[0], 1.0 + 0j), (members[-1], 7.0 + 0j)]
    partial = abin.PartialFactors(np.array([h for h, _ in lines]), np.array([z for _, z in lines]), symmetry, symm=symm_of(symmetry))
    assert partial.at(np.array([classes[5][0]]))[0] == pytest.approx(7.0)


def test_the_conjugate_goes_with_the_opposite_index_of_a_line_at_the_representative_of_its_class():
    """P-1 (no operation but the inversion): the class of h and -h is anchored at the representative index (the largest (l, k, h):
    reflections.representative), a line there gives A + iB as written, and a line at the opposite index its conjugate; the
    structure factor of the centrosymmetric model is the same at h and -h, so the A + iB of the reflection of the data is that
    of the representative, whichever index the data have (SHELXL: COD 2023116 and the synthetic inputs of tests/shelxl)."""
    symmetry = crystal.symmetry(unit_cell=(7, 8, 9, 90, 95, 100), space_group_symbol="P -1")
    h = (1, 2, 3)
    assert reflections.representative(h, symmetry.space_group(), True) == h
    opposite = (-1, -2, -3)
    for written, wanted in ((h, 3 + 4j), (opposite, 3 - 4j)):
        partial = abin.PartialFactors(np.array([written]), np.array([3 + 4j]), symmetry, symm=symm_of(symmetry))
        assert partial.at(np.array([h]))[0] == pytest.approx(wanted)
        assert partial.at(np.array([opposite]))[0] == pytest.approx(wanted)


def test_a_class_whose_proper_operations_carry_h_to_minus_h_takes_the_conjugate_of_a_line_at_its_representative_only():
    """P2(1)/c: h 0 l and -h 0 -l are one class of the proper operations (the 2(1) axis), and the operations that reach the index of
    name.fcf from the line (a proper one and one with the inversion) end at the same index: the line at the representative index r
    (the largest (l, k, h)) has the conjugate there, the line at -r has the line itself (the synthetic P2(1)/c and C2/c with B different
    from 0 of tests/shelxl/test_abin.py, the lines at r, at -r and at a random one of the two); the other classes have the line at
    the index of the line and its conjugate at the opposite index."""
    symmetry = crystal.symmetry(unit_cell=(7.9, 6.4, 10.9, 90, 97.5, 90), space_group_symbol="P 1 21/c 1")
    group = symmetry.space_group()
    zone, general = (3, 0, 4), (3, 1, 4)
    assert reflections.representative(zone, group, True) == zone
    value = 2.0 + 5.0j
    # (the phases of the translation of the 2(1) axis are +-1 for h 0 l: the line or its conjugate, or the negative of it)
    for written, wanted in ((zone, value.conjugate()), ((-3, 0, -4), value)):
        partial = abin.PartialFactors(np.array([written]), np.array([value]), symmetry, symm=symm_of(symmetry))
        for asked in (zone, (-3, 0, -4)):
            got = partial.at(np.array([asked]))[0]
            assert got == pytest.approx(wanted) or got == pytest.approx(-wanted), (written, asked, got)
    partial = abin.PartialFactors(np.array([general]), np.array([value]), symmetry, symm=symm_of(symmetry))
    rep = reflections.representative(general, group, True)
    assert abs(partial.at(np.array([rep]))[0]) == pytest.approx(abs(value))
    assert partial.at(np.array([general]))[0] == pytest.approx(value) or partial.at(np.array([general]))[0] == pytest.approx(-value)


def test_the_factors_of_a_group_with_the_centre_away_from_the_origin_are_refused():
    # the inversion has a translation: not compared (a group with no centre at all is: sponge-combinations.md, B)
    symmetry = crystal.symmetry(unit_cell=(7, 7, 11, 90, 90, 90), space_group_symbol="I 41/a :1")
    with pytest.raises(abin.FabError, match="centre of symmetry"):
        abin.PartialFactors(np.zeros((0, 3)), np.zeros(0), symmetry, symm=symm_of(symmetry))
    for symbol in ("P 21", "P 21 21 21"):
        symmetry = crystal.symmetry(unit_cell=(7, 8, 9, 90, 90, 90), space_group_symbol=symbol)
        assert not abin.PartialFactors(np.zeros((0, 3)), np.zeros(0), symmetry, symm=symm_of(symmetry)).centric


# ---- policy ----------------------------------------------------------------------------------------------------------------

def ins_of(*lines, latt=1, hklf="HKLF 4"):
    return insfile.read("\n".join(["TITL t", "CELL 0.71073 7 9 11 90 90 90", "LATT %d" % latt, "SFAC C", "UNIT 4", "L.S. 2", *lines,
                                   "C1 1 0.1 0.2 0.3 11 0.05", hklf, "END"]))


@pytest.mark.parametrize("line", ["ABIN", "ABIN 1", "ABIN 1 1", "ABIN -1", "ABIN 1 0", "ABIN 1 -1", "ABIN 0", "ABIN 0 0"])
def test_abin_alone_and_the_numbers_that_mean_the_same_are_accepted(line):
    ins = ins_of(line)
    assert not [e for e in policy.check(ins).errors if "ABIN" in e]
    assert policy.abin_used(ins) == (not line.startswith("ABIN 0"))


@pytest.mark.parametrize("line,part", [("ABIN 2", "n1"), ("ABIN 3 1", "n1"), ("ABIN 1.5", "n1"), ("ABIN 1 2", "n2"), ("ABIN 1 5", "n2"),
                                       ("ABIN 1 1.5", "n2"), ("ABIN 1 1 1", "one or two numbers"), ("ABIN x", "one or two numbers")])
def test_the_forms_with_free_variables_are_refused(line, part):
    errors = [e for e in policy.check(ins_of(line)).errors if "ABIN" in e]
    assert errors and part in errors[0], errors


def test_the_combinations_that_were_not_compared_are_refused():
    cases = {"two ABIN": (["ABIN", "ABIN"], dict(), "more than one ABIN"),
             "SWAT": (["ABIN", "SWAT"], dict(), "SWAT"),
             "CGLS": (["ABIN", "CGLS 3"], dict(), "CGLS")}
    for name, (lines, kw, text) in cases.items():
        errors = [e for e in policy.check(ins_of(*lines, **kw)).errors if text in e]
        assert errors, name
    # (and none for a group with no centre, LATT -1: sponge-combinations.md, B; nor for the inversion twin of it, with its BASF)
    assert not [e for e in policy.check(ins_of("ABIN", latt=-1)).errors if "ABIN" in e]
    # (the general twins take ABIN too, with the A + iB of each line's own index: docs/findings/twin.md, `ABIN and general twins`)
    for twin in (["TWIN", "BASF 0.2"], ["TWIN -1 0 0 0 -1 0 0 0 -1 2", "BASF 0.2"], ["TWIN"], ["TWIN 0 1 0 1 0 0 0 0 -1 2", "BASF 0.2"],
                 ["TWIN 0 1 0 1 0 0 0 0 -1 -4", "BASF 0.2 0.1 0.1"]):
        assert not [e for e in policy.check(ins_of("ABIN", *twin, latt=-1)).errors if "ABIN" in e or "BASF" in e], twin
    # (HKLF 5 data take ABIN, with the BASF that they have: tests/shelxl/test_abin_hklf5.py)
    assert not [e for e in policy.check(ins_of("ABIN", "BASF 0.3", hklf="HKLF 5")).errors if "ABIN" in e or "BASF" in e]
    # (and no ABIN error for a refinement with EXTI: compared, tests/shelxl/test_abin.py)
    assert not [e for e in policy.check(ins_of("ABIN", "EXTI 0.1")).errors if "ABIN" in e]


def test_a_centre_that_symm_gives_is_refused_with_abin(tmp_path):
    # LATT -1 with SYMM -X, -Y, -Z is P-1; whether shelxl takes A + iB there as for LATT 1 was not compared
    from takanawa import job
    (tmp_path / "t.ins").write_text("\n".join(["TITL t", "CELL 0.71073 7 9 11 90 90 90", "ZERR 2 0 0 0 0 0 0", "LATT -1", "SYMM -X, -Y, -Z",
                                              "SFAC C", "UNIT 2", "L.S. 2", "ABIN", "FVAR 1", "C1 1 0.1 0.2 0.3 11 0.05", "HKLF 4", "END", ""]))
    (tmp_path / "t.hkl").write_text("   1   0   0   10.00    1.00\n   0   1   0   10.00    1.00\n   0   0   0    0.00    0.00\n")
    (tmp_path / "t.fab").write_text("    1    0    0      1.00      0.00\n    0    0    0      0.00      0.00\n")
    job.run(str(tmp_path / "t"), threads=1)
    assert "takanawa does not support ABIN with a centre of symmetry that SYMM gives (LATT < 0) yet" in (tmp_path / "t.lst").read_text()


def test_an_abin_after_hklf_is_not_read():
    ins = insfile.read("\n".join(["TITL t", "CELL 0.71073 7 9 11 90 90 90", "LATT 1", "SFAC C", "UNIT 4", "L.S. 2",
                                  "C1 1 0.1 0.2 0.3 11 0.05", "HKLF 4", "ABIN 2", "END"]))
    assert not policy.abin_used(ins)
    assert not [e for e in policy.check(ins).errors if "ABIN" in e]


# ---- the derivative rows ------------------------------------------------------------------------------------------------------

def test_the_rows_with_a_mask_are_the_central_differences_of_the_calculated_intensity():
    """The intensity of a reflection with A + iB added to F: the gradient that `corrected_observable_grad` makes of F and the
    derivatives of F against central differences of |F + A + iB|^2, for the site and the U of an anisotropic atom."""
    xs = xray.structure(crystal_symmetry=crystal.symmetry((10, 11, 12, 90, 95, 90), space_group_symbol="P -1"))
    for label, site in [("C1", (.21, .31, .11)), ("C2", (.12, .27, .38)), ("N3", (.45, .02, .31))]:
        xs.add_scatterer(xray.scatterer(label=label, site=site, u=.03, scattering_type=label[0]))
    xs.convert_to_anisotropic()
    for sc in xs.scatterers():
        sc.flags.set_grad_site(True)
        sc.flags.set_grad_u_aniso(True)
    xs.scattering_type_registry(table="it1992")
    rp = reparametrisation(xs, [], connectivity_table(xs))
    rp.linearise()
    rp.store()
    linear = direct.f_calc_modulus_squared(xs)
    rng = random.Random(4)
    for h in [(1, 2, 3), (3, 1, 2), (2, -2, 1)]:
        mask = complex(rng.uniform(-5, 5), rng.uniform(-5, 5))
        linear.linearise(h)
        gradient = np.array(normal_eqns.corrected_observable_grad(linear, np.array([mask]), {}, 0).as_numpy_array())
        parameter_map = xs.parameter_map()
        checked = 0
        for i, attr, size, step in ((0, "site", 3, 1e-6), (1, "u_star", 6, 1e-8)):
            start = getattr(parameter_map[i], "site" if attr == "site" else "u_aniso")
            for k in range(size):
                values = []
                for sign in (1, -1):
                    sc = xs.scatterers()[i]
                    original = list(getattr(sc, attr))
                    modified = list(original)
                    modified[k] += sign * step
                    setattr(sc, attr, tuple(modified))
                    linear.linearise(h)
                    values.append(abs(linear.f_calc + mask) ** 2)
                    setattr(sc, attr, tuple(original))
                numeric = (values[0] - values[1]) / (2 * step)
                assert gradient[start + k] == pytest.approx(numeric, rel=1e-5, abs=1e-5)
                checked += 1
        assert checked == 9
        linear.linearise(h)


# ---- the stop, and a refinement ----------------------------------------------------------------------------------------------

def synthetic(tmp_path, ls=0, keep=(0, 1, 2, 3, 4), d_min=1.2, extra=("ABIN",), seed=7):
    s = hs.structure("P 1 21/c 1", seed=seed, d_min=d_min, cell=CELL)
    indices = [tuple(h) for h in s.indices]
    f_keep, f_omit = hs.partial_factors(s, list(keep), indices)
    k = 0.99
    values = k * k * np.abs(f_keep + f_omit) ** 2
    lines = [hs.hklf_line(h, float(v), 0.03 * float(v) + 2.0) for h, v in zip(indices, values)] + [hs.hklf_line((0, 0, 0), 0.0, 0.0)]
    ins = hs.subset_ins(s, list(keep), ls=ls, extra_lines=list(extra), fvar="%g" % k, lists=("LIST 4",))
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text("\n".join(lines) + "\n")
    return s, indices, f_omit, k


def fab_of(indices, f_omit, skip=()):
    skip = set(skip)
    return "\n".join("%4d%4d%4d%10.4f%10.4f" % (*h, f.real, f.imag) for i, (h, f) in enumerate(zip(indices, f_omit)) if i not in skip) \
        + "\n   0   0   0    0.00    0.00\n"


def run(tmp_path):
    out = io.StringIO()
    job.run(str(tmp_path / "t"), threads=1, stream=out)
    return out.getvalue()


def test_a_missing_name_fab_stops_after_the_cell_contents_and_empties_res_and_fcf(tmp_path):
    synthetic(tmp_path)
    (tmp_path / "t.fcf").write_text("OLD\n")
    (tmp_path / "t.res").write_text("OLD\n")
    out = run(tmp_path)
    assert out.endswith(" Systematic absence violations:    0    Bad equivalents:    0\n\n ** CANNOT OPEN FILE t.fab **\n\n")
    assert (tmp_path / "t.res").read_text() == "" and (tmp_path / "t.fcf").read_text() == ""
    lst = (tmp_path / "t.lst").read_text()
    assert "CANNOT OPEN FILE" not in lst and "Unit-cell contents" in lst and "ATOM" not in lst and "finished" not in lst


@pytest.mark.parametrize("ls", [0, 2])
def test_the_classes_without_a_line_are_named_20_at_most_and_counted_all(tmp_path, ls):
    s, indices, f_omit, _ = synthetic(tmp_path, ls=ls)
    skip = range(100, 140)
    (tmp_path / "t.fab").write_text(fab_of(indices, f_omit, skip=skip))
    (tmp_path / "t.fcf").write_text("OLD\n")
    out = run(tmp_path)
    named = [l for l in out.splitlines() if l.startswith(" No partial structure factors A and B for reflection")]
    assert len(named) == 20 and "** TERMINATED BECAUSE 40 PARTIAL STRUCTURE FACTORS MISSING **" in out
    # in the order of name.fcf (l, k, h of the representative of the class) and written with the width of 4
    sg = s.xs.space_group()
    classes = sorted((reflections.representative(indices[i], sg, True) for i in skip), key=lambda h: (h[2], h[1], h[0]))
    assert named == [" No partial structure factors A and B for reflection%4d%4d%4d" % h for h in classes[:20]]
    lst = (tmp_path / "t.lst").read_text()
    assert [l for l in lst.splitlines() if l.startswith(" No partial")] == named
    assert ("Final Structure Factor Calculation" in lst) == (ls == 0) and (" Least-squares cycle   1" in lst) == (ls > 0)
    assert "Time profile in seconds" in lst and "TERMINATED BECAUSE" in lst
    # name.res is the model as read, as a .res without END; name.fcf is empty
    res = (tmp_path / "t.res").read_text()
    assert res.splitlines()[0] == "TITL v" and res.rstrip().endswith("HKLF 4") and "\nEND" not in res
    assert (tmp_path / "t.fcf").read_text() == ""


def test_the_classes_that_the_data_do_not_use_need_no_line(tmp_path):
    """SHEL and OMIT h k l take classes out of the data: SHELXL asks for no line of them (tests/shelxl/test_abin.py)."""
    s, indices, f_omit, _ = synthetic(tmp_path, extra=("ABIN", "SHEL 20 1.3", "OMIT 1 0 0"))
    uc = s.xs.unit_cell()
    near = [i for i, h in enumerate(indices) if uc.d(h) >= 1.3 and h not in ((1, 0, 0),)]
    (tmp_path / "t.fab").write_text(fab_of(indices, f_omit, skip=[i for i in range(len(indices)) if i not in set(near)]))
    out = run(tmp_path)
    assert "TERMINATED" not in out and "** CANNOT" not in out and "R1 = " in (tmp_path / "t.lst").read_text()


def test_with_r_free_only_the_classes_of_the_reflections_of_the_refinement_need_a_line(tmp_path):
    """L.S. 2 -10: every 10th reflection in the order of name.fcf is left out of the refinement and is calculated without A + iB, so that SHELXL asks
    for the line of the class of a reflection of the refinement and not for that of a class that only a free reflection is in
    (tests/shelxl/test_rfree.py)."""
    s, indices, f_omit, _ = synthetic(tmp_path, ls=2)
    (tmp_path / "t.ins").write_text((tmp_path / "t.ins").read_text().replace("L.S. 2", "L.S. 2 -10"))
    sg = s.xs.space_group()
    classes = sorted((reflections.representative(h, sg, True) for h in indices), key=lambda h: (h[2], h[1], h[0]))
    free, work = classes[9::10][:3], [c for i, c in enumerate(classes) if i % 10 != 9][:3]
    at = {reflections.representative(h, sg, True): i for i, h in enumerate(indices)}
    (tmp_path / "t.fab").write_text(fab_of(indices, f_omit, skip=[at[c] for c in free]))
    out = run(tmp_path)
    assert "TERMINATED" not in out and "R1(Free) = " in (tmp_path / "t.lst").read_text()
    (tmp_path / "t.fab").write_text(fab_of(indices, f_omit, skip=[at[c] for c in free + work]))
    out = run(tmp_path)
    named = [l for l in out.splitlines() if l.startswith(" No partial structure factors A and B for reflection")]
    assert "** TERMINATED BECAUSE 3 PARTIAL STRUCTURE FACTORS MISSING **" in out
    assert named == [" No partial structure factors A and B for reflection%4d%4d%4d" % h for h in work]


def test_a_line_that_is_no_number_is_refused_in_takanawas_words(tmp_path):
    s, indices, f_omit, _ = synthetic(tmp_path)
    (tmp_path / "t.fab").write_text("   1   2 abc  1.00  2.00\n" + fab_of(indices, f_omit))
    out = run(tmp_path)
    assert "** name.fab line 1: 'abc' is not a number **" in out


def test_refinement_with_the_partial_factors_finds_the_parameters_back(tmp_path):
    """Data made of the whole structure, a model of 5 of its 7 atoms and A + iB of the other two: the refinement from
    displaced coordinates (L.S. 12) finds the coordinates back (R1 and wR2 of the starting model are those of the true one at L.S. 0)."""
    s, indices, f_omit, k = synthetic(tmp_path, ls=12, d_min=1.0)
    (tmp_path / "t.fab").write_text(fab_of(indices, f_omit))
    true = hs.subset_ins(s, [0, 1, 2, 3, 4], ls=0, extra_lines=["ABIN"], fvar="%g" % k, lists=("LIST 4",))
    (tmp_path / "t0.ins").write_text(true)
    (tmp_path / "t0.hkl").write_text((tmp_path / "t.hkl").read_text())
    (tmp_path / "t0.fab").write_text((tmp_path / "t.fab").read_text())
    exact = job.refine_files(tmp_path / "t0.ins", tmp_path / "t0.hkl", tmp_path / "t0.res", strict=True)
    assert exact.final.wr2 < 0.005                       # (the .fab has four decimals)
    moved = (tmp_path / "t.ins").read_text().replace("0.43365", "0.43665").replace("0.55105", "0.54805").replace("0.22108", "0.22408")
    (tmp_path / "t.ins").write_text(moved)
    refined = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True)
    assert refined.final.wr2 < 0.005
    got = {a.name: a for a in insfile.read((tmp_path / "t.res").read_text(), apply_shared=False).atoms}
    want = {a.name: a for a in insfile.read((tmp_path / "t0.res").read_text(), apply_shared=False).atoms}
    for name in ("N1", "C2", "S4"):
        assert [c.value([]) for c in got[name].site] == pytest.approx([c.value([]) for c in want[name].site], abs=2e-4)


def test_an_atom_whose_u_is_below_the_floor_of_the_debye_waller_exponent_is_refused_with_abin(tmp_path):
    """The Debye-Waller correction (dwcut) and A + iB of ABIN are both added to F; that sum was not compared with shelxl, so a run that
    has an atom below the floor stops with ABIN as it does with HKLF 5 (docs/findings/hklf5-abin-twst.md, T-3 fix, M2): at the input
    (here), and at a cycle's start (`_setup`, which also runs for the final statistics)."""
    s, indices, f_omit, _ = synthetic(tmp_path, ls=2)
    (tmp_path / "t.fab").write_text(fab_of(indices, f_omit))
    ins = (tmp_path / "t.ins").read_text()
    low = ins.replace("N1 2 0.03750 0.43365 0.06986 11.00000 0.03", "N1 2 0.03750 0.43365 0.06986 11.00000 -0.200")
    assert low != ins
    (tmp_path / "low.ins").write_text(low)
    (tmp_path / "low.hkl").write_text((tmp_path / "t.hkl").read_text())
    (tmp_path / "low.fab").write_text((tmp_path / "t.fab").read_text())
    with pytest.raises(NotImplementedError, match=r"ABIN with an atom whose U is below the floor of the Debye-Waller exponent \(N1\)"):
        job.refine_files(tmp_path / "low.ins", tmp_path / "low.hkl", tmp_path / "low.res", strict=True)
    out = io.StringIO()
    job.run(str(tmp_path / "low"), threads=1, stream=out)
    assert "** NotImplementedError: ABIN with an atom whose U is below the floor of the Debye-Waller exponent (N1) is not verified yet **" \
        in out.getvalue()
    # the same atom without ABIN takes the correction as before (no name.fab is read)
    plain = low.replace("ABIN\n", "").replace("L.S. 2", "L.S. 0")
    (tmp_path / "plain.ins").write_text(plain)
    (tmp_path / "plain.hkl").write_text((tmp_path / "t.hkl").read_text())
    assert job.refine_files(tmp_path / "plain.ins", tmp_path / "plain.hkl", tmp_path / "plain.res", strict=True).refinement._held
    # an atom that a cycle takes below the floor (`_limit_adps` holds it) stops the next `_setup`
    result = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True)
    assert not result.refinement._held
    result.refinement._held[0] = 0.03
    with pytest.raises(NotImplementedError, match="ABIN with an atom whose U is below the floor"):
        result.refinement._setup()


def test_the_rows_refuse_the_corrections_that_were_not_compared_with_abin():
    """The lower layer (`normal_eqns._refuse_unsupported_corrections`) stops what the input stage and `_setup` stop, were they relaxed."""
    from types import SimpleNamespace
    observations = SimpleNamespace(merohedral_components=(), twin_fractions=())
    base = dict(abin_f=np.zeros(2, dtype=complex), observations=observations, f_mask=None, swat=None, dw_correction=None,
                reparametrisation=SimpleNamespace(extinction=None), hklf5=None)
    normal_eqns._refuse_unsupported_corrections(SimpleNamespace(**base))
    for key, value, text in (("swat", object(), "ABIN with SWAT"), ("dw_correction", object(), "ABIN with the Debye-Waller correction"),
                             ("observations", SimpleNamespace(merohedral_components=(object(),), twin_fractions=()), "ABIN with twin components")):
        with pytest.raises(NotImplementedError, match=text):
            normal_eqns._refuse_unsupported_corrections(SimpleNamespace(**{**base, key: value}))


def test_the_difference_map_of_a_model_with_the_partial_factors_has_no_peak_where_the_omitted_atoms_are(tmp_path):
    """With the A + iB of the omitted atoms in Fc, the difference density is noise; without them there is a strong peak at an omitted atom."""
    s, indices, f_omit, k = synthetic(tmp_path, ls=0, d_min=1.0, extra=("ABIN", "FMAP 2", "PLAN 5"))
    (tmp_path / "t.fab").write_text(fab_of(indices, f_omit))
    with_fab = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True)
    without = (tmp_path / "t.ins").read_text().replace("ABIN\n", "")
    (tmp_path / "u.ins").write_text(without)
    (tmp_path / "u.hkl").write_text((tmp_path / "t.hkl").read_text())
    plain = job.refine_files(tmp_path / "u.ins", tmp_path / "u.hkl", tmp_path / "u.res", strict=True)
    assert with_fab.difference.highest.height < 0.5 < plain.difference.highest.height


# ---- ABIN with an inversion twin ---------------------------------------------------------------------------------------------

def twin_synthetic(tmp_path, fraction=0.3, symbol="P 21 21 21", seed=20, ls=12, extra=("ABIN", "TWIN", "BASF 0.2"), d_min=1.1):
    """The data of an inversion twin of the whole structure, k^2 ((1 - x) |F + A + iB|^2 (h) + x |F + A + iB|^2 (-h)), a model that lacks the
    last two atoms and a name.fab that has their A + iB for every index (no anomalous scattering for these two: a density from SQUEEZE has none)."""
    s = hs.structure(symbol, seed=seed, d_min=d_min, cell=None, anomalous=True)
    indices = [tuple(int(v) for v in h) for h in s.indices]
    keep = (0, 1, 2, 3, 4)
    f_keep, f_omit = hs.partial_factors(s, list(keep), indices)
    f_keep_m, f_omit_m = hs.partial_factors(s, list(keep), [tuple(-v for v in h) for h in indices])
    k = 0.99
    values = k * k * ((1 - fraction) * np.abs(f_keep + f_omit) ** 2 + fraction * np.abs(f_keep_m + f_omit_m) ** 2)
    lines = [hs.hklf_line(h, float(v), 0.03 * float(v) + 2.0) for h, v in zip(indices, values)] + [hs.hklf_line((0, 0, 0), 0.0, 0.0)]
    (tmp_path / "t.ins").write_text(hs.subset_ins(s, list(keep), ls=ls, extra_lines=list(extra), fvar="%g" % k, lists=("LIST 4",)))
    (tmp_path / "t.hkl").write_text("\n".join(lines) + "\n")
    (tmp_path / "t.fab").write_text(fab_of(indices, f_omit))
    return s, indices


def test_abin_with_an_inversion_twin_gives_the_second_line_the_a_plus_ib_of_its_own_index(tmp_path):
    """Fc^2 of the least squares is (1 - x) |F + A + iB|^2 (h) + x |F + A + iB|^2 (-h), the A + iB of -h at the second (the conjugate of A + iB
    at h, which is the same where the part has no f'': shelxl, tests/shelxl/test_sponge_combinations.py; test_abin_flack.py has f''), and the
    refinement finds BASF and the atoms of noise-free data back."""
    twin_synthetic(tmp_path)
    r = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True).refinement
    assert r.abin is not None and r.ls.abin is r.abin
    x = r.twin_components[0].value
    assert x == pytest.approx(0.3, abs=2e-3)
    xs = r.model.xray_structure
    indices = r.ls.observations.fo_sq.indices()
    opposite = flex.miller_index([tuple(-v for v in h) for h in indices])

    def moduli(hkl):
        f = miller.set(xs.crystal_symmetry(), hkl, anomalous_flag=True).structure_factors_from_scatterers(xs, algorithm="direct").f_calc().data()
        return np.abs(np.asarray(f) + r.abin.at(np.array([tuple(h) for h in hkl]))) ** 2
    expected = (1 - x) * moduli(indices) + x * moduli(opposite)
    assert np.max(np.abs(np.asarray(r.ls.fc_sq.data()) - expected)) < 1e-4 * np.max(expected)
    assert r.ls.wR2() < 0.05


def test_abin_with_a_twin_needs_the_kernel_and_a_job_that_skips_the_policy_takes_no_general_twin(tmp_path, monkeypatch):
    from takanawa import native_rows
    twin_synthetic(tmp_path, ls=2)
    monkeypatch.setattr(native_rows, "LIB", None)
    with pytest.raises(NotImplementedError, match="needs takanawa's C"):
        job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True)
    ins = (tmp_path / "t.ins").read_text().replace("TWIN\n", "TWIN 0 1 0 1 0 0 0 0 -1 2\n")
    (tmp_path / "g.ins").write_text(ins)
    (tmp_path / "g.fab").write_text((tmp_path / "t.fab").read_text())
    with pytest.raises(NotImplementedError, match="needs takanawa's C"):             # (the general twin needs the kernel as well)
        job.refine_files(tmp_path / "g.ins", tmp_path / "t.hkl", tmp_path / "g.res", strict=True)
    with pytest.raises(ValueError, match="other than the inversion twin"):          # (a development tool that skips the policy)
        job.refine_files(tmp_path / "g.ins", tmp_path / "t.hkl", tmp_path / "g.res", strict=False)


# ---- ABIN with HKLF 5 data ---------------------------------------------------------------------------------------------------

LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)


def hklf5_synthetic(tmp_path, fractions=(0.3,), ls=0, extra=("ABIN", "BASF 0.3"), d_min=1.2, groups=None, seed=7):
    """HKLF 5 data of the whole structure (noise-free, two domains: the lines of a group are the observation at h and a component at
    the index that LAW2 makes of it), a model that lacks the last two atoms and a name.fab that has their A + iB for every index that a
    line is written at.  Returns the structure, the lines, the rows of `hs.hklf5` and the scale k^2 of the data."""
    s = hs.structure("P 1 21/c 1", seed=seed, d_min=d_min, cell=CELL, anomalous=False)
    lines, rows = hs.hklf5(s, [LAW2], list(fractions), overlap=0.6, noise=0.0, scale=3000.0)
    x = [1.0 - sum(fractions)] + list(fractions)
    row = rows[0]
    mixed = sum(x[j] * float(hs.intensities(s, [h])[0]) for j, h in enumerate(row["hs"])) if row["kind"] == "composite" \
        else x[row["batch"] - 1] * float(hs.intensities(s, [row["hs"][0]])[0])
    k2 = row["fo"] / mixed
    seen = sorted({tuple(int(v) for v in l[:12].split()) for l in lines if l[:12].split() != ["0", "0", "0"]})
    keep = (0, 1, 2, 3, 4)
    _, f_omit = hs.partial_factors(s, list(keep), seen)
    (tmp_path / "t.ins").write_text(hs.subset_ins(s, list(keep), ls=ls, hklf="HKLF 5", extra_lines=list(extra), fvar="%.8f" % np.sqrt(k2),
                                                  lists=("LIST 4",)))
    (tmp_path / "t.hkl").write_text("\n".join(lines) + "\n")
    (tmp_path / "t.fab").write_text(fab_of(seen, f_omit))
    return s, lines, rows, k2


def test_the_lines_of_hklf5_data_take_a_plus_ib_of_their_own_index(tmp_path):
    """Fc^2 of a measurement is k^2 sum_j x_j |F(h_j) + A(h_j) + iB(h_j)|^2 over the lines of its group (tests/shelxl/test_abin_hklf5.py has
    shelxl's): noise-free data of the whole structure are fitted by a model of 5 of 7 atoms and name.fab, the refinement from
    displaced coordinates finds the structure back."""
    s, lines, rows, k2 = hklf5_synthetic(tmp_path, ls=0)
    result = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True)
    assert result.final.wr2 < 0.005
    r = result.refinement
    assert r.abin is not None and r.ls.abin is r.abin and r.ls.abin_f is not None
    # the lines of the groups, by hand: the component lines have the A + iB of their own index
    xs = r.model.xray_structure
    x = r.twin_fractions[0].value if r.twin_fractions else 0.3
    hkl = r.hklf5
    own = np.array([tuple(h) for h in r.ls.observations.fo_sq.indices()], dtype=np.int64)

    def moduli(indices):
        f = miller.set(xs.crystal_symmetry(), flex.miller_index([tuple(int(v) for v in h) for h in indices]),
                       anomalous_flag=True).structure_factors_from_scatterers(xs, algorithm="direct").f_calc().data()
        return np.abs(np.asarray(f) + r.abin.at(np.asarray(indices, dtype=np.int64))) ** 2
    expected = np.empty(len(own))
    for g in range(len(own)):
        components = hkl.component_hkl[hkl.offsets[g]:hkl.offsets[g + 1]]
        scales = hkl.component_scale_index[hkl.offsets[g]:hkl.offsets[g + 1]]
        expected[g] = (1 - 0.3 if hkl.scale_index[g] == 1 else 0.3) * moduli([own[g]])[0] \
            + sum((1 - 0.3 if sc == 1 else 0.3) * moduli([c])[0] for c, sc in zip(components, scales))
    fc = np.asarray(r.ls.fc_sq.data())
    assert np.max(np.abs(fc - expected)) < 1e-6 * np.max(fc)
    # (an observation of batch 1 and a component of batch -2 in one group: the two A + iB of the line's own index; a model without ABIN's
    # lines would have the wR2 of the plain refinement)
    plain = (tmp_path / "t.ins").read_text().replace("ABIN\n", "")
    (tmp_path / "p.ins").write_text(plain)
    (tmp_path / "p.hkl").write_text((tmp_path / "t.hkl").read_text())
    assert job.refine_files(tmp_path / "p.ins", tmp_path / "p.hkl", tmp_path / "p.res", strict=True).final.wr2 > 0.05


def test_the_lines_at_both_indices_of_a_class_with_b_not_0_take_the_conjugate_where_shelxl_does(tmp_path):
    """The model and name.fab both have f'' (P2(1)/c, an S atom in each): Fc^2 of a line of HKLF 5 data at r and at -r of a class is
    |F + A + iB|^2 with A + iB that the line of name.fab at r is carried to the index of the line by the last operation of the
    .ins that takes it there (the 2(1) axis after the identity and the inversion: the line at -r of a general class has the
    conjugate, the line at r of an h0l class has it, the line at -r has not), as the values of shelxl show (tests/shelxl/test_abin_hklf5.py,
    `test_every_index_of_a_class_with_b_not_0_agrees_with_shelxl`).  Without the indices of the lines (`lines=True` of `abin_lines`)
    every line would have the A + iB of the merged data, and this fails."""
    s = hs.structure("P 1 21/c 1", seed=11, d_min=1.5, cell=CELL, anomalous=3.0, elements={0: "S", 5: "S"})
    base = [h for h in s.indices if not hs.is_absent(s, h) and h[0] > 0]
    picks = [h for h in base if h[1] != 0][:10] + [h for h in base if h[1] == 0][:10]
    both = [h for r in picks for h in (r, tuple(-v for v in r))]
    lines = hs.raw_lines(s, [[(h, 1)] for h in both], lambda b: 1.0, noise=0.0, scale=3000.0)
    keep = (0, 1, 2, 3, 4)
    _, omitted = hs.partial_factors(s, list(keep), picks)
    (tmp_path / "t.ins").write_text(hs.subset_ins(s, list(keep), ls=0, hklf="HKLF 5", extra_lines=["ABIN"], fvar="0.99", lists=("LIST 4",)))
    (tmp_path / "t.hkl").write_text("\n".join(lines) + "\n")
    (tmp_path / "t.fab").write_text(fab_of(picks, omitted))
    r = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True).refinement
    own = [tuple(int(v) for v in h) for h in r.ls.observations.fo_sq.indices()]
    assert own == both
    f_kept, f_omitted = hs.partial_factors(s, list(keep), both)
    screw = [sgtbx.rt_mx("-x,y+1/2,-z+1/2")]
    anchor = {h: g for g in picks for h in (g, tuple(-v for v in g))}
    expected = []
    conjugated = 0
    for h, fk, fo in zip(both, f_kept, f_omitted):
        _, product = last_operation(screw, anchor[h], h)
        conjugated += product
        expected.append(abs(fk + (np.conj(fo) if product else fo)) ** 2)
    assert conjugated and conjugated < len(both)
    assert np.max(np.abs(np.asarray(r.ls.fc_sq.data()) - np.array(expected))) < 1e-5 * np.max(expected)
    # (merged data, HKLF 4, have one A + iB for the two indices of a class; the lines of HKLF 5 have their own)
    merged = np.abs(f_kept + r.abin.at(np.array(both))) ** 2
    assert np.max(np.abs(merged - np.array(expected))) > 1e-3 * np.max(expected)


def test_abin_with_hklf5_data_refines_the_parameters_back(tmp_path):
    hklf5_synthetic(tmp_path, ls=12, d_min=1.0)
    ins = (tmp_path / "t.ins").read_text()
    moved = ins.replace("0.43365", "0.43665").replace("0.55105", "0.54805").replace("0.22108", "0.22408")
    (tmp_path / "t.ins").write_text(moved)
    result = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True)
    assert result.final.wr2 < 0.01
    assert abs(result.refinement.twin_fractions[0].value - 0.3) < 2e-3


def test_abin_with_hklf5_data_needs_the_kernel(tmp_path, monkeypatch):
    from takanawa import native_rows
    hklf5_synthetic(tmp_path, ls=2)
    monkeypatch.setattr(native_rows, "LIB", None)
    with pytest.raises(NotImplementedError, match="ABIN with a TWIN or HKLF 5 data needs takanawa's C"):
        job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True)
    out = io.StringIO()
    job.run(str(tmp_path / "t"), threads=1, stream=out)
    assert "** NotImplementedError: ABIN with a TWIN or HKLF 5 data needs takanawa's C++ kernel" in out.getvalue()
    # (without ABIN the same data go through the other path)
    plain = (tmp_path / "t.ins").read_text().replace("ABIN\n", "")
    (tmp_path / "p.ins").write_text(plain)
    (tmp_path / "p.hkl").write_text((tmp_path / "t.hkl").read_text())
    job.refine_files(tmp_path / "p.ins", tmp_path / "p.hkl", tmp_path / "p.res", strict=True)


def test_the_partial_factors_of_an_absent_index_are_none_and_ask_for_none():
    cs = crystal.symmetry(unit_cell=CELL, space_group_symbol="P 1 21/c 1")
    p = abin.PartialFactors(np.array([[1, 0, 1], [1, 0, 2], [2, 1, 3]]), np.array([5 + 1j, 6 + 0j, 7 + 0j]), cs, symm=symm_of(cs))
    absent = [(1, 0, 1), (3, 0, 3), (0, 1, 0)]                      # h 0 l with l odd, 0 k 0 with k odd
    present = [(1, 0, 2), (2, 1, 3), (4, 0, 2)]
    assert p.absent(absent).tolist() == [True, True, True] and p.absent(present).tolist() == [False, False, False]
    assert np.all(p.at(absent) == 0) and np.all(p.at([(1, 0, 2)]) != 0)
    # (the line at (1, 0, 1) is of an absent class: a value there is not used, and no value is asked for there)
    assert p.missing(absent) == [] and p.missing([(5, 0, 2)]) == [0]


def test_a_line_of_a_class_without_a_plus_ib_is_named_with_its_twin_component_in_the_order_it_is_asked():
    from takanawa import listing
    assert listing.partial_factors_missing((1, -2, 3)) == " No partial structure factors A and B for reflection   1  -2   3"
    assert listing.partial_factors_missing((-6, -4, -1), 1) == " No partial structure factors A and B for reflection  -6  -4  -1"
    assert listing.partial_factors_missing((-6, -4, -1), 2) == " No partial structure factors A and B for reflection  -6  -4  -1 (twin component  2)"
    assert listing.partial_factors_missing((-6, -4, -1), 12).endswith(" (twin component 12)")


@pytest.mark.parametrize("line,hklf,text", [("ABIN", "HKLF 5", None), ("ABIN 2", "HKLF 5", "n1"), ("ABIN 1 2", "HKLF 5", "n2"), ("CGLS 3", "HKLF 5", "CGLS"),
                                            ("SWAT", "HKLF 5", "SWAT")])
def test_abin_with_hklf5_has_the_rules_of_the_other_forms(line, hklf, text):
    errors = [e for e in policy.check(ins_of("ABIN", "BASF 0.3", line, hklf=hklf)).errors if "ABIN" in e or line.split()[0] in e]
    if line == "ABIN":
        errors = [e for e in policy.check(ins_of("ABIN", "BASF 0.3", hklf=hklf)).errors]
    assert (not errors) if text is None else (errors and text in " ".join(errors)), errors


def test_a_twin_with_hklf5_and_abin_is_left_to_the_stop_of_the_reading():
    """TWIN with HKLF 5 data is `** ILLEGAL TWIN/HKLF COMBINATION **` whatever the TWIN is, and shelxl gives it before it opens name.fab:
    the policy has no ABIN error of its own for it."""
    for twin in ("TWIN", "TWIN 0 1 0 1 0 0 0 0 -1 2", "TWIN -1 0 0 0 -1 0 0 0 -1"):
        errors = policy.check(ins_of("ABIN", twin, "BASF 0.3", hklf="HKLF 5")).errors
        assert not [e for e in errors if "ABIN" in e], (twin, errors)


def test_a_line_of_hklf5_data_at_the_opposite_of_the_representative_takes_the_conjugate_in_a_group_with_a_centre():
    """B of a line in a group with a centre is not 0 when the part has f'': the merged data of HKLF 4 are looked up at the representative
    index of the class (no conjugate), the lines of HKLF 5 data at the index they are written at, and a line on the other side of the
    representative index takes the conjugate (shelxl: tests/shelxl/test_abin_hklf5.py, `lines_at_both_indices`)."""
    cs = crystal.symmetry(unit_cell=CELL, space_group_symbol="P 1 21/c 1")
    general = (1, 2, 3)
    rep = reflections.representative(general, cs.space_group(), friedel=True)
    opposite = tuple(-v for v in rep)
    p = abin.PartialFactors(np.array([rep]), np.array([5.0 + 2.0j]), cs, symm=symm_of(cs))
    # a general class: the representative has the value, its opposite the conjugate for a line, the same for merged data
    assert p.at([rep], lines=True)[0] == pytest.approx(5.0 + 2.0j) and p.at([opposite], lines=True)[0] == pytest.approx(5.0 - 2.0j)
    assert p.at([rep])[0] == pytest.approx(5.0 + 2.0j) and p.at([opposite])[0] == pytest.approx(5.0 + 2.0j)
    # a class whose proper operations carry r to -r (h 0 l): the line at r has what the class has (the line of the file at r gave the
    # conjugate of it, the rule of the rows), the line at -r the conjugate
    band = reflections.representative((2, 0, 4), cs.space_group(), friedel=True)
    q = abin.PartialFactors(np.array([band]), np.array([5.0 + 2.0j]), cs, symm=symm_of(cs))
    at_rep, at_minus = q.at([band], lines=True)[0], q.at([tuple(-v for v in band)], lines=True)[0]
    assert at_minus == pytest.approx(np.conj(at_rep)) and abs(at_rep.imag) == pytest.approx(2.0)
    # a group with no centre: a Friedel pair is carried by the product with the inversion alone, and in a general class a line and a merged
    # reflection have the same value at each of the two indices
    acentric = crystal.symmetry(unit_cell=CELL, space_group_symbol="P 1 21 1")
    r = abin.PartialFactors(np.array([general]), np.array([5.0 + 2.0j]), acentric, symm=symm_of(acentric))
    assert r.at([general], lines=True)[0] == pytest.approx(r.at([general])[0])
    assert r.at([tuple(-v for v in general)], lines=True)[0] == pytest.approx(r.at([tuple(-v for v in general)])[0]) == pytest.approx(5.0 - 2.0j)
