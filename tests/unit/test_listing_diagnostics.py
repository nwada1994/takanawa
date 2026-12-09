"""The diagnostic sections of the listing (step L-6e, docs/findings/listing-diagnostics.md): the analysis of variance
(the groups, GooF, K and R1), the Q peaks with their nearest atoms and the shortest distances between them, the first
summary of restraints and the idealized hydrogen atoms (expected lines are the forms of shelxl 2025/1 output)."""

import math

import numpy as np
import pytest

from takanawa import hydrogen_listing, listing, peaks_listing, restraint_summary, variance
from takanawa.dev import listing_diagnostics_check as ldc
from takanawa.shelx import build


# ---- the analysis of variance ---------------------------------------------------------------------------------

def arrays(n, seed=1):
    rng = np.random.default_rng(seed)
    fc_sq = rng.exponential(100.0, n)
    fo = fc_sq * (1 + 0.05 * rng.standard_normal(n))
    d = rng.uniform(0.8, 6.0, n)
    return dict(fo_scaled=fo, fc_sq=fc_sq, wd2=np.full(n, 2.0), fo_amp=np.sqrt(np.abs(fo)),
                fc_amp=np.sqrt(fc_sq), d=d)


def test_the_groups_hold_about_a_tenth_of_the_reflections_each_and_all_of_them():
    analysis = variance.analyse(arrays(5000), 100)
    for table in (analysis.fc, analysis.resolution):
        assert sum(table.n) == 5000
        assert all(abs(n - 500) < 60 for n in table.n)


def test_the_boundaries_lie_on_the_grid_of_a_thousandth_and_ascend_or_descend():
    data = arrays(4000)
    fc = np.sqrt(data["fc_sq"])
    cells = variance._cells(fc / fc.max())
    ascending = variance.boundaries(cells, 4000, True)
    assert ascending == sorted(ascending) and all(isinstance(c, int) for c in ascending)
    cells = variance._cells(1 / (2 * data["d"]))
    descending = variance.boundaries(cells, 4000, False)
    assert descending == sorted(descending, reverse=True)


def test_the_goof_of_a_group_is_that_of_the_residuals_over_its_share_of_n_minus_p():
    data = arrays(2000)
    analysis = variance.analyse(data, 100)
    # every wd2 is 2.0: sum over n_g, so S_g = sqrt(2 n_g / (n_g (N - p) / N)) = sqrt(2 N / (N - p))
    expected = math.sqrt(2 * 2000 / 1900)
    for table in (analysis.fc, analysis.resolution):
        assert all(abs(g - expected) < 1e-12 for g, n in zip(table.goof, table.n) if n)


def test_k_is_the_sum_of_fo_over_the_sum_of_fc_and_r1_is_the_resolution_tables_only():
    data = arrays(3000)
    analysis = variance.analyse(data, 100)
    assert analysis.fc.r1 is None and len(analysis.resolution.r1) == 10
    sl = 1 / (2 * data["d"])
    cells = variance._cells(sl)
    group = variance._group_of(cells, variance.boundaries(cells, 3000, False), False)
    first = group == 0
    assert analysis.resolution.k[0] == pytest.approx(data["fo_scaled"][first].sum() / data["fc_sq"][first].sum())
    r1 = np.abs(data["fo_amp"][first] - data["fc_amp"][first]).sum() / data["fo_amp"][first].sum()
    assert analysis.resolution.r1[0] == pytest.approx(r1)
    # the first group of the resolution is the highest resolution, the first group of the Fc is the weakest
    assert analysis.resolution.edges[0] == pytest.approx(data["d"].min())
    assert analysis.fc.edges[0] == 0.0 and analysis.fc.edges[-1] == 1.0 and analysis.resolution.edges[-1] == math.inf


def test_the_lines_of_the_tables_are_in_shelxls_columns():
    text = """ Fc/Fc(max)       0.000    0.009    0.019    0.030    0.040    0.052    0.065    0.082    0.108    0.154    1.000
 Number in group       486.     496.     501.     473.     482.     478.     462.     478.     477.     483.
            GooF      2.131    1.696    1.479    1.281    1.003    0.774    0.800    0.969    1.076    1.353
             K        4.488    1.526    1.221    1.122    1.054    1.017    1.002    0.989    0.989    1.007
 Resolution(A)    0.53     0.55     0.57     0.60     0.63     0.67     0.72     0.79     0.90     1.14     inf
 Number in group       490.     477.     483.     477.     484.     479.     480.     483.     479.     484.
            GooF      1.149    1.135    1.283    1.322    1.313    1.294    1.207    1.168    1.503    1.756
             K        1.008    1.005    1.021    1.009    1.014    1.003    1.000    0.992    0.986    1.022
             R1       0.078    0.065    0.062    0.051    0.045    0.037    0.028    0.022    0.025    0.024""".split("\n")
    fc = variance.Table([0.0, 0.009, 0.019, 0.030, 0.040, 0.052, 0.065, 0.082, 0.108, 0.154, 1.0],
                        [486, 496, 501, 473, 482, 478, 462, 478, 477, 483],
                        [2.131, 1.696, 1.479, 1.281, 1.003, 0.774, 0.800, 0.969, 1.076, 1.353],
                        [4.488, 1.526, 1.221, 1.122, 1.054, 1.017, 1.002, 0.989, 0.989, 1.007])
    res = variance.Table([0.53, 0.55, 0.57, 0.60, 0.63, 0.67, 0.72, 0.79, 0.90, 1.14, math.inf],
                         [490, 477, 483, 477, 484, 479, 480, 483, 479, 484],
                         [1.149, 1.135, 1.283, 1.322, 1.313, 1.294, 1.207, 1.168, 1.503, 1.756],
                         [1.008, 1.005, 1.021, 1.009, 1.014, 1.003, 1.000, 0.992, 0.986, 1.022],
                         [0.078, 0.065, 0.062, 0.051, 0.045, 0.037, 0.028, 0.022, 0.025, 0.024])
    lines = listing.analysis_of_variance_lines(variance.Analysis(fc, res))
    assert [line for _, line in lines] == [l for l in text]
    assert [blank for blank, _ in lines] == [2, 1, 1, 1, 2, 1, 1, 1, 1]
    assert "inf" in lines[4][1] and not any(line != line.rstrip() for _, line in lines)


def test_an_empty_group_has_zeros():
    data = arrays(8)
    analysis = variance.analyse(data, 3)
    assert sum(analysis.fc.n) == 8
    for table in (analysis.fc, analysis.resolution):
        for n, goof, k in zip(table.n, table.goof, table.k):
            if not n:
                assert goof == 0.0 and k == 0.0


# ---- the Q peaks ----------------------------------------------------------------------------------------------

P1 = """TITL peaks
CELL 0.71073 10 10 10 90 90 90
LATT -1
SFAC C H
UNIT 4 4
C1 1 0.1 0.1 0.1 11 0.03
C2 1 0.25 0.1 0.1 11 0.03
H1 2 0.1 0.2 0.1 11 0.05
HKLF 4
END"""
P21 = """TITL peaks
CELL 0.71073 10 10 10 90 90 90
LATT -1
SYMM -X, 0.5+Y, -Z
SFAC C H
UNIT 4 4
C1 1 0.2 0.1 0.1 11 0.03
HKLF 4
END"""


def labelled(text):
    xs = build.build(text).xray_structure
    return xs, [s.label.upper() for s in xs.scatterers()]


def test_the_nearest_atoms_are_listed_by_distance_with_the_hydrogen_atoms():
    xs, labels = labelled(P1)
    near = peaks_listing.nearest_atoms(xs, (0.15, 0.11, 0.1), labels)
    assert [name for _, name in near] == ["C1", "C2", "H1"]
    assert near[0][0] < near[1][0] < near[2][0]
    assert near[0][0] == pytest.approx(math.hypot(0.5, 0.1), abs=1e-9)


def test_an_image_by_a_lattice_translation_or_a_symmetry_operator_is_a_neighbour():
    xs, labels = labelled(P21)
    # 0.5 A from the image (-x, y + 1/2, -z) + (1, 0, 1) of C1; the atom is also seen through its other images
    near = peaks_listing.nearest_atoms(xs, (0.85, 0.6, 0.9), labels)
    assert near[0][1] == "C1" and near[0][0] == pytest.approx(0.5, abs=1e-9)
    assert len(near) == 2 and all(name == "C1" for _, name in near)     # one image of the atom for each operator
    assert [d for d, _ in near] == sorted(d for d, _ in near)


def test_the_row_of_a_peak_is_the_form_of_shelxl():
    row = listing.q_peak_row(1, (0.4032, 0.6234, 0.4193), 1.0, 0.78, [(0.70, "C4"), (0.71, "C5"), (1.88, "N1"), (1.90, "C3")])
    assert row == " Q1    1   0.4032  0.6234  0.4193   1.00000  0.05    0.78   0.70 C4  0.71 C5  1.88 N1  1.90 C3"
    assert listing.q_peak_row(12, (0.0, -0.0, 1.0457), 0.25, 0.99, [(2.73, "S4")]).startswith(
        " Q12   1   0.0000 -0.0000  1.0457   0.25000  0.05    0.99   2.73 S4")


def test_the_pairs_of_peaks_are_listed_with_their_images_and_the_distances_within_3_a():
    xs, _ = labelled(P21)
    pairs, border = peaks_listing.peak_pairs(xs, [(0.8, 0.6, 0.9), (0.85, 0.62, 0.9)])
    # i <= j, the distances ascend, and the pair of a peak with an image of itself is listed (i = j)
    assert all(i <= j for i, j, _ in pairs) and [d for _, _, d in pairs] == sorted(d for _, _, d in pairs)
    assert (1, 2) in [(i, j) for i, j, _ in pairs]
    assert all(d <= 3.0 for _, _, d in pairs)
    # the peak (0.8, 0.6, 0.9) and the image (-x, y + 1/2, -z) of (0.2, 0.1, 0.1) + (1, 0, 1) are the same point: no pair at 0
    assert all(d > 0.001 for _, _, d in pairs)


P_1 = """TITL peaks
CELL 0.71073 10 10 10 90 90 90
LATT 1
SFAC C H
UNIT 4 4
C1 1 0.2 0.1 0.1 11 0.03
HKLF 4
END"""


@pytest.mark.parametrize("text", [P1, P21, P_1])
@pytest.mark.parametrize("move", [(1, 0, 0), (-1, 0, 0), (0, 1, -1), (2, -2, 3), (-3, 0, 2)])
def test_a_peak_moved_by_a_lattice_translation_has_the_same_pairs_and_distances(text, move):
    # the Q peaks lie near the atoms of the .ins and may have coordinates like 1.3 or -0.4; the pairs and their
    # distances do not depend on that (the difference of two positions is wrapped to the nearest lattice point first)
    xs, _ = labelled(text)
    peaks = [(0.30, 0.25, 0.20), (0.45, 0.25, 0.20), (0.40, 0.60, 0.55), (0.62, 0.57, 0.50)]
    base = peaks_listing.all_pairs(xs, peaks)
    assert len(base) >= 2
    for k in range(len(peaks)):
        moved = [tuple(c + m * (n == k) for c, m in zip(peak, move)) for n, peak in enumerate(peaks)]
        again = peaks_listing.all_pairs(xs, moved)
        assert [(i, j) for i, j, _ in again] == [(i, j) for i, j, _ in base]
        assert [d for _, _, d in again] == pytest.approx([d for _, _, d in base], abs=1e-9)


def test_a_pair_through_the_inversion_is_found_when_the_peaks_are_a_cell_or_more_away_from_the_origin():
    xs, _ = labelled(P_1)
    # (1.30, 0, 0) and the image (-1.45, 0, 0) of (1.45, 0, 0) are 2.75 apart: 0.25 of the cell edge after the wrap
    pairs = peaks_listing.all_pairs(xs, [(1.30, 0.0, 0.0), (1.45, 0.0, 0.0)])
    assert (1, 2) in [(i, j) for i, j, _ in pairs]
    assert pytest.approx(1.5, abs=1e-9) in [d for i, j, d in pairs if (i, j) == (1, 2)]
    assert pytest.approx(2.5, abs=1e-9) in [d for i, j, d in pairs if (i, j) == (1, 2)]


def test_the_rows_of_the_table_of_the_pairs_hold_seven_each():
    lines = listing.peak_distance_lines([(i, i + 1, 1.0 + i / 10) for i in range(1, 10)])
    assert lines[0] == "".join("%7d%4d%6.2f" % (i, i + 1, 1.0 + i / 10) for i in range(1, 8))
    assert len(lines) == 2 and lines[1].split() == ["8", "9", "1.80", "9", "10", "1.90"]
    assert lines[0].startswith("      1   2  1.10")


def test_a_peak_on_a_special_position_names_the_form_not_verified_and_the_marks_follow_the_parts():
    xs, _ = labelled(P1)
    warnings = peaks_listing.warnings(xs, [(0, 0, 0)], [0.5], [(1, 2, 3.004)], marked=True)
    assert len(warnings) == 3 and "special position (Q1)" in warnings[1] and "1-2" in warnings[2]
    assert peaks_listing.warnings(xs, [(0, 0, 0)], [1.0], [], marked=False) == []
    assert peaks_listing.mark(1) == "^a" and peaks_listing.mark(-2) == "^b" and peaks_listing.mark(0) == ""


# ---- the first summary of restraints ---------------------------------------------------------------------------

def restrained(extra):
    text = """TITL framework
CELL 0.71073 10 11 12 90 90 90
LATT -1
SFAC C N
UNIT 4 4
MORE 3
%s
C1 1 0.10 0.10 0.10 11 0.03 0.03 0.03 0 0 0
C2 1 0.20 0.12 0.10 11 0.03 0.03 0.03 0 0 0
C3 1 0.28 0.20 0.11 11 0.03 0.03 0.03 0 0 0
C4 1 0.36 0.30 0.12 11 0.03 0.03 0.03 0 0 0
C5 1 0.30 0.40 0.13 11 0.03 0.03 0.03 0 0 0
HKLF 4
END""" % extra
    model = build.build(text)
    return model, model.ins


def block(extra):
    model, ins = restrained(extra)
    lines, warnings = restraint_summary.summary(model, ins)
    return [(b, l) for b, l in lines], warnings


def test_dfix_and_dang_are_in_lines_of_a_target_and_a_sigma_with_all_their_pairs():
    lines, _ = block("DFIX 1.5 0.02 C1 C2 C2 C3\nDANG 2.4 0.04 C1 C3\nDFIX 1.5 0.02 C3 C4")
    text = [l for _, l in lines]
    assert text[0].startswith(" Summary of restraints for  framework") and len(text[0]) == 103
    assert text[1] == " Distance, sigma and atom pairs for DFIX and DANG"
    assert text[2] == "     1.5000  0.020   C1 - C2   C2 - C3   C3 - C4"
    assert text[3] == "     2.4000  0.040   C1 - C3"
    assert [b for b, _ in lines][:2] == [0, 1]


def test_the_blocks_come_in_shelxls_order_with_two_blank_lines_before_chiv_and_simu():
    lines, _ = block("DFIX 1.5 0.02 C1 C2\nSADI 0.02 C1 C2 C2 C3\nFLAT 0.1 C1 C2 C3 C4\nDELU 0.01 0.01 C1 C2 C3\n"
                     "SIMU 0.04 C1 C2 C3\nISOR 0.1 C4 C5\nRIGU")
    headings = [l.strip() for b, l in lines if b]
    assert [h.split(" for ")[-1] for h in headings][:3] == ["DFIX and DANG", "SAME, SADI and NCSY", "FLAT"]
    assert [b for b, l in lines if "SIMU" in l and b] == [2]
    assert [b for b, l in lines if "DELU" in l and b] == [1]
    order = [h for h in headings]
    assert order.index("Sigma and atoms for FLAT") < order.index("Sigma and atom pairs for rigid bond (DELU) restraints") \
        < order.index("Sigma and atom pairs for similar-Uij (SIMU) restraints") \
        < order.index("Sigma and atoms for isotropic restraints (ISOR)") \
        < order.index("Sigma and atom pairs for rigid perpendicular motion (RIGU) restraints")


def test_the_lines_of_sadi_flat_isor_and_chiv_are_the_forms_of_shelxl():
    lines, _ = block("SADI 0.02 C1 C2 C2 C3\nFLAT 0.1 C1 C2 C3 C4\nISOR 0.05 C4 C5")
    text = [l for _, l in lines]
    assert "   0.0200   C1 - C2   C2 - C3" in text
    assert "   0.1000   C1 C2 C3 C4" in text
    # the terminal atom of an ISOR restraint has twice the sigma
    assert "   0.0500    C4" in text and "   0.1000    C5" in text


def test_a_summary_without_a_restraint_is_the_heading_alone():
    lines, warnings = block("")
    assert len(lines) == 1 and lines[0][1].startswith(" Summary of restraints for  framework") and warnings == []


def test_the_pairs_of_a_line_are_filled_to_twelve_less_the_longest_name():
    items = [("C%d - C%d" % (i, i + 1), [2 if i < 9 else 3, 2 if i < 8 else 3]) for i in range(1, 25)]
    lines, filled = restraint_summary._fill(items, "   0.0100   ")
    assert filled and [l.count(" - ") for l in lines][:2] == [9, 9]
    long_names = [("C10S_11 - C11S_11", [7, 7]) for _ in range(12)]
    lines, _ = restraint_summary._fill(long_names, "")
    assert [l.count(" - ") for l in lines] == [5, 5, 2]


# ---- the idealized hydrogen atoms --------------------------------------------------------------------------------

def test_the_row_of_a_riding_hydrogen_atom_is_the_form_of_shelxl_and_the_conformation_is_the_neighbours_of_the_parent():
    text = """TITL h
CELL 0.71073 10 10 10 90 90 90
LATT -1
SFAC C H
UNIT 4 4
C1 1 0.10 0.30 0.30 11 0.03
C3 1 0.25 0.40 0.30 11 0.03
C2 1 0.20 0.30 0.30 11 0.03
AFIX 43
H2 2 0.20 0.20 0.30 11 -1.2
AFIX 0
HKLF 4
END"""
    model = build.build(text)
    from takanawa.shelx import connectivity
    graph = connectivity.build(model.ins, model.xray_structure)
    sites = tuple(tuple(s.site) for s in model.xray_structure.scatterers())
    lines, notes = hydrogen_listing.rows(model, graph, sites, sites)
    assert notes == [(43, "partly")] and len(lines) == 1        # the atoms of the conformation of m = 4 are named
    assert lines[0].startswith(" H2  ") and lines[0].split()[4] == "43" and lines[0].split()[5] == "1.000"
    assert lines[0].endswith("   C2            C1  C3  ")        # the nearest first (C1 1.00 A, C3 1.12 A)
    assert listing.atom_name("H2", "H") == "H2"


def test_the_names_of_the_columns_after_the_first_carry_the_residue_and_the_part():
    from types import SimpleNamespace
    atom = SimpleNamespace(name="C3", element="C", residue_number=9999, part=1)
    assert hydrogen_listing._name(atom) == "C3_9999^a"
    assert hydrogen_listing._name(SimpleNamespace(name="H3A", element="H", residue_number=0, part=0)) == "H3A"


# ---- the check module -------------------------------------------------------------------------------------------

def test_the_check_module_cuts_the_five_sections_and_compares_them():
    listing_text = "\n".join([
        " Summary of restraints for  t", "", " Distance, sigma and atom pairs for DFIX and DANG",
        "     1.5000  0.020   C1 - C2", "", "", "   h   k   l        Fo^2      Sigma    Why rejected (first 50 of each listed)",
        "", "", " Idealized hydrogen atom generation before cycle   1", "",
        " Name     x       y       z    AFIX  d(X-H)  shift  Bonded to  Conformation determined by",
        " H3    0.6846  0.7133  0.3781   43   0.950   0.000   C3            C2  C4  ", "", "",
        " Least-squares cycle   1", "", "", " Fourier peaks appended to .res file", "",
        "              x       y       z       sof     U      Peak   Distances to nearest atoms (including eq.)", "",
        " Q1    1   0.4032  0.6234  0.4193   1.00000  0.05    0.78   0.70 C4  0.71 C5  1.88 N1  1.90 C3", "",
        " Shortest distances between peaks (including symmetry equivalents)", "",
        "      8   9  1.00      4   6  1.12", "", "", " Time profile in seconds"])
    found = ldc.sections(listing_text)
    assert sorted(found) == ["hydrogens", "pairs", "qpeaks", "summary"]
    assert len(found["hydrogens"][0]) == 4 and len(found["pairs"][0]) == 3
    differences, counts = ldc.differences(listing_text, listing_text)
    assert differences == [] and counts["peaks_ok"] == 1 and counts["pairs_ok"] == 2 and counts["lines_ok"] >= 1
    changed = listing_text.replace("0.70 C4", "0.80 C4")
    differences, _ = ldc.differences(listing_text, changed)
    assert [d[:2] for d in differences] == [("qpeaks", "neighbour")]


def test_the_layout_of_the_check_leaves_the_marks_of_the_parts_and_the_signs_out():
    assert ldc.layout(" C1^a   -0.12  H3^b") == ldc.layout(" C1    0.12  H3")


def test_the_shift_of_the_first_table_is_measured_from_the_ins_and_for_an_hfix_atom_from_the_origin_or_the_table():
    from types import SimpleNamespace
    ins = SimpleNamespace(atoms=[SimpleNamespace(site=tuple(SimpleNamespace(written=v) for v in xyz))
                                 for xyz in ((0.1, 0.2, 0.3), (0.0, 0.0, 0.0))])
    sites = [(0.11, 0.2, 0.3), (0.5, 0.5, 0.5)]
    # an atom with coordinates: the .ins; without: the origin (m = 4, 16 ...), or the table itself for the groups
    # that SHELXL places before it (m = 3, 8, 13, 14)
    assert hydrogen_listing.initial_site(ins, 0, 4, sites) == (0.1, 0.2, 0.3)
    assert hydrogen_listing.initial_site(ins, 1, 4, sites) == (0.0, 0.0, 0.0)
    assert hydrogen_listing.initial_site(ins, 1, 13, sites) == (0.5, 0.5, 0.5)
    assert hydrogen_listing.initial_site(ins, 1, 3, sites) == (0.5, 0.5, 0.5)


def test_with_more_2_and_no_restraint_the_summary_has_no_heading_and_with_more_3_it_is_the_heading_alone(tmp_path):
    import io
    from takanawa import job
    text = """TITL summary
CELL 0.71073 10 11 12 90 90 90
LATT -1
SFAC C N
UNIT 4 4
L.S. 0
MORE %d
C1 1 0.10 0.10 0.10 11 0.03
HKLF 4
END"""
    reflections = "".join("%4d%4d%4d%8.2f%8.2f\n" % (h, k, l, 100.0 + h * k, 5.0) for h, k, l in
                          ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1), (2, 1, 0)))
    found = {}
    for more in (2, 3):
        (tmp_path / ("m%d.ins" % more)).write_text(text % more, encoding="latin-1")
        (tmp_path / ("m%d.hkl" % more)).write_text(reflections + "   0   0   0    0.00    0.00   0\n", encoding="latin-1")
        job.run(str(tmp_path / ("m%d" % more)), threads=1, stream=io.StringIO())
        found[more] = (tmp_path / ("m%d.lst" % more)).read_text(encoding="latin-1")
    assert " Summary of restraints for " not in found[2]
    assert " Summary of restraints for " in found[3]


# ---- the line Floating origin restraints generated --------------------------------------------------------------

def polar_text(cycles=2, group="P1", more=None, cgls=False, fixed_atom=False, afix1=False):
    """The made-up structure of tests/shelxl/probe.py in P1, P2(1) or Pc, with the instructions asked for.
    afix1: the atom C1 in an AFIX 1 group (its site is not refined, its sign is free)."""
    import probe
    text = probe.ins_text(ls_cycles=cycles)
    symmetry = {"P1": "", "P21": "SYMM -X,0.5+Y,-Z\n", "PC": "SYMM X,-Y,0.5+Z\n"}[group]
    text = text.replace("LATT 1\nSYMM -X,0.5+Y,0.5-Z\n", "LATT -1\n" + symmetry)
    if cgls:
        text = text.replace("L.S. %d\n" % cycles, "CGLS %d\n" % cycles)
    if more is not None:
        text = text.replace("WGHT ", "MORE %d\nWGHT " % more, 1)
    if fixed_atom:
        text = text.replace("CO1 5 0.10000 0.20000 0.30000", "CO1 5 10.10000 10.20000 10.30000")
    if afix1:
        c1 = "C1 1 0.10000 0.20000 0.12000 11.0 0.035 0.030 0.033 0.001 0.007 0.002"
        text = text.replace(c1, "AFIX 1\n" + c1 + "\nAFIX 0")
    return text


@pytest.mark.parametrize("kwargs, expected", [
    ({}, True), ({"group": "P21"}, True), ({"more": 0}, True), ({"cycles": 1}, True),
    ({"cycles": 0}, False), ({"cgls": True}, False), ({"fixed_atom": True}, False)])
def test_the_line_comes_with_a_polar_space_group_a_cycle_the_full_matrix_and_no_atom_with_all_coordinates_fixed(
        kwargs, expected):
    from takanawa import listing_values
    assert listing_values.floating_origin(build.build(polar_text(**kwargs))) is expected


def test_no_line_in_a_space_group_with_an_inversion_centre_or_without_a_polar_axis():
    import probe
    from takanawa import listing_values
    assert listing_values.floating_origin(build.build(probe.ins_text(ls_cycles=2))) is False          # P2(1)/c
    assert listing_values.origin_directions(build.build(polar_text()).xray_structure.space_group()) == 3
    assert listing_values.origin_directions(build.build(polar_text(group="P21")).xray_structure.space_group()) == 1


def test_one_coordinate_fixed_does_not_end_the_floating_origin_but_all_three_do():
    from takanawa import listing_values
    one = polar_text().replace("CO1 5 0.10000 0.20000 0.30000", "CO1 5 10.10000 0.20000 0.30000")
    model = build.build(one)
    assert listing_values.fixes_origin(model.ins) is False
    assert listing_values.fixes_origin(build.build(polar_text(fixed_atom=True)).ins) is True


def written(tmp_path, name, **kwargs):
    import io
    import probe
    from takanawa import job
    ins = polar_text(**kwargs)
    (tmp_path / (name + ".ins")).write_text(ins, encoding="latin-1")
    (tmp_path / (name + ".hkl")).write_text(probe.hkl_text(ins), encoding="latin-1")
    stream = io.StringIO()
    job.run(str(tmp_path / name), threads=1, stream=stream)
    return (tmp_path / (name + ".lst")).read_text(encoding="latin-1"), stream.getvalue()


def blanks_around(text, line=listing.FLOATING_ORIGIN):
    lines = text.split("\n")
    k = lines.index(line)
    before = after = 0
    while not lines[k - 1 - before].strip():
        before += 1
    while not lines[k + 1 + after].strip():
        after += 1
    return before, after


def test_the_line_is_in_name_lst_only_with_two_blank_lines_before_it_and_three_after_it(tmp_path):
    text, terminal = written(tmp_path, "a")
    assert listing.FLOATING_ORIGIN not in terminal and blanks_around(text) == (2, 3)
    lines = text.split("\n")
    # the line of the first section that follows is the reflection data
    assert lines[lines.index(listing.FLOATING_ORIGIN) + 4].endswith("Reflections read, of which       0  rejected")
    # after the connectivity table (nothing of a Summary with the default MORE)
    assert any(line.startswith(" Covalent radii") for line in lines[:lines.index(listing.FLOATING_ORIGIN)])


def test_with_more_0_the_line_has_three_blank_lines_before_it_and_the_summary_comes_before_it_with_more_3(tmp_path):
    text, _ = written(tmp_path, "m0", more=0)
    assert blanks_around(text) == (3, 3)
    text, _ = written(tmp_path, "m3", more=3)
    lines = text.split("\n")
    assert blanks_around(text) == (2, 3)
    assert lines.index(listing.FLOATING_ORIGIN) > max(i for i, line in enumerate(lines) if line.startswith(" Summary of restraints for"))


def test_with_cgls_the_origin_rows_that_takanawa_keeps_without_counting_them_are_named(tmp_path):
    text, terminal = written(tmp_path, "w", cgls=True)
    assert listing.FLOATING_ORIGIN not in text
    assert terminal.count("Floating origin restraints: with CGLS SHELXL generates no origin-fixing restraint") == 1


@pytest.mark.parametrize("kwargs", [{"fixed_atom": True}, {"cgls": True, "fixed_atom": True}], ids=["L.S.", "CGLS"])
def test_with_an_atom_with_all_coordinates_fixed_takanawa_adds_and_counts_none_as_shelxl_does_nothing_is_named(
        tmp_path, kwargs):
    text, terminal = written(tmp_path, "w", **kwargs)
    assert listing.FLOATING_ORIGIN not in text and "Floating origin" not in terminal


def test_no_line_and_no_warning_without_a_cycle(tmp_path):
    text, terminal = written(tmp_path, "z", cycles=0)
    assert listing.FLOATING_ORIGIN not in text and "Floating origin" not in terminal


def test_the_reflection_data_leave_one_more_blank_line_after_the_line():
    from takanawa import listing_values, reflections
    report = reflections.Report(n_read=100, n_merged=100, index_range=(-5, 5, -6, 6, -7, 7), max_two_theta=41.5)
    assert [g for g, _ in listing_values.reflection_lines(report, 1.0)][:1] == [2]
    assert [g for g, _ in listing_values.reflection_lines(report, 1.0, floating=True)][:1] == [3]
    # MORE 0: the extra blank line of the echo of the instructions is in front of the line instead
    assert [g for g, _ in listing_values.reflection_lines(report, 0.0)][:1] == [3]
    assert [g for g, _ in listing_values.reflection_lines(report, 0.0, floating=True)][:1] == [3]
    counted = reflections.Report(n_read=100, n_merged=100, n_outside_shel=3, index_range=(-5, 5, -6, 6, -7, 7),
                                 max_two_theta=41.5)
    counted.n_outside_resolution = 3
    assert listing_values.reflection_lines(counted, 1.0)[0][0] == 1
    assert listing_values.reflection_lines(counted, 1.0, floating=True)[0][0] == 2


# ---- the forms that are written but not verified (D-116, 4) ------------------------------------------------------

def hydrogen_notes(head, atoms, previous=None):
    text = "TITL h\nCELL 0.71073 10 10 10 90 90 90\nLATT -1\nSFAC C H\nUNIT 4 4\n%s\n%s\nHKLF 4\nEND" % (head, atoms)
    model = build.build(text)
    from takanawa.shelx import connectivity
    graph = connectivity.build(model.ins, model.xray_structure)
    sites = tuple(tuple(s.site) for s in model.xray_structure.scatterers())
    lines, notes = hydrogen_listing.rows(model, graph, sites, previous and sites)
    return lines, notes, hydrogen_listing.unverified_notes(notes)


METHYL = "C0 1 0.0 0.40 0.30 11 0.03\nC1 1 0.10 0.30 0.30 11 0.03\nC2 1 0.25 0.30 0.30 11 0.03"
TRIGONAL = "C1 1 0.10 0.30 0.30 11 0.03\nC2 1 0.25 0.30 0.30 11 0.03\nC3 1 0.32 0.425 0.30 11 0.03"


def test_the_conformation_of_the_groups_that_agreed_in_part_is_named_once_with_the_m_that_are_there():
    _, _, texts = hydrogen_notes("HFIX 33 C2", METHYL)
    partly = [t for t in texts if "may differ from SHELXL's" in t]
    assert len(partly) == 1 and "m = 3 (the atoms agreed in 258 of 261 rows" in partly[0]
    # 8, 9, 13 and 14 agreed in every row: not named
    assert set(hydrogen_listing.AGREEMENT) == {1, 2, 3, 4, 16}
    lines, notes, texts = hydrogen_notes("HFIX 137 C2", METHYL)
    assert len(lines) == 3 and not [n for n in notes if n[1] == "partly"] and not any("may differ" in t for t in texts)


def test_the_shift_of_the_first_table_of_a_hydrogen_atom_with_no_coordinates_is_named_where_it_is_not_verified():
    # m = 4 from the origin (the rule found for 14 inputs), the second and third hydrogen atom of an AFIX 33 group
    _, _, texts = hydrogen_notes("HFIX 43 C2", TRIGONAL)
    assert sum("is measured from the origin (AFIX m = 4;" in t for t in texts) == 1
    lines, notes, texts = hydrogen_notes("HFIX 33 C2", METHYL)
    assert [n for n in notes if n[1] == "staggered"] == [(33, "staggered")] * 2          # the 2nd and the 3rd
    assert sum("the second and third hydrogen atom" in t for t in texts) == 1
    # a later table is measured from the one before: nothing to name
    _, notes, texts = hydrogen_notes("HFIX 33 C2", METHYL, previous=True)
    assert not [n for n in notes if n[1] in ("origin", "staggered")]


def test_a_negative_dfix_and_a_target_that_is_a_free_variable_are_named_in_the_summary():
    lines, warnings = block("DFIX -2.5 0.02 C1 C3")
    assert warnings == [restraint_summary.UNVERIFIED_FORM % restraint_summary.NEGATIVE_DFIX]
    assert lines[-1][1] == "    -2.5000  0.020   C1 - C3"      # the lower limit as a negative target
    model, ins = restrained("FVAR 1.0 0.7\nDFIX 21.5 0.02 C1 C2")
    lines, warnings = restraint_summary.summary(model, ins)
    assert warnings == [restraint_summary.UNVERIFIED_FORM % restraint_summary.FVAR_TARGET]
    assert any(line.startswith("     1.0500  0.020") for _, line in lines)      # 1.5 times FVAR 2
    _, warnings = block("DFIX 1.5 0.02 C1 C2")
    assert warnings == []


def test_with_exti_the_k_of_the_analysis_of_variance_is_named_once_and_without_it_not(tmp_path):
    import io
    import probe
    from takanawa import job
    # the made-up structure without its disordered water (EXTI with free variables is not supported)
    ins = "".join(line + "\n" for line in probe.ins_text(ls_cycles=2).split("\n")
                  if not line.startswith(("O2A", "O2B", "PART"))).replace("FVAR 1.0 0.6", "FVAR 1.0")
    found = {}
    for name, text in (("e", ins.replace("WGHT ", "EXTI 0.002\nWGHT ", 1)), ("n", ins)):
        (tmp_path / (name + ".ins")).write_text(text, encoding="latin-1")
        (tmp_path / (name + ".hkl")).write_text(probe.hkl_text(ins), encoding="latin-1")
        stream = io.StringIO()
        job.run(str(tmp_path / name), threads=1, stream=stream)
        found[name] = (stream.getvalue(), (tmp_path / (name + ".lst")).read_text(encoding="latin-1"))
    assert found["e"][0].count(variance.EXTI_WARNING) == 1 and found["e"][1].count(variance.EXTI_WARNING) == 1
    assert variance.EXTI_WARNING not in found["n"][0]
