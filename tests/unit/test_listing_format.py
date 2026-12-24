"""The format sections of step L-6a (docs/findings/listing-format.md): the lines of the listing
module, the blank lines of the Listing, the values of listing_values, and a run of takanawa on a
made-up structure.  The expected lines are short examples from shelxl 2025/1 output."""

import io

import pytest

import probe
from takanawa import fcf, job, listing, listing_values
from takanawa.shelx import build, insfile


# ---- the frames and the command line -------------------------------------------------------------

def test_start_frame_has_shelxls_shape_and_none_of_its_text():
    frame = listing.start_frame("t", "01:25:06 on 03-Nov-2026", "0.0.1")
    assert [len(line) for line in frame] == [68] * 5
    assert frame[0] == frame[4] == " " + "+" * 67
    assert frame[3] == " +  t                          started at 01:25:06 on 03-Nov-2026  +"
    text = "\n".join(frame)
    assert "takanawa" in text and "Version 0.0.1" in text
    for word in ("SHELXL -", "Sheldrick", "Copyright", "MULTI-CPU"):
        assert word not in text


def test_a_long_name_is_cut_in_the_frames():
    # shelxl cuts the name at 25 characters in the start frame and at 13 in the end frame
    name = "abcdefghij_klmnopqrstuv_wxyz_12345"
    assert listing.start_frame(name, "10:29:17 on 16-Nov-2026", "0.0.1")[3] == (
        " +  abcdefghij_klmnopqrstuv_w  started at 10:29:17 on 16-Nov-2026  +")
    assert listing.end_frame(name, "10:29:17", 0.0)[1] == (
        " +  abcdefghij_kl finished at 10:29:17   Total elapsed time:      0.00 secs  +")


def test_end_frame_is_77_wide():
    frame = listing.end_frame("t", "01:25:06", 0.0)
    assert frame[1] == " +  t             finished at 01:25:06   Total elapsed time:      0.00 secs  +"
    assert [len(line) for line in frame] == [78] * 3
    assert frame[0] == frame[2] == " " + "+" * 77


@pytest.mark.parametrize("flags, threads, expected", [
    ({}, 1, " Command line parameters: t -a50000 -b3000 -c624 -g0 -m0 -t1"),
    (None, 8, " Command line parameters: t -a50000 -b3000 -c624 -g0 -m0 -t8"),
    # the flags in shelxl's order whatever order they were given in; -a1000 is shown as -a50000
    ({"b": 4000, "a": 1000, "t": 1}, 1, " Command line parameters: t -a50000 -b4000 -c624 -g0 -m0 -t1"),
    ({"a": 60000, "b": 2000, "c": 1000, "t": 3}, 3,
     " Command line parameters: t -a60000 -b2000 -c1000 -g0 -m0 -t3"),
])
def test_command_line(flags, threads, expected):
    assert listing.command_line("t", flags, threads) == expected


# ---- the lines of the sections -----------------------------------------------------------------

@pytest.mark.parametrize("got, expected", [
    (listing.unique_reflections(4816, 0), "     4816  Unique reflections, of which       0  suppressed"),
    (listing.unique_reflections(351, 12), "      351  Unique reflections, of which      12  suppressed"),
    (listing.occupancy_sum(10.0, 2.0),
     " Occupancy sum of asymmetric unit =    10.00 for non-hydrogen and     2.00 for H and D atoms"),
    (listing.occupancy_sum(123.9, 65.6),
     " Occupancy sum of asymmetric unit =   123.90 for non-hydrogen and    65.60 for H and D atoms"),
    (listing.weight_line(0.0157, 0.4),
     " Weight = 1 / [ sigma^2(Fo^2) + ( 0.0157 * P )^2 +   0.40 * P ]   where  P = ( Max ( Fo^2, 0 ) + 2 * Fc^2 ) / 3"),
    (listing.weight_line(0.0226, 31.7),
     " Weight = 1 / [ sigma^2(Fo^2) + ( 0.0226 * P )^2 +  31.70 * P ]   where  P = ( Max ( Fo^2, 0 ) + 2 * Fc^2 ) / 3"),
    (listing.weight_line(0.1, 0.0),
     " Weight = 1 / [ sigma^2(Fo^2) + ( 0.1000 * P )^2 +   0.00 * P ]   where  P = ( Max ( Fo^2, 0 ) + 2 * Fc^2 ) / 3"),
    (listing.recommended_weights(0.0157, 0.4005), " Recommended weighting scheme:  WGHT    0.0157    0.4005"),
    (listing.recommended_weights(0.2, 12.3456), " Recommended weighting scheme:  WGHT    0.2000   12.3456"),
    (listing.final_structure_heading("Uppu42 in P2(1)/c"),
     " Final Structure Factor Calculation for  Uppu42 in P2(1)/c" + " " * 58),
    (listing.principal_header(), " Principal mean square atomic displacements U"),
    (listing.WORST_HEADING, " Most Disagreeable Reflections (* if suppressed or used for Rfree)."),
    (listing.shift_max(0.0, "C1", -0.0, "C5"),
     " Max. shift = 0.000 A for C1        Max. dU =-0.000 for C5         "),
    (listing.shift_mean_max(0.03, -0.528, "y", "C1"),
     " Mean shift/esd =   0.030  Maximum =    -0.528 for   y  C1       "),
])
def test_section_lines(got, expected):
    assert got == expected


def test_shift_lines_have_the_widths_of_shelxls():
    assert len(listing.shift_max(0.0, "C1", -0.0, "C5")) == 67
    assert len(listing.shift_max(0.0, "C1", -0.0, "C5", clock=True)) == 78
    assert len(listing.shift_mean_max(0.03, -0.528, "y", "C1")) == 65
    assert len(listing.shift_mean_max(0.03, -0.528, "y", "C1", clock="01:25:06")) == 78
    # a long name is not cut
    assert len(listing.shift_mean_max(0.03, -0.528, "U11", "Cl1_1^a_$12")) > 65


@pytest.mark.parametrize("temperature, expected", [
    (-173.0, " d(X-H) =  1.00  0.99  0.98  0.95  0.88  0.91  1.12  0.84  0.95  0.88  0.95"),
    (-73.2, " d(X-H) =  1.00  0.99  0.98  0.95  0.88  0.91  1.12  0.84  0.95  0.88  0.95"),
    (-50.0, " d(X-H) =  0.99  0.98  0.97  0.94  0.87  0.90  1.11  0.83  0.94  0.87  0.94"),
    (0.0, " d(X-H) =  0.98  0.97  0.96  0.93  0.86  0.89  1.10  0.82  0.93  0.86  0.93"),
    (20.0, " d(X-H) =  0.98  0.97  0.96  0.93  0.86  0.89  1.10  0.82  0.93  0.86  0.93"),
])
def test_xh_distances_follow_the_riding_groups(temperature, expected):
    distances = listing_values.xh_default_distances(temperature)
    lines = listing.xh_distances(temperature, distances)
    assert lines[0] == " Default effective X-H and X-D distances for T = %6.1fC " % temperature
    assert lines[1] == " AFIX m =    1     2     3     4   4[N]  3[N]  15[B]  8[O]   9   9[N]   16"
    assert lines[2] == expected


def test_xh_steps_are_at_minus_20_and_minus_70():
    assert listing_values.xh_default_distances(-19.9)[0] == pytest.approx(0.98)
    assert listing_values.xh_default_distances(-20.1)[0] == pytest.approx(0.99)
    assert listing_values.xh_default_distances(-69.9)[0] == pytest.approx(0.99)
    assert listing_values.xh_default_distances(-70.1)[0] == pytest.approx(1.00)


def test_unit_cell_contents_rows():
    assert listing.unit_cell_contents([("C", 20, 20), ("Cl", 12, 12), ("Zn", 24, 24)]) == [
        " C        20.00     20.00", " CL       12.00     12.00", " ZN       24.00     24.00"]
    assert listing.unit_cell_contents([("C", 327.6, 327.6)]) == [" C       327.60    327.60"]
    assert listing.UNIT_CELL_CONTENTS_HEADING == " Unit-cell contents from UNIT instruction and atom list resp."


def test_time_profile_has_the_thirty_rows_in_shelxls_order():
    lines = listing.time_profile({"Fit rigid groups": 0.5, "Fourier summations": 12.345})
    assert lines[:3] == [" Time profile in seconds", " -----------------------", ""]
    assert len(lines) == 33
    assert lines[3] == "      0.00: Read and process instructions"
    assert lines[4] == "      0.50: Fit rigid groups"
    assert lines[-1] == "      0.00: Analyse peaklist"
    assert lines[3 + listing.TIME_PROFILE_ROWS.index("Fourier summations")] == "     12.35: Fourier summations"
    assert len(listing.TIME_PROFILE_ROWS) == 30


# ---- the blank lines of the listing --------------------------------------------------------------

def written(tmp_path, actions):
    out = job.Listing(tmp_path / "t.lst", io.StringIO())
    actions(out)
    out.close()
    return (tmp_path / "t.lst").read_text().split("\n")


def test_gap_sets_the_blank_lines_before_the_next_line(tmp_path):
    def actions(out):
        out.lst_only("a")
        out.gap(2)
        out.lst_only("b")
        out.lst_only()
        out.lst_only()
        out.gap(1)          # replaces the two blank lines of the table above
        out.lst_only("c")
        out.gap(3)          # at the end of the file: nothing is written
    assert written(tmp_path, actions) == ["a", "", "", "b", "", "c", ""]


def test_blank_lines_without_a_gap_are_written_before_the_next_line(tmp_path):
    def actions(out):
        out.lst_only("a")
        out.lst_only()
        out.lst_only()
        out.lst_only("b")
    assert written(tmp_path, actions) == ["a", "", "", "b", ""]


def test_a_warning_stays_with_the_line_before_it(tmp_path):
    def actions(out):
        out.lst_only("heading")
        out.gap(2)
        out.stars("takanawa only")
        out.lst_only("next heading")
    # the blank lines are between the warning and the next heading, as SHELXL's are before it
    assert written(tmp_path, actions) == ["heading", " ** takanawa only **", "", "", "next heading", ""]


# ---- the values that follow from the model --------------------------------------------------------

def test_more_level():
    from takanawa.shelx import insfile
    base = probe.ins_text(ls_cycles=0)
    assert listing_values.more_level(insfile.read(base)) == 1.0
    assert listing_values.more_level(insfile.read(base.replace("HKLF 4", "MORE 0\nHKLF 4"))) == 0.0
    assert listing_values.more_level(insfile.read(base.replace("HKLF 4", "MORE 3\nMORE 2\nHKLF 4"))) == 2.0
    # an instruction after HKLF is not read
    assert listing_values.more_level(insfile.read(base.replace("END", "MORE 3\nEND"))) == 1.0


def test_riding_hydrogens_make_the_table_of_xh_distances():
    model = build.build(probe.ins_text(ls_cycles=0))
    assert listing_values.makes_hydrogens(model)
    plain = probe.ins_text(ls_cycles=0).replace("AFIX 137", "AFIX 0")
    assert not listing_values.makes_hydrogens(build.build(plain))


SPECIAL = ("SFAC C H N O CO D", "UNIT 12 12 4 8 4 4")


def special_ins(extra, mid="", part=""):
    base = probe.ins_text(ls_cycles=0).replace("SFAC C H N O CO", SPECIAL[0]).replace("UNIT 12 12 4 8 4", SPECIAL[1])
    return base.replace("HKLF 4", extra + "\nHKLF 4")


def test_cell_contents_and_occupancy_sum_of_special_positions_and_deuterium():
    # as in shelxl: an inversion centre with the default occupancy counts its share, one with the occupancy
    # written out counts it, D counts with H, the water of the free variable 0.6 + 0.4
    text = special_ins("\n".join([
        "C9 1 0.00000 0.00000 0.00000 11.0 0.03", "C10 1 0.50000 0.00000 0.00000 10.5 0.03",
        "D1 6 0.70000 0.70000 0.20000 11.0 0.03", "H9 2 0.80000 0.10000 0.70000 10.5 0.03"]))
    model = build.build(text)
    rows = listing_values.unit_cell_rows(model)
    assert [(label, round(atoms, 2)) for label, _, atoms in rows] == [
        ("C", 16.0), ("H", 14.0), ("N", 4.0), ("O", 8.0), ("CO", 4.0), ("D", 4.0)]
    assert [unit for _, unit, _ in rows] == [12, 12, 4, 8, 4, 4]
    heavy, light = listing_values.occupancy_sums(model, model.ins.fvar)
    assert (round(heavy, 2), round(light, 2)) == (8.0, 4.5)
    near, other, negative = listing_values.special_position_counts(model)
    assert (near, other, negative) == ([], [], [])      # an inversion centre: the form seen in shelxl's listing


def test_free_variables_at_their_refined_values_give_the_occupancy_sum():
    model = build.build(probe.ins_text(ls_cycles=0))
    assert listing_values.occupancy_sums(model, [1.0, 0.6]) == pytest.approx((7.0, 3.0))
    assert listing_values.occupancy_sums(model, [1.0, 0.5]) == pytest.approx((7.0, 3.0))   # 0.5 + 0.5
    assert listing_values.occupancy_sums(model, [1.0, 0.7])[0] == pytest.approx(7.0)


def test_special_positions_that_were_not_seen_are_named():
    # an atom 0.1 A from an inversion centre (the model puts it on the centre), and the default
    # occupancy on a two-fold axis
    text = special_ins("C9 1 0.01000 0.00000 0.00000 11.0 0.03")
    assert listing_values.special_position_counts(build.build(text))[0] == ["C9"]
    axis = probe.npd_axis_ins_text(ls_cycles=0).replace("10.5 ", "11.0 ")
    near, other, negative = listing_values.special_position_counts(build.build(axis))
    assert near == [] and other == ["SP1", "SP2", "SP3", "SP4", "SP5"] and negative == []
    # with the occupancy written out nothing is named
    written = probe.npd_axis_ins_text(ls_cycles=0)
    assert listing_values.special_position_counts(build.build(written)) == ([], [], [])


def test_a_negative_part_on_a_special_position_is_named_unless_it_is_on_a_two_fold_axis():
    # a PART -1 atom of the default occupancy exactly on a two-fold axis is the form seen in three
    # listings (not named); on an inversion centre it is not seen, and it is named
    on_axis = probe.npd_axis_ins_text(ls_cycles=0).replace("10.5 ", "11.0 ")
    negative_axis = on_axis.replace("SP1 1", "PART -1\nSP1 1").replace("SP2 1", "PART 0\nSP2 1")
    near, other, negative = listing_values.special_position_counts(build.build(negative_axis))
    assert (near, other, negative) == ([], ["SP2", "SP3", "SP4", "SP5"], [])
    text = special_ins("PART -1\nC9 1 0.00000 0.00000 0.00000 11.0 0.03\nPART 0")
    assert listing_values.special_position_counts(build.build(text)) == ([], [], ["C9"])


def test_an_atom_of_a_negative_part_counts_its_occupancy_on_a_special_position():
    # shelxl counts a PART -1 atom of the default occupancy on a two-fold axis as a general position
    # (its sof 1 times the 4 positions of the cell), a PART 0 one as its share of the cell (2)
    text = probe.npd_axis_ins_text(ls_cycles=0)
    line = "SP1 1 0.00000 0.31000 0.00000 10.5"
    plain = text.replace(line, "SP1 1 0.00000 0.31000 0.00000 11.0")
    negative = plain.replace("SP1 1", "PART -1\nSP1 1").replace("SP2 1", "PART 0\nSP2 1")

    def contents(source):
        model = build.build(source)
        return fcf.atom_contents(model.ins, model.xray_structure)[0]
    assert contents(negative) - contents(plain) == 2.0


def test_restraint_only_equivalents_are_found():
    base = probe.ins_text(ls_cycles=0)
    text = base.replace("FVAR 1.0 0.6", "EQIV $1 -x+1, -y+1, -z\nDFIX 2.5 0.02 C1 C2_$1\nFVAR 1.0 0.6")
    model = build.build(text)
    assert listing_values.restraint_operations(model.ins) == {"-x+1,-y+1,-z"}
    assert listing_values.restraint_operations(build.build(base).ins) == set()


# ---- a run ----------------------------------------------------------------------------------------

def run_text(tmp_path, ins, hkl_ins, name="t"):
    (tmp_path / (name + ".ins")).write_text(ins)
    (tmp_path / (name + ".hkl")).write_text(probe.hkl_text(hkl_ins))
    stream = io.StringIO()
    import os
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        assert job.run(name, threads=1, stream=stream, flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    return (tmp_path / (name + ".lst")).read_text().splitlines(), stream.getvalue().splitlines()


def heading_blanks(lines, prefix):
    """(blank lines before, blank lines after) of the first line that starts with prefix; the ' GPU: ' line of `--gpu`
    (`TAKANAWA_GPU=always` runs the suite with it) is no line here: it takes one of the blank lines of the heading."""
    lines = [line for line in lines if not line.startswith(" GPU: ")]
    k = next(i for i, line in enumerate(lines) if line.startswith(prefix))
    before = 0
    while not lines[k - 1 - before].strip():
        before += 1
    after = 0
    while not lines[k + 1 + after].strip():
        after += 1
    return before, after


def test_a_run_writes_the_format_sections_with_shelxls_blank_lines(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    lst, out = run_text(tmp_path, base, base)
    # the start: a blank line, the frame, the command line, the running line
    assert lst[0] == "" and lst[1] == " " + "+" * 67
    assert lst[7] == " Command line parameters: t -a50000 -b3000 -c624 -g0 -m0 -t1"
    assert out[0] == "" and out[1] == lst[1]
    assert out[7] == lst[7]
    # shelxl's blank lines before and after the headings
    expected = {
        " Command line parameters": (1, 1), " Running": (1, 1), " Covalent radii": (3, 0),
        " Default effective X-H": (2, 0), " Least-squares cycle   1": (2, 1),
        " Weight = ": (1, 2), " Final Structure Factor": (3, 1), " Occupancy sum": (1, 3),
        " Principal mean square": (3, 1), " Recommended weighting": (2, 2),
        " Most Disagreeable": (2, 0), " Time profile": (2, 0),
    }
    for prefix, blanks in expected.items():
        assert heading_blanks(lst, prefix) == blanks, prefix
    # the Most Disagreeable table follows its heading at once (shelxl's paragraph is not written)
    k = next(i for i, line in enumerate(lst) if line.startswith(" Most Disagreeable"))
    assert lst[k + 1] == listing.WORST_HEADER
    # the frame at the end, three lines, the last two blank lines after the time profile
    assert lst[-3] == " " + "+" * 77 and lst[-1] == " " + "+" * 77
    assert "finished at" in lst[-2]
    # no text of the paragraphs that shelxl writes
    text = "\n".join(lst) + "\n".join(out)
    for phrase in ("Please cite", "sets the approximate maximum", "Error/esd is calculated", "Note that these distances"):
        assert phrase not in text


def test_more0_run_writes_no_connectivity_principal_values_or_worst_table(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    lst, out = run_text(tmp_path, base.replace("HKLF 4", "MORE 0\nHKLF 4"), base)
    text = "\n".join(lst)
    # the headings are not written (the warning on MORE 0 names the sections it leaves out in its text)
    for heading in ("Covalent radii", "Principal mean square", "Most Disagreeable", "Default effective X-H",
                    "Least-squares cycle"):
        assert not any(line.strip().startswith(heading) for line in lst), heading
    for heading in ("Command line parameters", "Occupancy sum", "Recommended weighting", "Time profile",
                    "Final Structure Factor"):
        assert heading in text
    assert heading_blanks(lst, " Final Structure Factor") == (2, 1)


def test_run_with_more2_writes_the_contents_of_the_cell_once(tmp_path):
    base = probe.ins_text(ls_cycles=1)
    lst, _ = run_text(tmp_path, base.replace("HKLF 4", "MORE 2\nHKLF 4"), base)
    k = [i for i, line in enumerate(lst) if line.startswith(" Unit-cell contents")]
    assert len(k) == 1
    assert lst[k[0] + 2:k[0] + 7] == [" C        12.00     12.00", " H        12.00     12.00",
                                      " N         4.00      4.00", " O         8.00      8.00",
                                      " CO        4.00      4.00"]
    assert heading_blanks(lst, " Unit-cell contents") == (2, 1)
    # UNIT 12 12 4 8 4 agrees with the atoms: no warning
    assert not any("do not agree" in line for line in lst)


def test_the_contents_of_the_cell_with_a_warning_come_after_it(tmp_path):
    base = probe.ins_text(ls_cycles=1)
    lst, out = run_text(tmp_path, base.replace("UNIT 12 12 4 8 4", "UNIT 12 12 4 8 5"), base)
    k = next(i for i, line in enumerate(lst) if "do not agree" in line)
    assert lst[k - 2:k] == ["", ""] and lst[k + 1:k + 3] == ["", ""]
    assert lst[k + 3] == listing.UNIT_CELL_CONTENTS_HEADING
    # the warning is in name.lst only
    assert not any("do not agree" in line for line in out)


def test_the_time_profile_measures_what_takanawa_measures(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    lst, _ = run_text(tmp_path, base, base)
    k = next(i for i, line in enumerate(lst) if line.startswith(" Time profile"))
    rows = lst[k + 3:k + 33]
    assert [row.split(": ", 1)[1] for row in rows] == list(listing.TIME_PROFILE_ROWS)
    seconds = {row.split(": ", 1)[1]: float(row.split(": ", 1)[0]) for row in rows}
    # the two rows that takanawa measures in the cycles (the set-up and the solution) take some time
    assert seconds["Structure factors and derivatives"] + seconds["Solve l.s. equations"] > 0
    assert seconds["Analyse peaklist"] == 0.0 and seconds["Peaksearch"] == 0.0


def test_a_failure_of_a_model_section_does_not_stop_the_run(tmp_path, monkeypatch):
    def broken(temperature):
        raise KeyError("no distance")
    monkeypatch.setattr(listing_values, "xh_default_distances", broken)
    base = probe.ins_text(ls_cycles=1)
    lst, out = run_text(tmp_path, base, base)
    assert any(line == " ** Default effective X-H distances: KeyError: 'no distance' **" for line in lst)
    assert any(line.startswith(" Final Structure Factor") for line in lst)
    assert any(line.startswith(" Time profile") for line in lst)


@pytest.mark.parametrize("name", ["special_position_counts", "xh_default_distances"])
def test_the_contents_warning_is_written_when_a_section_before_it_fails(tmp_path, monkeypatch, name):
    def broken(*args, **kwargs):
        raise KeyError("no value")
    monkeypatch.setattr(listing_values, name, broken)
    base = probe.ins_text(ls_cycles=1)
    lst, _ = run_text(tmp_path, base.replace("UNIT 12 12 4 8 4", "UNIT 12 12 4 8 5"), base)
    # the warning stays where shelxl writes it, before the contents of the cell, and the failed
    # section is named in its place
    k = next(i for i, line in enumerate(lst) if "do not agree" in line)
    assert lst[k - 2:k] == ["", ""] and lst[k + 1:k + 3] == ["", ""]
    assert lst[k + 3] == listing.UNIT_CELL_CONTENTS_HEADING
    assert any(line.endswith(": KeyError: 'no value' **") for line in lst)


def test_a_more_without_a_number_is_named_and_the_contents_are_still_written(tmp_path):
    base = probe.ins_text(ls_cycles=1)
    text = base.replace("HKLF 4", "MORE\nHKLF 4").replace("UNIT 12 12 4 8 4", "UNIT 12 12 4 8 5")
    lst, _ = run_text(tmp_path, text, base)
    assert any("MORE without a number is taken as MORE 0 (not verified)" in line for line in lst)
    assert any("Unit-cell contents written for MORE 0 " in line for line in lst)
    assert listing.UNIT_CELL_CONTENTS_HEADING in lst
    assert not any("IndexError" in line for line in lst)


def test_the_more_named_by_the_contents_warning_is_the_one_in_effect(tmp_path):
    # a MORE after HKLF is not read, so the warning names the MORE before HKLF (0), not the last one
    base = probe.ins_text(ls_cycles=1)
    text = (base.replace("HKLF 4", "MORE 0\nHKLF 4").replace("END", "MORE 2.5\nEND")
            .replace("UNIT 12 12 4 8 4", "UNIT 12 12 4 8 5"))
    lst, _ = run_text(tmp_path, text, base)
    assert any("Unit-cell contents written for MORE 0 " in line for line in lst)
    assert not any("written for MORE 2.5" in line for line in lst)


def test_restraint_operations_warns_when_a_restraint_cannot_be_read(monkeypatch):
    from takanawa.shelx import restraints
    model = build.build(probe.ins_text(ls_cycles=0))

    def broken(*args, **kwargs):
        raise ValueError("bad restraint")
    monkeypatch.setattr(restraints, "Resolver", broken)
    warnings = []
    assert listing_values.restraint_operations(model.ins, warn=warnings.append) == set()
    assert warnings == ["Warning: the legend of the equivalent atoms may be incomplete (ValueError: bad restraint)"]


def test_a_legend_of_equivalents_written_for_more0_is_named(tmp_path):
    base = probe.ins_text(ls_cycles=0)
    text = (base.replace("FVAR 1.0 0.6", "EQIV $1 -x+1, -y+1, -z\nDFIX 2.5 0.02 C1 C2_$1\nFVAR 1.0 0.6")
            .replace("HKLF 4", "MORE 0\nHKLF 4"))
    lst, _ = run_text(tmp_path, text, base)
    assert any("legend of the equivalent atoms written for MORE 0" in line for line in lst)
    assert any(line.strip() == "$1   -x+1, -y+1, -z" for line in lst)
