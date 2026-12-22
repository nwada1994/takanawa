"""takanawa against shelxl with the ACTA left in the .ins (spec §5; docs/findings/acta.md).

ACTA is read as shelxl reads it and no longer stops takanawa: shelxl, with an ACTA before HKLF, writes the CIF and also
works as if `BOND`, `FMAP 2` (where there is no FMAP) and `LIST 4` (where there is no LIST) were in the .ins, counts the
second column of `Reflection statistics` at the d of the ACTA's full data, writes `Cell contents from UNIT ...` on the
terminal too, and stops with a text of its own for CGLS, L.S. 0 and an FMAP of another code than 2 (and for a bad number).
takanawa does all of it but the CIF, and gives one warning that it writes none.

The comparison is the one the sections of name.lst have each in their own tests, run on one input: the layout of the
listing (listing_format_check), the reflection sections, the BOND table, the highest peak, the deepest hole and the Q peaks,
the .fcf (LIST 4 without a LIST), the lines of the terminal and the ACTA line of the .res.  The inputs are the deposits of
tests/data/cod with every instruction that ACTA implies taken out, and the ACTA put in (the normal ones), or with their own
instructions and the ACTA left in.  Two of the tests are the normal ones (the first of the structures: ACTA alone); the others are
slow.  Runs shelxl only where it is installed.
"""

import io
import re
from pathlib import Path

import pytest

from takanawa import job
from takanawa.dev import (cifref, compare, fcf_check, listing_format_check as lfc,
                          listing_geometry_check as lgc, listing_reflections_check as lrc, shelxl)
from takanawa.shelx import insfile

import probe

COD = Path(__file__).parents[1] / "data" / "cod"

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# what ACTA implies (and the instructions that only write tables or the .res), taken out of a deposit before ACTA is put in
IMPLIED = {"ACTA", "BOND", "CONF", "HTAB", "MPLA", "RTAB", "LIST", "FMAP", "PLAN", "GRID", "WPDB", "SIZE"}
STARS = re.compile(r"^ \*\* (.*) \*\*\s*$")
# the lines takanawa gives for what shelxl has no line for (the notes of the input, the forms not compared)
OWN = ("Warning:", "no DISP for")


def cod_path(cod):
    for path in (COD / (cod + ".cif"), *COD.glob("*/" + cod + ".cif")):
        if path.exists():
            return path
    raise FileNotFoundError(cod)


def deposit_input(cod, add=(), cycles=3, keep=False):
    """(.ins, .hkl) of a deposit: with its own instructions (`keep`), or with those that ACTA implies taken out and the lines
    of `add` put in (`ACTA` among them)."""
    d = cifref.read_deposit(cod_path(cod))
    drop = {"ACTA"} if keep else IMPLIED
    # (ACTA kept: the deposit's own ACTA stays in its .res; drop is nothing)
    ins = shelxl.edited(d.res_text, drop=() if keep else drop, ls_cycles=cycles, add=list(add))
    return ins, d.hkl_text


def run_both(tmp_path, ins, hkl, name="x"):
    """shelxl and takanawa on the input, started as `shelxl name -t1` is (listing_format_check.run_both), with the f' and f''
    that shelxl uses given to both: {program: (terminal, name.lst), program + "_fcf": the .fcf}."""
    have = {k.upper() for k in insfile.read(ins).disp}
    if any(el.upper() not in have for el in insfile.read(ins).sfac):
        ins = shelxl.with_disp(ins, compare.learn_disp(ins, hkl, tmp_path / "disp", name, mem="2g"))
    out = lfc.run_both(ins, hkl, tmp_path, name)
    for program in ("shelxl", "takanawa"):
        fcf_path = tmp_path / program / (name + ".fcf")
        out[program + "_fcf"] = fcf_path.read_text(encoding="latin-1") if fcf_path.exists() else ""
    return out


def stars(text):
    return [m.group(1) for m in (STARS.match(line) for line in text.split("\n")) if m]


def bond_section(listing):
    """The table of the bond lengths and angles of a listing: from its heading to the line before the next table (the
    tables of the geometry of listing_geometry_check) or the Fourier part."""
    lines = listing.split("\n")
    start = next((k for k, line in enumerate(lines) if line.startswith(" Bond lengths and angles")), None)
    if start is None:
        return None
    end = next((k for k in range(start + 1, len(lines))
                if re.match(lgc.ENDS, lines[k]) or any(re.match(rx, lines[k]) for _, rx in lgc.HEADINGS)), len(lines))
    body = [line for line in lines[start:end] if not line.startswith(" ** Warning")]
    while body and not body[-1].strip():
        body.pop()
    return body


def blocks(table):
    """{atom: [the rows of its block]} of a BOND table (a block begins with ` C1 -   Distance   Angles`)."""
    out, current = {}, None
    for line in table:
        m = re.match(r" (\S+) -\s+Distance", line)
        if m:
            current = out.setdefault(m.group(1), [])
        elif current is not None and line.strip():
            current.append(line)
    return out


def bond_differences(shelxl_lst, takanawa_lst):
    """The differences of the two BOND tables: the form (every line with its digits as '#') and the values, within 0.05 of
    shelxl's su and the rounding of the last digit (listing_geometry_check's criteria).  Where takanawa names the order of
    the bonds of equal length or the numbering of the operators as not verified (a warning of its own), the order of the
    rows is not compared: the distances of each block are, in the order of their size."""
    a, b = bond_section(shelxl_lst), bond_section(takanawa_lst)
    if a is None or b is None:
        return [] if a is None and b is None else ["BOND table: shelxl %s, takanawa %s" % (a is not None, b is not None)]
    out = []
    unordered = ("equal-distance order not verified" in takanawa_lst
                 or "symmetry operator numbering not verified" in takanawa_lst)
    if unordered:
        left, right = blocks(a), blocks(b)
        if sorted(left) != sorted(right):
            return ["BOND atoms: %s / %s" % (sorted(left)[:4], sorted(right)[:4])]
        for atom in left:
            if len(left[atom]) != len(right[atom]):
                out.append("BOND %s: %d rows / %d" % (atom, len(left[atom]), len(right[atom])))
                continue
            first = lambda rows: sorted(lgc.tokens(row)[0] for row in rows if lgc.tokens(row))
            for (v1, s1, d1), (v2, s2, d2) in zip(first(left[atom]), first(right[atom])):
                if abs(v1 - v2) > lgc._tolerance(v1, s1, d1):
                    out.append("BOND %s distance %s / %s" % (atom, v1, v2))
        return out[:6]
    if len(a) != len(b):
        out.append("BOND table: %d lines / %d lines" % (len(a), len(b)))
    for x, y in zip(a, b):
        if lgc.layout(x) != lgc.layout(y):
            out.append("BOND form: %r / %r" % (x, y))
            continue
        for (v1, s1, d1), (v2, s2, d2) in zip(lgc.tokens(x), lgc.tokens(y)):
            if abs(v1 - v2) > lgc._tolerance(v1, s1, d1):
                out.append("BOND value: %r / %r" % (x, y))
                break
    return out[:6]


def peak_lines(text):
    """(the highest peak, the deepest hole) lines of the terminal."""
    return [line for line in text.split("\n") if line.startswith((" Highest peak", " Deepest hole"))]


def res_lines(path, prefix):
    return [line for line in path.read_text(encoding="latin-1").split("\n") if line.upper().startswith(prefix)]


def problems(tmp_path, out, name="x", fcf=True):
    """What differs between shelxl and takanawa in the outputs of the run `out` (listing_check.run_both): [] when
    they agree."""
    s_out, s_lst = out["shelxl"]
    t_out, t_lst = out["takanawa"]
    found = []
    report = lfc.check(s_out, s_lst, t_out, t_lst, name)
    found += ["format: %s: %s | %s" % (p.kind, p.shelxl[:100], p.takanawa[:100]) for p in report.failures]
    found += ["reflections: " + line for line in lrc.differences(s_lst, t_lst)[:8]]
    found += bond_differences(s_lst, t_lst)
    # the terminal: every ' ** ... ** ' line of shelxl is takanawa's too, and the highest peak and deepest hole stand
    # in the same form with heights within 0.05 (their own comparison is test_fourier_compare)
    t_stars = stars(t_out)
    # (the advice about EXTI and SWAT is a line of shelxl's that takanawa gives as a warning of its own: its condition is
    # not known)
    found += ["terminal: no %r in takanawa's" % line for line in stars(s_out)
              if line not in t_stars and not line.startswith("Extinction (EXTI)")]
    for x, y in zip(peak_lines(s_out), peak_lines(t_out)):
        if lgc.layout(x) != lgc.layout(y):
            found.append("terminal peak: %r / %r" % (x, y))
    if len(peak_lines(s_out)) != len(peak_lines(t_out)):
        found.append("terminal: %d peak lines / %d" % (len(peak_lines(s_out)), len(peak_lines(t_out))))
    # the .res: the ACTA lines as the input has them, and as many Q peaks
    s_res, t_res = (tmp_path / program / (name + ".res") for program in ("shelxl", "takanawa"))
    if res_lines(s_res, "ACTA") != res_lines(t_res, "ACTA"):
        found.append(".res ACTA: %s / %s" % (res_lines(s_res, "ACTA"), res_lines(t_res, "ACTA")))
    if len(res_lines(s_res, "Q")) != len(res_lines(t_res, "Q")):
        found.append(".res: %d Q peaks / %d" % (len(res_lines(s_res, "Q")), len(res_lines(t_res, "Q"))))
    if fcf:
        # (a few cycles from the deposit's model leave Fc^2 a few hundredths of a sigma apart where the programs differ
        # in the last digits of a parameter, and so Fo^2 (scaled by the last K): judged at 0.5 sigma; the header, the list code and the order are exact)
        rep = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name)
        if rep.header or not rep.same_reflections or rep.fc2_beyond_max > 0.5 or rep.fo2_beyond_max > 0.5 or rep.sigma_over:
            found.append(".fcf: " + fcf_check.format_report(rep).replace("\n", " | "))
    return found


# ---- inputs where ACTA stands for BOND, FMAP 2 and LIST 4 -----------------------------------------------------------------

# 2243923: the data stop at 0.836 A, short of the 0.833 A of the CIF's full data (the second column of the statistics is the
# first); 2023085 (Pbca, Au) has d(min) below it
NORMAL = ["2243923", "2023085"]


@pytest.mark.parametrize("cod", NORMAL)
def test_acta_alone_gives_what_bond_fmap_2_and_list_4_give(tmp_path, cod):
    ins, hkl = deposit_input(cod, add=["ACTA"])
    out = run_both(tmp_path, ins, hkl)
    assert problems(tmp_path, out) == []
    s_lst, t_lst = out["shelxl"][1], out["takanawa"][1]
    assert " Bond lengths and angles" in t_lst and " FMAP and GRID set by program" in t_lst
    # the warning (name.lst and the terminal)
    assert any(line.startswith("Warning: ACTA is read but takanawa writes no CIF") for line in stars(out["takanawa"][0]))
    assert any(line.startswith("Warning: ACTA is read but takanawa writes no CIF") for line in stars(t_lst))
    assert "_shelx_refln_list_code          4" in out["takanawa_fcf"]
    assert " Bond lengths and angles" in s_lst


@pytest.mark.slow
def test_acta_on_the_made_up_structure(tmp_path):
    """The probe of tests/shelxl/probe.py (P2(1)/c, a riding methyl group, a water disordered over two sites; its data
    reach 0.8 A, so the second column of the statistics counts down to 0.833 A and an ACTA 2 theta cuts it)."""
    import probe
    for acta in ("ACTA", "ACTA 60"):
        base = shelxl.edited(probe.ins_text(ls_cycles=10), add=[acta])
        out = run_both(tmp_path / acta.replace(" ", ""), base, probe.hkl_text(base))
        assert problems(tmp_path / acta.replace(" ", ""), out) == []
    assert "(CIF: full)" in out["takanawa"][1] and "d > 0.833A" not in out["takanawa"][1]


@pytest.mark.slow
def test_the_second_column_of_the_statistics_is_the_first_where_the_data_stop_short_of_the_full_data(tmp_path):
    ins, hkl = deposit_input("2243923", add=["ACTA"])
    out = run_both(tmp_path, ins, hkl)
    for program in ("shelxl", "takanawa"):
        text = out[program][1]
        assert "(CIF: max) and d > 0.836A (CIF: full)" in text
        point = next(line for line in text.split("\n") if "Unique reflections possible (point group)" in line)
        assert point.split()[-1] == point.split()[-2]
    # without the ACTA the second column counts down to 0.833 A (the same data)
    ins, hkl = deposit_input("2243923")
    out = run_both(tmp_path / "bare", ins, hkl)
    assert "d > 0.833A (CIF: full)" in out["takanawa"][1] and "d > 0.833A (CIF: full)" in out["shelxl"][1]


@pytest.mark.slow
@pytest.mark.parametrize("number", ["50", "100", "52.5", "40 NOHKL", "NOHKL 60", "1000"])
def test_acta_with_a_number_counts_the_second_column_at_its_d(tmp_path, number):
    ins, hkl = deposit_input("2243923", add=["ACTA " + number])
    out = run_both(tmp_path, ins, hkl)
    assert problems(tmp_path, out) == []


@pytest.mark.slow
@pytest.mark.parametrize("lines, text", [
    (["ACTA"], "L.S. 0 incompatible with ACTA"),
    (["ACTA", "CGLS 3"], "CGLS incompatible with ACTA"),
    (["ACTA", "FMAP 3"], "FMAP  3 incompatible with ACTA"),
    (["ACTA", "FMAP 5 0 0"], "FMAP  5 incompatible with ACTA"),
    (["ACTA", "FMAP 3", "CGLS 3"], "CGLS incompatible with ACTA"),
    (["ACTA", "FMAP 3"], "L.S. 0 incompatible with ACTA"),
    (["ACTA -5"], "PARAMETER OUT OF RANGE"),
    (["ACTA 0.5"], "PARAMETER OUT OF RANGE"),
    (["ACTA FOO"], "ATOM NAMES NOT ALLOWED"),
    (["ACTA 50 60"], "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    (["ACTA 50(2)"], "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    (["ACTA NOHKL NOHKL"], "ATOM NAMES NOT ALLOWED"),
])
def test_acta_stops_where_shelxl_stops_with_its_words(tmp_path, lines, text):
    """The stop of shelxl and takanawa: the same line, the .res empty and the old .fcf left as it was (the instructions
    are read; nothing of the reflections is)."""
    d = cifref.read_deposit(cod_path("2243923"))
    cycles = 0 if text.startswith("L.S. 0") else 3
    add = [line for line in lines]
    if "CGLS" in " ".join(lines):
        base = shelxl.edited(d.res_text, drop=IMPLIED | {"L.S."}, add=add)
    else:
        base = shelxl.edited(d.res_text, drop=IMPLIED, ls_cycles=cycles, add=add)
    for program in ("shelxl", "takanawa"):
        (tmp_path / program).mkdir()
        (tmp_path / program / "x.ins").write_text(base, encoding="latin-1")
        (tmp_path / program / "x.hkl").write_text(d.hkl_text, encoding="latin-1")
        (tmp_path / program / "x.fcf").write_text("old\n", encoding="latin-1")
        (tmp_path / program / "x.res").write_text("old\n", encoding="latin-1")
    proc = shelxl.run(tmp_path / "shelxl", "x", flags=("-t1",), mem="2g")
    buf = io.StringIO()
    assert job.run(str(tmp_path / "takanawa" / "x"), threads=1, stream=buf) == 0
    assert proc.returncode == 0
    wanted = [text]
    s_stars = [line for line in stars(proc.stdout)]
    t_stars = [line for line in stars(buf.getvalue()) if not line.startswith("Warning:")]
    assert s_stars == wanted, proc.stdout
    assert t_stars == wanted, buf.getvalue()
    for program in ("shelxl", "takanawa"):
        assert (tmp_path / program / "x.res").read_text(encoding="latin-1") == ""
        assert (tmp_path / program / "x.fcf").read_text(encoding="latin-1") == "old\n"
    # the lines of the .lst: the message follows the echo of the input
    assert any(line.strip() == "** %s **" % text for line in (tmp_path / "takanawa" / "x.lst").read_text().split("\n"))


@pytest.mark.slow
def test_acta_after_hklf_is_not_read(tmp_path):
    ins, hkl = deposit_input("2243923")
    lines = ins.split("\n")
    k = next(i for i, line in enumerate(lines) if line.startswith("HKLF"))
    ins = "\n".join(lines[:k + 1] + ["ACTA FOO"] + lines[k + 1:])
    out = run_both(tmp_path, ins, hkl)
    assert problems(tmp_path, out, fcf=True) == []
    assert not any(line.startswith("Warning: ACTA") for line in stars(out["takanawa"][1]))
    assert "_shelx_refln_list_code          6" in out["takanawa_fcf"]


@pytest.mark.slow
@pytest.mark.parametrize("cod, acta, every", [("2243923", "ACTA", 10), ("2243923", "ACTA 50", 7), ("2023085", "ACTA", 20)])
def test_acta_goes_with_r_free(tmp_path, cod, acta, every):
    """`L.S. n -m` with an ACTA (each was compared by itself first): the LIST 4 that ACTA implies has all the reflections, the free
    ones with the status x, and the map, the statistics and the lines of R1(Free) are shelxl's."""
    ins, hkl = deposit_input(cod, add=[acta])
    ins, n = re.subn(r"(?m)^L\.S\. (\d+).*$", lambda m: "L.S. %s -%d" % (m.group(1), every), ins)
    assert n == 1
    out = run_both(tmp_path, ins, hkl)
    assert problems(tmp_path, out) == []
    free = [[line.split()[:3] for line in out[program + "_fcf"].split("\n") if line.endswith(" x")] for program in ("shelxl", "takanawa")]
    assert free[0] == free[1] and free[0]
    assert all("R1(Free)" in out[program][1] for program in ("shelxl", "takanawa"))


@pytest.mark.slow
def test_the_last_acta_decides_the_number(tmp_path):
    ins, hkl = deposit_input("2243923", add=["ACTA 50", "ACTA"])
    out = run_both(tmp_path, ins, hkl)
    assert problems(tmp_path, out) == []
    assert "d > 0.836A (CIF: full)" in out["takanawa"][1]


@pytest.mark.slow
@pytest.mark.parametrize("lines", [
    ["ACTA", "BOND $H"], ["ACTA", "BOND C1"], ["ACTA", "FMAP 2 53"], ["ACTA", "PLAN 5"], ["ACTA", "PLAN -5"],
    ["ACTA", "LIST 6"], ["ACTA", "LIST 4", "LIST 6"], ["ACTA", "CONF", "HTAB"], ["ACTA", "FMAP -2"],
    ["ACTA", "GRID -2.5 -2 -2 2.5 2 2"], ["ACTA", "MORE -1"],
])
def test_the_instructions_of_the_input_go_with_those_that_acta_implies(tmp_path, lines):
    ins, hkl = deposit_input("2243923", add=lines)
    out = run_both(tmp_path, ins, hkl)
    assert problems(tmp_path, out, fcf="LIST 6" not in lines) == []


@pytest.mark.slow
def test_the_cell_contents_warning_is_on_the_terminal_with_an_acta_only(tmp_path):
    ins, hkl = deposit_input("2243923", add=["ACTA"])
    ins = re.sub(r"^UNIT .*$", "UNIT 54 126 18 18 21 3 7", ins, flags=re.M)
    out = run_both(tmp_path, ins, hkl)
    for program in ("shelxl", "takanawa"):
        assert "Cell contents from UNIT instruction and atom list do not agree" in stars(out[program][0])
    ins, hkl = deposit_input("2243923")
    ins = re.sub(r"^UNIT .*$", "UNIT 54 126 18 18 21 3 7", ins, flags=re.M)
    out = run_both(tmp_path / "bare", ins, hkl)
    for program in ("shelxl", "takanawa"):
        assert "Cell contents from UNIT instruction and atom list do not agree" not in stars(out[program][0])
        assert "Cell contents from UNIT instruction and atom list do not agree" in stars(out[program][1])


# ---- the structures of the comparison with ACTA: HKLF 5, a twin, EXTI, restraints (slow) --------------------------------------

# (the deposit, what it has): HKLF 5 with BASF; a TWIN with BASF; EXTI; restraints and disorder; the data short of 0.833 A
SLOW = {
    "2023092": "HKLF 5, BASF, restraints",
    "2020017": "TWIN, BASF",
    "2023023": "EXTI, OMIT",
    "2023085": "Au, SHEL, CONF 2.4",
    "2022795": "EXTI-free, special position",
    "2023450": "data stop short of 0.833 A, Friedel pairs",
    "2023137": "TWIN with data that stop short of 0.833 A",
    "2244206": "sugar, MPLA, RTAB",
}


@pytest.mark.slow
@pytest.mark.parametrize("cod", sorted(SLOW))
def test_acta_alone_on_the_structures(tmp_path, cod):
    ins, hkl = deposit_input(cod, add=["ACTA"])
    out = run_both(tmp_path, ins, hkl)
    assert problems(tmp_path, out) == []


@pytest.mark.slow
@pytest.mark.parametrize("cod", ["2243923", "2023085", "2023092", "2020017", "2023023", "2244206", "2243787"])
def test_the_deposits_with_their_own_instructions_and_the_acta_left_in(tmp_path, cod):
    ins, hkl = deposit_input(cod, keep=True)
    out = run_both(tmp_path, ins, hkl)
    assert problems(tmp_path, out) == []
