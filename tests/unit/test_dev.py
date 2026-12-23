"""The shelxl comparison harness, without shelxl: its .lst reader, DISP
insertion and the su criterion."""

import pytest

from takanawa.dev import compare, shelxl

LST = """\
 Least-squares cycle   3   Maximum vector length =  623   Memory required =     10 /    482 /    48158

 wR2 =  0.0762 before cycle   3 for    2661 data and     65 /     65 parameters

 GooF = S =     0.861;     Restrained GooF =      0.861 for       0 restraints


     N      value        esd    shift/esd  parameter

     1     1.00012     0.00110    -0.010    OSF
     2     0.61129     0.01231     0.002   FVAR  2

 Mean shift/esd =   0.001  Maximum =     0.004 for  U22 O1

 Max. shift = 0.000 A for O2A        Max. dU = 0.000 for O1

  probe in P2(1)/c

 ATOM           x        y        z         sof        U11      U22      U33      U23      U13      U12       Ueq

 CO1         0.10001  0.20002  0.29999    1.00000    0.02010  0.02190  0.02405  0.00199  0.00400  0.00099   0.02209
   0.03000   0.00002  0.00002  0.00002    0.00000    0.00010  0.00010  0.00011  0.00008  0.00008  0.00008   0.00005

 H3A         0.63584  0.43198  0.61278    1.00000    0.06200
                                          0.00000    0.00000

 C1S_11^a    0.50000  0.40000  0.30000    0.61129    0.05000
   0.00000   0.00020  0.00018  0.00021    0.01231    0.00150

 Final Structure Factor Calculation for  probe in P2(1)/c

 wR2 = 0.0763, GooF = S = 0.861, Restrained GooF = 0.861 for all data
 R1 = 0.0303 for 2073 Fo > 4sig(Fo) and 0.0496 for all 2661 data
 ** Warning:     0  atoms may be split and     0  atoms NPD **
"""


def test_read_listing():
    lst = shelxl.read_listing(LST)
    assert (lst.r1_gt, lst.n_gt, lst.r1_all, lst.n_all) == (0.0303, 2073, 0.0496, 2661)
    assert (lst.wr2, lst.goof, lst.restrained_goof) == (0.0763, 0.861, 0.861)
    assert (lst.n_parameters, lst.n_restraints, lst.max_shift_over_su) == (65, 0, 0.004)
    assert lst.parameters["FVAR 2"] == (0.61129, 0.01231)
    assert [a.name for a in lst.atoms] == ["CO1", "H3A", "C1S_11^a"]
    co1, h3a, c1s = lst.atoms
    assert co1.su[:5] == [0.00002, 0.00002, 0.00002, 0.0, 0.0001]
    assert h3a.su[:3] == [None, None, None] and h3a.su[3:5] == [0.0, 0.0]
    assert c1s.su == [0.0002, 0.00018, 0.00021, 0.01231, 0.0015]
    assert lst.errors == ["** Warning:     0  atoms may be split and     0  atoms NPD **"]


def test_with_disp_matches_elements_in_any_case():
    ins = "TITL t\nCELL 0.7 5 5 5 90 90 90\nSFAC C CO\nDISP $C 0.1 0.2 0\nUNIT 1 1\nHKLF 4\nEND\n"
    out = shelxl.with_disp(ins, {"C": (9, 9), "Co": (0.3494, 0.9721)})
    assert "DISP $CO 0.3494 0.9721 0\nUNIT" in out
    assert out.count("DISP $C ") == 1


def test_with_disp_keeps_form_feeds_inside_lines():
    ins = "TITL t\fx\nSFAC C\nUNIT 1\nHKLF 4\nEND\n"
    assert shelxl.with_disp(ins, {"C": (0.1, 0.2)}).startswith("TITL t\fx\n")


def rows(s_su, t_su, s_value=0.5, t_value=0.5):
    out = []
    compare._compare_value(out, "C1 x", s_value, t_value, s_su, t_su, 6)
    return {r.item: r.ok for r in out}


def test_su_criterion():
    assert rows(0.0020, 0.00201) == {"C1 x": True, "C1 x su": True}
    assert rows(0.0020, 0.00205)["C1 x su"] is False
    # 1% of 0.00020 is below the .lst's printing: not counted as agreeing...
    assert rows(0.00020, 0.000201)["C1 x su"] is None
    # ...unless it differs by more than even the rounding
    assert rows(0.00020, 0.00025)["C1 x su"] is False
    # shelxl prints no su of a coordinate below 0.00002
    assert rows(0.00002, 0.000007)["C1 x su"] is None
    assert rows(0.00002, 0.00003)["C1 x su"] is False
    # ...but it prints 0.00001 for U
    out = []
    compare._compare_value(out, "C1 U11", 0.01, 0.01, 0.00002, 0.000007, 5)
    assert out[-1].ok is False
    # refined by shelxl, not by takanawa
    assert rows(0.0020, None)["C1 x su"] is False
    assert rows(0.0020, 0.0020, t_value=0.5002)["C1 x"] is False


def test_lock_lets_two_runs_through(tmp_path, monkeypatch):
    import contextlib
    import pytest
    fcntl = pytest.importorskip("fcntl")
    monkeypatch.setattr(shelxl, "LOCK_DIR", tmp_path)
    monkeypatch.setattr(shelxl, "LOCK_SLOTS", 2)        # (TAKANAWA_SHELXL_SLOTS may give another number)

    def taken(path):
        with open(path, "w") as f:
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                return True
            fcntl.flock(f, fcntl.LOCK_UN)
            return False

    paths = shelxl.lock_paths()
    assert [p.name for p in paths] == ["shelxl.lock", "shelxl.lock.1"]
    with contextlib.ExitStack() as stack:
        stack.enter_context(shelxl._lock())
        assert [taken(p) for p in paths] == [True, False]
        stack.enter_context(shelxl._lock())
        assert [taken(p) for p in paths] == [True, True]
    assert [taken(p) for p in paths] == [False, False]


def test_parameter_values_use_unrounded_takanawa_value():
    out = []
    compare._compare_value(out, "AU1 U11", 0.01267, 0.0126649970, 0.00009, 0.00009, 5)
    assert abs(0.01267 - 0.01266) > 0.05 * 0.00009 + 0.5e-5
    assert out[0].ok is True
    out = []
    compare._compare_value(out, "AU1 U11", 0.01267, 0.0126604, 0.00009, 0.00009, 5)
    assert out[0].ok is False


# _parameters() itself (not _compare_value): the takanawa value is the unrounded one of
# stored_structure(), and the .res value is only what it prints (D-54 rounding, comparison.py)

ONE_ATOM_RES = ("TITL t\nCELL 0.71073 10 10 10 90 90 90\nZERR 1 0.001 0.001 0.001 0 0 0\n"
                "LATT 1\nSFAC AU\nUNIT 1\nL.S. 0\n"
                "AU1 1 0.1 0.2 0.3 11.0 %s 0.01267 =\n 0.01267 0 0 0\nHKLF 4\nEND\n")

ONE_ATOM_LST = """\
 Least-squares cycle   3   Maximum vector length =  623   Memory required =     10 /    482 /    48158

 wR2 =  0.0762 before cycle   3 for    2661 data and     65 /     65 parameters

 GooF = S =     0.861;     Restrained GooF =      0.861 for       0 restraints

 Mean shift/esd =   0.001  Maximum =     0.004 for U22 AU1

 Max. shift = 0.000 A for AU1 for AU1

 ATOM           x        y        z         sof        U11      U22      U33      U23      U13      U12       Ueq

 AU1         0.10000  0.20000  0.30000    1.00000    0.01267  0.01267  0.01267  0.00000  0.00000  0.00000   0.01267
   0.03000   0.00002  0.00002  0.00002    0.00000    0.00009  0.00009  0.00009  0.00000  0.00000  0.00000   0.00005

 Final Structure Factor Calculation for  probe in P2(1)/c

 wR2 = 0.0763, GooF = S = 0.861, Restrained GooF = 0.861 for all data
 R1 = 0.0303 for 2073 Fo > 4sig(Fo) and 0.0496 for all 2661 data
"""


def _u11_row(monkeypatch, unrounded):
    import types
    from cctbx import adptbx, crystal, uctbx, xray
    from takanawa.shelx import insfile

    cell = uctbx.unit_cell((10.0, 10.0, 10.0, 90.0, 90.0, 90.0))
    u_star = adptbx.u_cif_as_u_star(cell, (unrounded, 0.01267, 0.01267, 0.0, 0.0, 0.0))
    structure = xray.structure(crystal_symmetry=crystal.symmetry(
        unit_cell=cell, space_group_symbol="P1"))
    structure.add_scatterer(xray.scatterer("AU1", site=(0.1, 0.2, 0.3), u=tuple(u_star),
                                           scattering_type="AU"))
    su = {"x": 0.00002, "y": 0.00002, "z": 0.00002, "occ": 0.0, "U11": 0.00009,
          "U22": 0.00009, "U33": 0.00009, "U12": 0.0, "U13": 0.0, "U23": 0.0}
    tk = types.SimpleNamespace(
        fvar=[], refinement=types.SimpleNamespace(
            stored_structure=lambda: structure, extinction=None,
            model=types.SimpleNamespace(free_variable_links={}, distance_restraints=[],
                                        chiv_restraints=[], sump_restraints=[]),
            carried_free_variables=set(), free_variable_su=lambda: {}))
    monkeypatch.setattr(compare, "takanawa_su", lambda refinement: {0: su})
    lst = shelxl.read_listing(ONE_ATOM_LST)
    result = compare.Comparison("one")
    compare._parameters(result, lst, insfile.read(ONE_ATOM_RES % "0.01267"),
                        insfile.read(ONE_ATOM_RES % "0.01266"), tk)
    rows = {r.item: r for r in result.rows}
    assert "AU1 U11" in rows, sorted(rows)
    return rows["AU1 U11"]


@pytest.mark.parametrize("unrounded, passes", [
    (0.0126649970, True),       # what stored_structure() holds: within the tolerance of 0.01267
    (0.01266, False),           # the printed .res value of takanawa: 1e-5 away, beyond 9.5e-6
])
def test_parameter_u11_is_judged_with_the_unrounded_takanawa_value(monkeypatch, unrounded, passes):
    row = _u11_row(monkeypatch, unrounded)
    assert row.shelxl == 0.01267
    assert row.takanawa == pytest.approx(unrounded, abs=1e-12)
    assert row.ok is passes


def test_listing_atom_table_without_su_rows():
    text = (' ATOM           x        y        z         sof        U\n'
            ' C1          0.10000  0.20000  0.30000    1.00000    0.04000\n'
            ' C2          0.20000  0.30000  0.40000    1.00000    0.03000\n'
            ' Final Structure Factor\n')
    atoms = shelxl.read_listing(text).atoms
    assert [atom.name for atom in atoms] == ['C1', 'C2']
    assert all(all(value is None for value in atom.su) for atom in atoms)

