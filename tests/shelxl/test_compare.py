"""takanawa against shelxl on a synthetic structure (spec §2). Runs only
where shelxl is installed."""

import pytest

from takanawa.dev import compare, shelxl

import probe

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


@pytest.fixture(scope="module")
def comparison(tmp_path_factory):
    ins = probe.ins_text(ls_cycles=10)
    c = compare.compare(ins, probe.hkl_text(ins), tmp_path_factory.mktemp("probe"),
                        name="probe", mem="2g")
    print(compare.format_comparison(c))
    return c


def test_probe_agrees_with_shelxl(comparison):
    # wR2 0.0763 against shelxl's 0.0762 is within the printing noise of shelxl's final sums (D-52)
    assert comparison.failures == [], compare.format_comparison(comparison)
    # every refined parameter was really compared: 6 anisotropic atoms
    # (x, y, z, 6 Uij), 2 isotropic (x, y, z, U), 3 riding positions, FVAR 2
    agreeing = [r for r in comparison.rows if r.ok is True and not r.item.endswith(" su")]
    assert len(agreeing) >= 6 * 9 + 2 * 4 + 3 + 1, compare.format_comparison(comparison)


def test_disp_is_learnt_from_shelxl(tmp_path):
    ins = "\n".join(line for line in probe.ins_text(ls_cycles=2).splitlines()
                    if not line.startswith("DISP")) + "\n"
    c = compare.compare(ins, probe.hkl_text(ins), tmp_path, name="nodisp", mem="2g")
    added = [n for n in c.notes if n.startswith("DISP added")]
    assert added, c.notes
    for element in ("C ", "H ", "N ", "O ", "Co "):
        assert element in added[0], added


def _disp_after_unit(ins):
    """The .ins with its DISP lines after UNIT, where shelxl stops (` ** DISP MUST COME BETWEEN SFAC AND UNIT **`,
    docs/findings/listing-basics.md)."""
    lines = ins.splitlines()
    disp = [line for line in lines if line.startswith("DISP")]
    rest = [line for line in lines if not line.startswith("DISP")]
    at = next(i for i, line in enumerate(rest) if line.startswith("UNIT"))
    return "\n".join(rest[:at + 1] + disp + rest[at + 1:]) + "\n"


def test_a_comparison_where_shelxl_stops_raises_instead_of_comparing_some_rows(tmp_path):
    # a test that looked at some rows of the comparison only passed on a run where shelxl had stopped (a misplaced DISP line)
    ins = _disp_after_unit(probe.ins_text(ls_cycles=2))
    with pytest.raises(shelxl.ShelxlStopped, match="DISP MUST COME BETWEEN SFAC AND UNIT"):
        compare.compare(ins, probe.hkl_text(ins), tmp_path, name="stop", mem="2g")


def test_a_comparison_where_shelxl_is_to_stop_says_so_in_a_row_that_fails(tmp_path):
    ins = _disp_after_unit(probe.ins_text(ls_cycles=2))
    c = compare.compare(ins, probe.hkl_text(ins), tmp_path, name="stop", mem="2g", shelxl_may_stop=True)
    assert [r.item for r in c.failures] == ["shelxl finished"], compare.format_comparison(c)
    assert any("DISP MUST COME" in e for e in c.shelxl_errors)
