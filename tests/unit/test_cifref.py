import pytest

from takanawa.dev import cifref

CIF = (
    "data_test\r\n"
    "_database_code_depnum_ccdc_archive 'CCDC 1234567'\r\n"
    "_refine_ls_R_factor_gt 0.0712\r\n"
    "_refine_ls_goodness_of_fit_ref 1.043\r\n"
    "_refine_ls_number_parameters 1417\r\n"
    "loop_\r\n"
    "_atom_type_symbol\r\n"
    "_atom_type_scat_dispersion_real\r\n"
    "_atom_type_scat_dispersion_imag\r\n"
    "C 0.0172 0.0088\r\n"
    "Zn -1.5603 0.6701\r\n"
    "loop_\r\n"
    "_atom_site_label\r\n"
    "_atom_site_type_symbol\r\n"
    "_atom_site_fract_x\r\n"
    "_atom_site_fract_y\r\n"
    "_atom_site_fract_z\r\n"
    "_atom_site_U_iso_or_equiv\r\n"
    "_atom_site_occupancy\r\n"
    "Zn1 Zn 0.41273(5) 0.20834(12) 0.71658(7) 0.0412(4) 1\r\n"
    "C1_4 C 0.634(3) 0.281(5) 0.874(2) 0.12(2) 0.300\r\n"
    "_shelx_res_file\r\n"
    ";\r\n"
    "TITL x\r\n"
    "HKLF 4\r\n"
    ";\r\n"
    "_shelx_hkl_file\r\n"
    ";\r\n"
    "   0   0   2   41.38    4.12\r\n"
    "   0   0   0    0.00    0.00\r\n"
    ";\r\n"
)


@pytest.mark.parametrize("text, value, su", [
    ("0.41273(5)", 0.41273, 0.00005),
    ("-0.20834(12)", -0.20834, 0.00012),
    ("0.12(2)", 0.12, 0.02),
    ("1.2e-3(4)", 1.2e-3, 4e-4),
    ("1", 1.0, None),
    ("?", None, None),
])
def test_parse_number(text, value, su):
    v, s = cifref.parse_number(text)
    assert v == pytest.approx(value) if value is not None else v is None
    assert s == pytest.approx(su) if su is not None else s is None


def test_read_deposit_with_crlf(tmp_path):
    path = tmp_path / "test.cif"
    path.write_bytes(CIF.encode())
    d = cifref.read_deposit(path)
    assert d.name == "ccdc1234567"
    assert d.res_text == "TITL x\nHKLF 4\n"
    assert d.hkl_text.splitlines()[0] == "   0   0   2   41.38    4.12"
    ref = d.reference
    assert (ref.r1_gt, ref.goof, ref.n_parameters) == (0.0712, 1.043, 1417)
    assert ref.decimals["goof"] == 3 and ref.decimals["r1_gt"] == 4
    assert ref.dispersion["Zn"] == (-1.5603, 0.6701)
    c1 = ref.atoms["C1_4"]
    assert c1.site == (0.634, 0.281, 0.874)
    assert c1.site_su == pytest.approx((0.003, 0.005, 0.002))
    assert c1.occupancy == 0.3
