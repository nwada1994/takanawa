"""Compare the listing basics (echo, cell summary, memory and cycle headers, parameter count, FMAP
and GRID, rms of DFIX and DANG, absences) with shelxl, for the adjustment inputs and the outside
inputs (docs/findings/listing-basics.md).  Writes out/listing-basics/<case>/ and
out/listing-basics/comparison.json.

    env/bin/python scripts/dev/probe_listing_basics.py [case ...]     (runs shelxl, one at a time)
"""
from pathlib import Path
import importlib.util
import json
import sys

from takanawa.dev import cifref, listing_basics_check as lbc, shelxl

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'out/listing-basics'
COD = ROOT / 'tests/data/cod'
CCDC = ROOT / 'tests/data'


def probe_module():
    spec = importlib.util.spec_from_file_location('listing_probe', ROOT / 'tests/shelxl/probe.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def cod_input(path, ls_cycles, add=(), drop=(), keep_acta=False):
    d = cifref.read_deposit(path)
    drop = set(drop) | {'BOND', 'CONF', 'HTAB', 'MORE', 'LIST', 'FMAP', 'PLAN', 'MERG', 'EXTI'}
    if not keep_acta:
        drop |= {'ACTA'}
    return shelxl.edited(d.res_text, drop=drop, ls_cycles=ls_cycles, add=add), d.hkl_text


def probe_input(ls_cycles, add=()):
    probe = probe_module()
    ins = probe.ins_text(ls_cycles=ls_cycles)
    if add:
        ins = shelxl.edited(ins, add=add)
    return ins, probe.hkl_text(probe.ins_text(ls_cycles=ls_cycles))


def probe_part_input(sign, target):
    """The probe at L.S. 0 with a C9 in the part of O2A (sign: 'PART 1' or 'PART -1'), 1.45 A from it,
    and DFIX target between them."""
    probe = probe_module()
    base = probe.ins_text(ls_cycles=0)
    c9 = probe._offset(probe.uctbx.unit_cell(probe.CELL), (0.62, 0.40, 0.10), (1.45, 0.0, 0.0))
    text = base.replace('PART 1\nO2A', sign + '\nO2A')
    line = 'C9 1 %.5f %.5f %.5f 11.0 0.030 0.030 0.030 0 0 0' % c9
    text = text.replace('PART 2\nO2B', line + '\nPART 2\nO2B')
    assert 'C9 1' in text
    return shelxl.edited(text, add=['DFIX %s 0.02 O2A C9' % target]), probe.hkl_text(base)


CENTRE_HEAD = """TITL the centres of a 1,3 pair in a 10 A cube\nCELL 0.71073 10.0 10.0 10.0 90 90 90\nZERR 1 0.001 0.001 0.001 0 0 0\nLATT 1\nSFAC C N\nUNIT 3 1\nL.S. 0\n"""


def centre_input(atoms, extra):
    """A small input of atoms and the restraint lines in extra (no data for shelxl: the reflections
    are those of the model, probe.hkl_text)."""
    probe = probe_module()
    text = CENTRE_HEAD + "".join(line + "\n" for line in atoms) + extra + "HKLF 4\n"
    return text, probe.hkl_text(text)


def probe_d_input(ls_cycles, unit_d=None):
    """The probe with D in place of H (no DISP for D); unit_d sets the number of D in UNIT."""
    probe = probe_module()
    base = probe.ins_text(ls_cycles=ls_cycles)
    text = base.replace('SFAC C H N O CO', 'SFAC C D N O CO').replace('DISP $H 0 0 0\n', '')
    assert 'SFAC C D N O CO' in text
    if unit_d is not None:
        text = text.replace('UNIT 12 12 4 8 4', 'UNIT 12 %d 4 8 4' % unit_d)
    return text, probe.hkl_text(base)


CASES = {
    # adjustment inputs (the lines are shaped by these)
    'cod1573263_ls10_fmap': ('adjust', lambda: cod_input(COD / '1573263.cif', 10, add=['FMAP 2', 'PLAN 10'])),
    'cod1573263_ls0_rms': ('adjust', lambda: cod_input(COD / '1573263.cif', 0,
                                                       add=['DFIX 1.8 0.02 C1 C2', 'DANG 2.5 0.04 C1 C3'])),
    'cod1573263_ls0_dang_mixed': ('adjust', lambda: cod_input(COD / '1573263.cif', 0,
                                                              add=['DANG 2.5 0.04 C1 C3', 'DANG 1.4 0.02 C1 C2'])),
    'cod1573263_ls3_more0': ('adjust', lambda: cod_input(COD / '1573263.cif', 3,
                                                         add=['MORE 0', 'DFIX 1.8 0.02 C1 C2', 'DANG 2.5 0.04 C1 C3'])),
    'cod2244206_ls10_plan5': ('adjust', lambda: cod_input(COD / '2244206.cif', 10, add=['FMAP 2', 'PLAN 5'])),
    'ccdc2333601_ls0_more3': ('adjust', lambda: cod_input(CCDC / '2333601.cif', 0, drop=('AFIX',),
                                                          add=['MORE 3'])),
    'ccdc2506278_ls0': ('adjust', lambda: cod_input(CCDC / '2506278.cif', 0, drop=('AFIX',))),
    'ccdc2506278_ls0_fmap2': ('adjust', lambda: cod_input(CCDC / '2506278.cif', 0, drop=('AFIX',),
                                                          add=['FMAP 2'])),
    'probe_ls10_fmap': ('adjust', lambda: probe_input(10, add=['FMAP 2', 'PLAN 10'])),
    'probe_ls5_rms': ('adjust', lambda: probe_input(5, add=['DFIX 1.5 0.02 C1 C2', 'DANG 2.5 0.04 C1 C3'])),
    'probe_fmap_minus2': ('adjust', lambda: probe_input(10, add=['FMAP -2', 'PLAN 10'])),
    'probe_explicit_grid': ('adjust', lambda: probe_input(10, add=['FMAP 2 3 4', 'GRID 0 0 0 2 2 2'])),
    'probe_no_interior': ('adjust', lambda: probe_input(10, add=['FMAP 2 3 -1', 'GRID 0 0 0 2 2 2'])),
    'probe_axis_without_grid': ('adjust', lambda: probe_input(10, add=['FMAP 2 3 53'])),
    'probe_part1_dfix': ('adjust', lambda: probe_part_input('PART 1', 1.40)),
    'probe_partm1_dfix': ('adjust', lambda: probe_part_input('PART -1', 1.40)),
    'probe_part_cross_dfix': ('adjust', lambda: probe_input(0, add=['DFIX 0.7 0.02 O2A O2B'])),
    'probe_dtest': ('adjust', lambda: probe_d_input(0)),
    'probe_dtest_mu': ('adjust', lambda: probe_d_input(0, unit_d=10000)),
    'probe_more_minus1': ('adjust', lambda: probe_input(3, add=['MORE -1'])),
    'probe_more_minus2': ('adjust', lambda: probe_input(3, add=['MORE -2'])),
    # outside inputs (not used to shape the lines)
    'cod2244034_ls10_fmap_dfix': ('outside', lambda: cod_input(COD / '2244034.cif', 10,
                                                               add=['FMAP 2', 'PLAN 0', 'DFIX 1.5 0.02 N1 C1'])),
    'cod2022811_ls5_dfix': ('outside', lambda: cod_input(COD / '2022811.cif', 5, add=['DFIX 1.5 0.02 C1 C2'])),
    # DANG 1,3 pairs of a 10 A cube (LATT 1): the centre split between PART 1 and PART 2, and an end
    # with EQIV $1 (the rule of the listing-basics findings, section 3.2; not used to shape the lines)
    'centre_split_dang': ('outside', lambda: centre_input(['C1 1 0.45 0.30 0.30 11.0 0.03', 'PART 1',
                                                        'C2 1 0.30 0.30 0.30 11.0 0.03', 'PART 2',
                                                        'C2B 1 0.39727 0.46162 0.30 11.0 0.03', 'PART 0',
                                                        'C3 1 0.2487 0.44095 0.30 11.0 0.03'],
                                                       'DANG 2.5 0.04 C1 C3\n')),
    'symmetric_end_dang': ('outside', lambda: centre_input(['C1 1 0.45 0.30 0.30 11.0 0.03',
                                                          'C2 1 0.30 0.30 0.30 11.0 0.03',
                                                          'C3 1 0.7513 0.55905 0.70 11.0 0.03'],
                                                         'EQIV $1 -X+1,-Y+1,-Z+1\nDANG 2.5 0.04 C1 C3_$1\n')),
}


def main(argv):
    OUT.mkdir(parents=True, exist_ok=True)
    selected = argv or list(CASES)
    results = {}
    comparison = OUT / 'comparison.json'
    if comparison.exists():
        results = json.loads(comparison.read_text())
    for case in selected:
        group, build = CASES[case]
        ins, hkl = build()
        workdir = OUT / case
        workdir.mkdir(parents=True, exist_ok=True)
        out = lbc.run_both(ins, hkl, workdir, 't')
        report = lbc.check(out['shelxl'][0], out['shelxl'][1],
                           out['takanawa'][0], out['takanawa'][1], case)
        text = lbc.format_report(report)
        print(text, flush=True)
        results[case] = {'group': group,
                         'failures': [p.kind for p in report.failures],
                         'pairs': [{'kind': p.kind, 'shelxl': p.shelxl, 'takanawa': p.takanawa,
                                    'ok': p.ok, 'note': p.note} for p in report.pairs]}
        comparison.write_text(json.dumps(results, indent=2, ensure_ascii=False) + '\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
