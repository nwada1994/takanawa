"""Targeted restraint audit. Outputs are kept under out/silent-input-audit-2."""
from pathlib import Path
import re
import sys

import probe_silent_input as first

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'out/silent-input-audit-2'


def cases():
    base = first.micro().replace('L.S. 6', 'L.S. 0')
    cases = {'base': base}
    lines = {
        'delu': 'DELU .01 .02 C1 C2',
        'rigu': 'RIGU .004 .008 C1 C2',
        'delu_rigu': 'DELU .01 .02 C1 C2\nRIGU .004 .008 C1 C2',
        'simu': 'SIMU .04 .08 2 C1 C2',
        'isor': 'ISOR .1 .2 C1 C2',
        'simu_isor': 'SIMU .04 .08 2 C1 C2\nISOR .1 .2 C1 C2',
        'sadi': 'SADI .02 C1 C2 C3 C4',
        'sadi_same_sigma_repeat': 'SADI .02 C1 C2 C3 C4\nSADI .02 C1 C2 C3 C4',
        'simu_overlap': 'SIMU .04 .08 2 C1 C2\nSIMU .08 .16 2 C1 C2',
        'isor_overlap': 'ISOR .1 .2 C1 C2\nISOR .2 .4 C1 C2',
        'rigu_overlap': 'RIGU .004 .008 C1 C2\nRIGU .008 .016 C1 C2',
        'delu_overlap': 'DELU .01 .02 C1 C2\nDELU .02 .04 C1 C2',
        'sadi_repeat': 'SADI .02 C1 C2 C3 C4\nSADI .04 C1 C2 C3 C4',
        'dfix': 'DFIX 1.6 .02 C1 C2',
        'dfix_repeat': 'DFIX 1.6 .02 C1 C2\nDFIX 1.5 .04 C1 C2',
        'dfix_antibump': 'DFIX 1.6 .02 C1 C2\nDFIX -1.6 .02 C1 C2',
        'dfix_bump': 'DFIX 1.6 .02 C1 C2\nBUMP',
        'flat': 'FLAT .1 C1 C2 C3 C4',
        'chiv': 'CHIV 0 .1 C1 C2 C3 C4',
        'flat_chiv': 'FLAT .1 C1 C2 C3 C4\nCHIV 0 .1 C1 C2 C3 C4',
        'mixed_more2': 'MORE 2\nDFIX 1.6 .02 C1 C2\nSADI .02 C1 C2 C3 C4\nISOR .1 .2 C1 C2',
        'dfix_extra_num': 'DFIX 1.6 .02 9 C1 C2',
        'dfix_extra_word': 'DFIX 1.6 .02 C1 C2 GARBAGE',
        'isor_zero': 'ISOR 0 0 C1 C2',
        'isor_negative': 'ISOR -.1 .2 C1 C2',
        'simu_zero': 'SIMU 0 0 2 C1 C2',
        'rigu_zero': 'RIGU 0 .008 C1 C2',
        'delu_negative': 'DELU -.01 -.02 C1 C2',
        'conn': 'CONN 0 C1',
        'conn_delu': 'CONN 0 C1\nDELU .01 .02 C1 C2',
        'bind_delu': 'BIND C1 C2\nDELU .01 .02 C1 C2',
        'free_delu': 'FREE C1 C2\nDELU .01 .02 C1 C2',
        'symmetry': 'EQIV $1 1+X,Y,Z\nDFIX 1.6 .02 C1 C2_$1',
        'defs': 'DEFS .03 .05 .02 .04\nDFIX 1.6 C1 C2',
        'sump': 'SUMP 1 .05 1 2',
        'xnpd': 'XNPD .001',
    }
    cases.update({name: first.add(base, line) for name, line in lines.items()})
    split = base.replace('C1 1 ', 'PART 1\nC1 1 ').replace('C2 1 ', 'PART -2\nC2 1 ').replace('C3 1 ', 'PART 0\nC3 1 ')
    cases['part_negative_delu'] = first.add(split, 'DELU .01 .02 C1 C2')
    iso = base.replace('C2 1 0.246428571 0.133333333 0.125000000 11 0.028000 0.037000 =\n 0.043000 0.003000 0.002000 0.000000', 'C2 1 0.246428571 0.133333333 0.125000000 11 .04')
    cases['iso_isor'] = first.add(iso, 'ISOR .1 .2 C1 C2')
    cases['iso_simu'] = first.add(iso, 'SIMU .04 .08 2 C1 C2')
    residue = base.replace('C1 1 ', 'RESI X 1\nC1 1 ').replace('C3 1 ', 'RESI X 2\nC3 1 ')
    cases['cross_isor'] = first.add(residue, 'ISOR .1 .2 C1_1 > C4_2')
    cases['cross_isor_explicit'] = first.add(residue, 'ISOR .1 .2 C1_1 C2_1 C3_2 C4_2')
    cases['sadi_same'] = first.add(residue, 'SAME .02 .04 C1_1 C2_1\nSADI .02 C1_1 C2_1 C3_2 C4_2')
    fv = base.replace('11 0.025000', '21 0.025000', 1).replace('11 0.028000', '-21 0.028000', 1)
    cases['fv_dfix'] = first.add(fv, 'DFIX 1.6 .02 C1 C2')
    cases['fv_isor'] = first.add(fv, 'ISOR .1 .2 C1 C2')
    special = base.replace('C1 1 0.142857143 0.133333333 0.125000000 11', 'C1 1 0 0 0 10.5')
    cases['special_dfix'] = first.add(special, 'DFIX 1.6 .02 C1 C2')
    cases['special_isor'] = first.add(special, 'ISOR .1 .2 C1 C2')
    cases['special_rigu'] = first.add(special, 'RIGU .004 .008 C1 C2')
    hd = base.replace('SFAC C O H', 'SFAC C O H D').replace('UNIT 10 2 0', 'UNIT 10 2 2 2').replace('HKLF 4', 'H1 3 .14 .14 .14 11 .05\nD1 4 .15 .15 .15 11 .05\nHKLF 4')
    cases['hd_isor'] = first.add(hd, 'ISOR .1 .2 H1 D1')
    cases['hd_dfix'] = first.add(hd, 'DFIX 1 .02 H1 D1')
    sulfur = base.replace('SFAC C O H', 'SFAC C O H S').replace('DISP H 0 0 0', 'DISP H 0 0 0\nDISP S 0 0 0').replace('UNIT 10 2 0', 'UNIT 8 2 0 2').replace('C2 1 ', 'S2 4 ')
    cases['rigu_delta_z_10'] = first.add(sulfur, 'RIGU .004 .008 C1 S2')
    cases['delu_delta_z_10'] = first.add(sulfur, 'DELU .01 .02 C1 S2')
    for name in ('delu_rigu', 'simu_isor', 'dfix_repeat', 'sadi_repeat', 'mixed_more2', 'simu_overlap', 'isor_overlap'):
        cases[name + '_ls6'] = cases[name].replace('L.S. 0', 'L.S. 6')
    same = base.replace('SFAC C O H', 'SFAC C O H').replace('O6 2 ', 'C6 1 ').replace('UNIT 10 2 0', 'UNIT 12 0 0')
    for atom, xyz in [('C4', (8, 7, 6)), ('C5', (9.45, 7, 6)), ('C6', (10.8, 7.55, 6))]:
        same = re.sub(r'(?m)^(' + atom + r' 1 )\S+ \S+ \S+', lambda m: m.group(1) + ' '.join('%.9f' % (v/d) for v, d in zip(xyz, (14, 15, 16))), same)
    cases['same_sadi_valid'] = same.replace('C4 1 ', 'SAME .02 .04 C1 > C3\nSADI .02 C1 C2 C2 C3\nC4 1 ')
    cases['flat_chiv_valid'] = first.add(base, 'FLAT .1 C1 C2 C3 C4\nCHIV 0 .1 C3')
    cases['dfix_threshold'] = first.add(base, 'MORE 2\nDFIX 1.51 .02 C1 C2')
    cases['isor_element'] = first.add(base, 'ISOR .1 .2 $O')
    cases['isor_last'] = first.add(base, 'ISOR .1 .2 C3 > LAST')
    cases['isor_class'] = first.add(residue, 'ISOR_X .1 .2')
    cases['isor_star'] = first.add(residue, 'ISOR_* .1 .2')
    more_cases = {
        'simu_dmax_low': 'SIMU .04 .08 1 C1 C2',
        'simu_dmax_high': 'SIMU .04 .08 2 C1 C2',
        'simu_many_pairs': 'SIMU .04 .08 2 C1 C2 C3',
        'isor_terminal': 'ISOR .01 .1 C1 C2',
        'sadi_zero': 'SADI 0 C1 C2 C3 C4',
        'sadi_negative': 'SADI -.02 C1 C2 C3 C4',
        'same_zero': 'SAME 0 .02 C1 > C3',
        'flat_zero': 'FLAT 0 C1 C2 C3 C4',
        'chiv_zero': 'CHIV 0 0 C3',
        'dfix_zero': 'DFIX 1.6 0 C1 C2',
        'dfix_negative_sigma': 'DFIX 1.6 -.02 C1 C2',
        'dfix_bad_atom_number': 'DFIX 1.6 C1 C2 8',
        'more_unverified': 'MORE 5\nDFIX 1.6 .02 C1 C2',
        'sump_rounding': 'SUMP 1.00005 .05 1 2',
        'bloc': 'BLOC 1',
        'damp': 'DAMP 0 0\nDFIX 1.6 .02 C1 C2',
    }
    cases.update({name: first.add(base, command) for name, command in more_cases.items()})
    cases['cgls'] = first.add(base.replace('L.S. 0', 'CGLS 0'), 'DFIX 1.6 .02 C1 C2')
    for name, command in {
        'dfix_sigma_positive': 'DFIX 1.6 .02 C1 C2',
        'dang_sigma_negative': 'DANG 1.6 -.02 C1 C2',
        'dang_sigma_positive': 'DANG 1.6 .02 C1 C2',
        'antibump_sigma_negative': 'DFIX -1.6 -.02 C1 C2',
        'dfix_sigma_negative_ls6': 'DFIX 1.6 -.02 C1 C2',
    }.items():
        cases[name] = first.add(base.replace('L.S. 0', 'L.S. 6') if name.endswith('_ls6') else base, command)
    cases['antibump_inactive_negative_sigma'] = first.add(base, 'DFIX -1.0 -.02 C1 C2')
    cases['antibump_inactive_positive_sigma'] = first.add(base, 'DFIX -1.0 .02 C1 C2')
    cases['antibump_negative_sigma_ls6'] = first.add(base.replace('L.S. 0', 'L.S. 6'), 'DFIX -1.0 -.02 C1 C2')
    cases['dang_negative_target_negative_sigma'] = first.add(base, 'DANG -1.0 -.02 C1 C2')
    cases['dang_negative_target_positive_sigma'] = first.add(base, 'DANG -1.0 .02 C1 C2')
    cases['dfix_fvar_negative_sigma'] = first.add(base, 'DFIX 21.5 -.02 C1 C2')
    cases['dang_fvar_negative_sigma'] = first.add(base, 'DANG 21.5 -.02 C1 C2')
    return cases


def main():
    definitions = cases()
    names = sys.argv[1:] or list(definitions)
    unknown = set(names) - definitions.keys()
    if unknown:
        raise ValueError('Unknown cases: ' + ', '.join(sorted(unknown)))
    hkl = first.probe.hkl_text(first.micro(), d_min=1.2, seed=17)
    OUT.mkdir(parents=True, exist_ok=True)
    for name in names:
        first.run_case(OUT, name, definitions[name], hkl, True)


if __name__ == '__main__':
    main()
