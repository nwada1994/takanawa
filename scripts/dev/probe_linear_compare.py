"""Compare coded U values and uncertainties against SHELXL."""


def run(case_name, root):
    import re
    from takanawa.dev import compare
    import probe_restraints_survey as survey

    ls0 = case_name.endswith('_ls0')
    one_cycle = case_name.endswith(('_damp0', '_damp1000', '_limit'))
    high_damping = case_name.endswith('_damp1000conv')
    case = case_name.removesuffix('_damp1000conv').removesuffix('_ls0').removesuffix('_damp0').removesuffix(
        '_damp1000').removesuffix('_limit')
    forms = {
        'basic': ('21.0', False), 'half': ('20.5', False),
        'negative': ('-21.0', False), 'negative_half': ('-30.5', False),
        'fixed': ('10.025', False), 'iso': ('21.0', True),
        'iso_half': ('20.5', True), 'iso_negative': ('-21.0', True),
        'multi': ('21.0', False), 'all': ('21.0', False),
        'shared_occ': ('20.05', False),
        'sump': ('21.0', False), 'delu': ('21.0', False),
        'heldout': ('20.75', False), 'heldout_fixed': ('10.025', False),
        'heldout_iso': ('20.75', True), 'riding': ('21.0', False),
        'riding_afix': ('31.0', False), 'riding_control': ('31.0', False),
    }
    code, iso = forms[case]
    ins = survey.micro().replace('FVAR .8', 'FVAR .8 .04 .08')
    ins = re.sub(r'^(C1 1 .* 11 )\S+ 0.035000 =$',
                 r'\g<1>' + code + ' 0.035 =', ins, flags=re.M)
    if code == '-21.0':
        ins = ins.replace('FVAR .8 .04 .08', 'FVAR .8 .96 .08')
    elif code == '-30.5':
        ins = ins.replace('FVAR .8 .04 .08', 'FVAR .8 .04 .92')
    if iso:
        lines = ins.splitlines()
        index = next(i for i, line in enumerate(lines) if line.startswith('C1 1 '))
        lines[index:index + 2] = [lines[index].split(' 11 ')[0] + ' 11 ' + code]
        ins = '\n'.join(lines) + '\n'
    if case == 'multi':
        ins = ins.replace('21.0 0.035 =', '21.0 21.0 =')
    if case == 'all':
        ins = ins.replace('21.0 0.035 =\n 0.045000 0.002000 0.003000 -0.001000',
                          '21.0 21.2 =\n 21.4 20.1 20.1 20.1')
    if case == 'shared_occ':
        ins = ins.replace('FVAR .8 .04 .08', 'FVAR .8 .7 .08')
        lines = ins.splitlines()
        index = next(i for i, line in enumerate(lines) if line.startswith('C2 1 '))
        lines[index] = lines[index].replace(' 11 ', ' 21 ')
        ins = '\n'.join(lines) + '\n'
    if case in ('sump', 'delu'):
        line = 'SUMP .03 .01 1 2' if case == 'sump' else 'DELU .01 C1 C2'
        ins = ins.replace('HKLF 4', line + '\nHKLF 4')
    if case.startswith('heldout'):
        ins = ins.replace('14 15 16 90 90 90', '14 15 16 90 105 90')
        ins = ins.replace('LATT 1\n', 'LATT 1\nSYMM -X,0.5+Y,0.5-Z\n')
        hkl = survey.probe.hkl_text(ins, d_min=1.1, seed=149)
    else:
        hkl = survey.probe.hkl_text(survey.micro(), d_min=1.0, seed=14)
    if case == 'riding':
        def add_h(text):
            text = text.replace('SFAC C\n', 'SFAC C H\nDISP H 0 0 0\n')
            text = text.replace('UNIT 12', 'UNIT 12 2')
            lines = text.splitlines()
            index = next(i for i, line in enumerate(lines) if line.startswith('C1 1 '))
            lines.insert(index + 2, 'H1 2 .11 .18 .125 11 -1.2')
            return '\n'.join(lines) + '\n'

        ins = add_h(ins)
        hkl = survey.probe.hkl_text(add_h(survey.micro()), d_min=1.0, seed=14)
    if case in ('riding_afix', 'riding_control'):
        original = survey.probe.ins_text(1)
        hkl = survey.probe.hkl_text(original, d_min=1.0, seed=149)
        ins = original
        if case == 'riding_afix':
            ins = ins.replace('FVAR 1.0 0.6', 'FVAR 1.0 0.6 0.04')
            ins = re.sub(r'^(C3 1 .* 11\.0 )0\.040 ', r'\g<1>31.0 ', ins, flags=re.M)
    ins = ins.replace('L.S. 1', 'L.S. 40\nDAMP 0.7 15')
    if ls0:
        ins = ins.replace('L.S. 40', 'L.S. 0')
    elif high_damping:
        ins = ins.replace('L.S. 40\nDAMP 0.7 15', 'L.S. 150\nDAMP 1000 15')
    elif one_cycle:
        damping = 'DAMP 0 0.01' if case_name.endswith('_limit') else (
            'DAMP 1000 15' if case_name.endswith('_damp1000') else 'DAMP 0 15')
        ins = ins.replace('L.S. 40\nDAMP 0.7 15', 'L.S. 1\n' + damping)
    original_parameters = compare._parameters

    def checked_parameters(result, lst, ins_s, ins_t, tk):
        original_parameters(result, lst, ins_s, ins_t, tk)
        if tk.cycles and not one_cycle:
            last = tk.cycles[-1].max_shift_over_su
            result.rows.append(compare.Row('unrounded final shift/su', None, last,
                                           '< 0.0001', last is not None and last < .0001))

    try:
        compare._parameters = checked_parameters
        result = compare.compare(ins, hkl, root / ('comparison-' + case_name), mem='2g')
    finally:
        compare._parameters = original_parameters
    return result


def main():
    import sys
    from pathlib import Path
    from takanawa.dev import compare

    root = Path(__file__).resolve().parents[2] / 'out/linear-constraints'
    result = run(sys.argv[1], root)
    print(compare.format_comparison(result, all_rows=False), flush=True)


if __name__ == '__main__':
    main()
