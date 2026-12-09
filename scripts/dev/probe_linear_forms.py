"""Observe selected U codes and partial fixed U in SHELXL."""


def main():
    from pathlib import Path
    import re
    import probe_restraints_survey as survey
    from takanawa.dev import shelxl

    root = Path(__file__).resolve().parents[2] / 'out/linear-constraints/forms'
    base = survey.micro().replace('FVAR .8', 'FVAR .8 .04 .08')
    hkl = survey.probe.hkl_text(survey.micro(), d_min=1.0, seed=14)
    c1 = next(line for line in base.splitlines() if line.startswith('C1 1 '))
    cases = [('aniso_half', '20.5', False), ('aniso_negative', '-30.5', False),
             ('aniso_fixed', '10.025', False), ('iso_half', '20.5', True),
             ('iso_negative', '-30.5', True)]
    for name, code, iso in cases:
        for cycles in (0, 1):
            text = base.replace('L.S. 1', f'L.S. {cycles}\nDAMP 0.7 0.000000001')
            if iso:
                continuation = text.split(c1 + '\n ', 1)[1].split('\n', 1)[0]
                text = text.replace(c1 + '\n ' + continuation,
                                    c1.split(' 11 ')[0] + ' 11 ' + code)
            else:
                text = text.replace(c1, re.sub(r'( 11 )\S+ \S+ =$',
                                              r'\g<1>' + code + ' 0.035 =', c1))
            directory = root / f'{name}_{cycles}'
            directory.mkdir(parents=True, exist_ok=True)
            (directory / 't.ins').write_text(text, encoding='latin-1')
            (directory / 't.hkl').write_text(hkl, encoding='latin-1')
            result = shelxl.run(directory.resolve(), 't', flags=('-t1',), mem='2g', timeout=240)
            (directory / 'stdout.txt').write_text(result.stdout + result.stderr)
            print(name, cycles, result.returncode, flush=True)


if __name__ == '__main__':
    main()
