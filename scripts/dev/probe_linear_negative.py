"""Test whether the large negative-code U is limited after a cycle."""


def main():
    from pathlib import Path
    import re
    import sys
    import probe_restraints_survey as survey
    from takanawa.dev import shelxl

    root = Path(__file__).resolve().parents[2]
    out = root / 'out/linear-constraints/negative'
    base = survey.micro().replace('FVAR .8', 'FVAR .8 .04')
    hkl = survey.probe.hkl_text(survey.micro(), d_min=1.0, seed=14)
    c1 = next(line for line in base.splitlines() if line.startswith('C1 1 '))
    fvar = float(sys.argv[1]) if len(sys.argv) > 1 else .04
    base = base.replace('FVAR .8 .04', f'FVAR .8 {fvar}')
    code = sys.argv[2] if len(sys.argv) > 2 else '-21.0'
    out = out / (str(fvar) + '_' + code)
    for form in ('iso', 'aniso'):
        for cycles in (0, 1):
            text = base.replace('L.S. 1', f'L.S. {cycles}\nDAMP 0.7 0.000000001')
            if form == 'iso':
                continuation = text.split(c1 + '\n ', 1)[1].split('\n', 1)[0]
                text = text.replace(c1 + '\n ' + continuation, c1.split(' 11 ')[0] + ' 11 ' + code)
            else:
                text = text.replace(c1, re.sub(r'( 11 )\S+ \S+ =$', r'\g<1>' + code + ' 0.035 =', c1))
            directory = out / f'{form}_{cycles}'
            directory.mkdir(parents=True, exist_ok=True)
            (directory / 't.ins').write_text(text, encoding='latin-1')
            (directory / 't.hkl').write_text(hkl, encoding='latin-1')
            result = shelxl.run(directory.resolve(), 't', flags=('-t1',), mem='2g', timeout=240)
            (directory / 'stdout.txt').write_text(result.stdout + result.stderr)
            print(form, cycles, result.returncode, flush=True)


if __name__ == '__main__':
    main()
