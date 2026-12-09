"""Run independent SHELXL constraint probes; results only under out/."""


def main():
    from pathlib import Path
    import json
    import re
    import sys
    from takanawa.dev import shelxl
    import probe_restraints_survey as survey

    ROOT = Path(__file__).resolve().parents[2]
    OUT = ROOT / 'out/constraints-survey/cases'
    base = survey.micro().replace('L.S. 1', 'L.S. 1\nDAMP 0.7 0.000000001').replace('FVAR .8', 'FVAR .8 .04')
    base = base.replace('C6 1 ', 'C6 1 ')
    c1 = next(l for l in base.splitlines() if l.startswith('C1 1 '))
    c2 = next(l for l in base.splitlines() if l.startswith('C2 1 '))
    c3 = next(l for l in base.splitlines() if l.startswith('C3 1 '))
    def atom_u(text, old, replacement):
        return text.replace(old, re.sub(r'( 11 )\S+ \S+ =$', r'\g<1>' + replacement + ' =', old))
    def add(line): return base.replace('C1 1 ', line+'\nC1 1 ', 1)
    cases = {'base':base,
     'eadp_aniso':add('EADP C1 C2'),
     'eadp_missing':add('EADP C1 ZZ'),
     'exyz_aniso':add('EXYZ C1 C2'),
     'exyz_three':add('EXYZ C1 C2 C3'),
     'eadp_iso_mixed':add('EADP C1 C2').replace(c2+'\n '+base.split(c2+'\n ',1)[1].split('\n')[0], 'C2 1 .246 .133 .125 11 .04'),
     'u_fv_pos':atom_u(base,c1,'21.0 0.035'),
     'u_fv_neg':atom_u(base,c1,'-21.0 0.035'),
     'u_fv_p2':atom_u(base,c1,'22.0 0.035'),
     'u_fv_missing':atom_u(base,c1,'31.0 0.035'),
     'u_partial_fixed':atom_u(base,c1,'10.025 0.035'),
     'site_fv':base.replace(c1,c1.replace('0.142857143','21.000000000')),
     'site_partial_fixed':base.replace(c1,c1.replace('0.142857143','10.142857143')),
     'move':add('MOVE .1 .2 .3'),
     'move_minus':add('MOVE .1 .2 .3 -1'),
    }
    # Additional controls, each changing just the indicated fields.
    def isotropic(text, old, u):
        following = text.split(old+'\n ', 1)[1].split('\n', 1)[0]
        return text.replace(old+'\n '+following, old.split(' 11 ')[0]+' 11 '+u)
    iso = isotropic(isotropic(base,c1,'.03'),c2,'.04')
    cases.update({
        'eadp_restraint':add('EADP C1 C2\nDFIX 1.0 .02 C1 C2'),
        'eadp_iso':iso.replace('C1 1 ','EADP C2 C1\nC1 1 ',1),
        'u_iso_pos':isotropic(base,c1,'21.0'),
        'u_iso_neg':isotropic(base,c1,'-21.0'),
        'eadp_reversed':add('EADP C2 C1'),
        'exyz_reversed':add('EXYZ C2 C1'),
        'u_shared':atom_u(atom_u(base,c1,'21.0 0.035'),c2,'22.0 0.037'),
        'fv_site_u':atom_u(base.replace(c1,c1.replace('0.142857143','21.000000000')),c1.replace('0.142857143','21.000000000'),'21.0 0.035'),
    })

    # Text-free .hkl is generated from the unconstrained model, before any modification.
    hkl = survey.probe.hkl_text(survey.micro(), d_min=1.0, seed=14)
    OUT.mkdir(parents=True, exist_ok=True)
    for name in sys.argv[1:] or cases:
        directory = OUT / name
        directory.mkdir(exist_ok=True)
        (directory/'t.ins').write_text(cases[name], encoding='latin-1')
        (directory/'t.hkl').write_text(hkl, encoding='latin-1')
        for suffix in ('lst','res','fcf'):
            (directory/f't.{suffix}').unlink(missing_ok=True)
        result = shelxl.run(directory.resolve(),'t',flags=('-t1',),mem='2g',timeout=240)
        (directory/'stdout.txt').write_text(result.stdout+result.stderr)
        lst = (directory/'t.lst').read_text(encoding='latin-1') if (directory/'t.lst').exists() else ''
        res = (directory/'t.res').read_text(encoding='latin-1') if (directory/'t.res').exists() else ''
        parsed = shelxl.read_listing(lst)
        row = dict(case=name,returncode=result.returncode,errors=parsed.errors,goof=parsed.goof,restrained_goof=parsed.restrained_goof, n_restraints=parsed.n_restraints, count=re.findall(r'\d+ parameters refined using\s+\d+ restraints',res), finished='Total elapsed time:' in result.stdout)
        (directory/'summary.json').write_text(json.dumps(row,indent=2)+'\n')
        print(json.dumps(row),flush=True)


if __name__ == "__main__":
    main()
