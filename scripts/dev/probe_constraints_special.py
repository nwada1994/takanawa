"""Observe automatic P2 special-position projection around the axis."""


def main():
    from pathlib import Path
    import json
    import sys
    from takanawa.dev import shelxl
    import probe_restraints_survey as survey
    p = survey.probe
    base = p.npd_axis_ins_text(physical=True).replace('L.S. 1','L.S. 1\nSPEC .2')
    hkl = p.npd_axis_hkl_text()
    line = next(x for x in base.splitlines() if x.startswith('SP1 '))
    # a = 10 Angstrom, so x = .01/.015/.021 displaces .1/.15/.21 A.
    cases = {'axis':base}
    for n, frac in [('near_009',.009),('near_010',.01),('near_011',.011),('near_015',.015),('near_021',.021)]:
        cases[n]=base.replace(line,line.replace('0.00000 0.31000',f'{frac:.5f} 0.31000'))
    cases['spec_005'] = cases['near_010'].replace('SPEC .2','SPEC .05')
    cases['spec_040'] = cases['near_021'].replace('SPEC .2','SPEC .4')
    cases['spec_040_inner'] = cases['near_015'].replace('SPEC .2','SPEC .4')
    out=Path('out/constraints-survey/special');out.mkdir(parents=True,exist_ok=True)
    for name in sys.argv[1:] or cases:
        d=out/name;d.mkdir(exist_ok=True)
        (d/'t.ins').write_text(cases[name]);(d/'t.hkl').write_text(hkl)
        for s in ('res','lst','fcf'): (d/f't.{s}').unlink(missing_ok=True)
        result=shelxl.run(d.resolve(),'t',flags=('-t1',),mem='2g',timeout=240)
        (d/'stdout.txt').write_text(result.stdout+result.stderr)
        lst=(d/'t.lst').read_text(encoding='latin-1') if (d/'t.lst').exists() else ''
        res=(d/'t.res').read_text(encoding='latin-1') if (d/'t.res').exists() else ''
        parsed=shelxl.read_listing(lst)
        row=dict(name=name,returncode=result.returncode,errors=parsed.errors,atom=[x for x in res.splitlines() if x.startswith('SP1 ')],finished='Total elapsed time:' in result.stdout)
        (d/'summary.json').write_text(json.dumps(row,indent=2)+'\n');print(json.dumps(row),flush=True)


if __name__ == "__main__":
    main()
