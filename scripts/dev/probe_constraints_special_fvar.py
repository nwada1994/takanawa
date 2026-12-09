"""Observe free-variable ADPs and shared ADPs on a twofold axis."""


def main():
    from pathlib import Path
    import json
    import re
    import sys
    from takanawa.dev import shelxl
    import probe_restraints_survey as survey
    base=survey.micro().replace('LATT 1','LATT -1\nSYMM -X,Y,-Z').replace('L.S. 1','L.S. 1\nDAMP .7 .000000001').replace('FVAR .8','FVAR .8 .04')
    hkl=survey.probe.hkl_text(base,d_min=1.2,seed=14)
    line=next(x for x in base.splitlines() if x.startswith('C1 1 '))
    axis=re.sub(r'^C1 1 \S+ \S+ \S+', 'C1 1 0 .18 0', line)
    s=base.replace(line,axis)
    cases={
     'axis_u11_fv':s.replace(axis,axis.replace('11 0.025000','11 21.0')),
     'axis_u23_fv':s.replace('0.045000 0.002000 0.003000 -0.001000','0.045000 21.0 0.003000 -0.001000',1),
     'axis_u11_fixed':s.replace(axis,axis.replace('11 0.025000','11 10.025')),
     'axis_eadp':s.replace('C1 1 ','EADP C1 C2\nC1 1 ',1),
    }
    out=Path('out/constraints-survey/special-fvar');out.mkdir(parents=True,exist_ok=True)
    for name in sys.argv[1:] or cases:
     d=out/name;d.mkdir(exist_ok=True);(d/'t.ins').write_text(cases[name]);(d/'t.hkl').write_text(hkl)
     for suffix in ('res','lst','fcf'): (d/f't.{suffix}').unlink(missing_ok=True)
     r=shelxl.run(d.resolve(),'t',flags=('-t1',),mem='2g',timeout=240);(d/'stdout.txt').write_text(r.stdout+r.stderr)
     lst=(d/'t.lst').read_text(encoding='latin-1') if (d/'t.lst').exists() else ''
     res=(d/'t.res').read_text(encoding='latin1') if (d/'t.res').exists() else ''
     parsed=shelxl.read_listing(lst)
     row=dict(name=name,returncode=r.returncode,errors=parsed.errors,atom=[l for l in res.splitlines() if l.startswith(('C1 ','FVAR'))],count=re.findall(r'\d+ parameters refined using\s+\d+ restraints',res),finished='Total elapsed time:' in r.stdout)
     (d/'summary.json').write_text(json.dumps(row,indent=2)+'\n');print(json.dumps(row),flush=True)


if __name__ == "__main__":
    main()
