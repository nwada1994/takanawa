"""Observe shared parameters interacting with a riding methyl group."""


def main():
    from pathlib import Path
    import json
    import re
    import sys
    from takanawa.dev import shelxl
    import probe_restraints_survey as survey
    p=survey.probe
    base=p.ins_text(1).replace('L.S. 1','L.S. 1\nDAMP .7 .000000001')
    hkl=p.hkl_text(p.ins_text(1),d_min=1,seed=3)
    cases={name:base.replace('CO1 5 ',command+'\nCO1 5 ',1) for name,command in {
     'eadp_parent':'EADP C2 C3', 'eadp_h_mixed':'EADP C3 H3A',
     'exyz_h_parent':'EXYZ C3 H3A'}.items()}
    out=Path('out/constraints-survey/interactions');out.mkdir(parents=True,exist_ok=True)
    for name in sys.argv[1:] or cases:
     d=out/name;d.mkdir(exist_ok=True);(d/'t.ins').write_text(cases[name]);(d/'t.hkl').write_text(hkl)
     for suffix in ('res','lst','fcf'): (d/f't.{suffix}').unlink(missing_ok=True)
     r=shelxl.run(d.resolve(),'t',flags=('-t1',),mem='2g',timeout=240);(d/'stdout.txt').write_text(r.stdout+r.stderr)
     lst=(d/'t.lst').read_text(encoding='latin-1') if (d/'t.lst').exists() else ''
     res=(d/'t.res').read_text(encoding='latin-1') if (d/'t.res').exists() else ''
     parse=shelxl.read_listing(lst)
     row=dict(name=name,returncode=r.returncode,errors=parse.errors,count=re.findall(r'\d+ parameters refined using\s+\d+ restraints',res),goof=parse.goof,finished='Total elapsed time:' in r.stdout)
     (d/'summary.json').write_text(json.dumps(row,indent=2)+'\n');print(json.dumps(row),flush=True)


if __name__ == "__main__":
    main()
