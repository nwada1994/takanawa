"""SHELXL fitted fragments and six-hydrogen AFIX examples."""


def main():
    from pathlib import Path
    import json
    import sys
    from takanawa.dev import shelxl
    import probe_restraints_survey as survey
    p=survey.probe
    base=survey.micro().replace('L.S. 1','L.S. 1\nDAMP .7 .000000001')
    hkl=p.hkl_text(survey.micro(),d_min=1.0,seed=14)
    # Apply fitted shape to the six carbon atoms already in the input.
    cases={}
    for mn in (60,66,69):
        cases[f'hex_{mn}']=base.replace('C1 1 ',f'AFIX {mn}\nC1 1 ',1).replace('HKLF 4','AFIX 0\nHKLF 4')
    frag='FRAG 17\nA 1 0 0 0\nB 1 1.4 0 0\nC 1 1.4 1.4 0\nD 1 0 1.4 0\nE 1 -.7 .7 0\nF 1 .7 -.7 0\nFEND\n'
    for mn in (170,176):
        cases[f'frag_{mn}']=base.replace('C1 1 ',frag+f'AFIX {mn}\nC1 1 ',1).replace('HKLF 4','AFIX 0\nHKLF 4')
    cases['frag_176_zero'] = cases['frag_176'].replace('C6 1 0.428571429 0.333333333 0.312500000', 'C6 1 0 0 0')
    # A methyl and its neighbours, with three original and three generated coordinates.
    hbase=p.ins_text(1).replace('L.S. 1','L.S. 1\nDAMP .7 .000000001')
    hklh=p.hkl_text(p.ins_text(1),d_min=1,seed=3)
    # Add the neighbour needed by the staggered methyl geometry.
    for mn in (123,127,33,137,30,31,32,130,131,132):
        s=hbase.replace('AFIX 137',f'AFIX {mn}')
        if mn in (123,127):
            lines=s.splitlines(); idx=next(i for i,x in enumerate(lines) if x.startswith('H3C '))
            lines[idx+1:idx+1]=[f'H3{letter} 2 0 0 0 10.5 -1.5' for letter in 'DEF']
            for i in range(idx-2,idx+1): lines[i]=lines[i].replace('11.0 -1.5','10.5 -1.5')
            s='\n'.join(lines)+'\n'
        cases[f'h_{mn}']=s
        if mn in (123,33,30,31,32):
            cases[f'h_{mn}_connected'] = s.replace('C2 1 ', 'C4 1 .35000 .25000 .55000 11 .04\nC2 1 ', 1)
    out=Path('out/constraints-survey/afix');out.mkdir(parents=True,exist_ok=True)
    for name in sys.argv[1:] or cases:
     d=out/name;d.mkdir(exist_ok=True);(d/'t.ins').write_text(cases[name]);(d/'t.hkl').write_text(hklh if name.startswith('h_') else hkl)
     for suffix in ('res','lst','fcf'): (d/f't.{suffix}').unlink(missing_ok=True)
     r=shelxl.run(d.resolve(),'t',flags=('-t1',),mem='2g',timeout=240);(d/'stdout.txt').write_text(r.stdout+r.stderr)
     lst=(d/'t.lst').read_text(encoding='latin-1') if (d/'t.lst').exists() else ''
     res=(d/'t.res').read_text(encoding='latin-1') if (d/'t.res').exists() else ''
     parsed=shelxl.read_listing(lst)
     import re
     row=dict(name=name,returncode=r.returncode,errors=parsed.errors,goof=parsed.goof,count=re.findall(r'\d+ parameters refined using\s+\d+ restraints',res),finished='Total elapsed time:' in r.stdout)
     (d/'summary.json').write_text(json.dumps(row,indent=2)+'\n');print(json.dumps(row),flush=True)


if __name__ == "__main__":
    main()
