"""Compare exact special positions in several crystal systems."""


def main():
    from pathlib import Path
    import json
    import re
    import sys
    from takanawa.dev import shelxl
    from takanawa.shelx import build
    from cctbx import sgtbx
    import probe_restraints_survey as survey
    base=survey.micro().replace('LATT 1','LATT -1').replace('L.S. 1','L.S. 1\nDAMP .7 .000000001')
    configs={
     'orth':('SYMM -X,-Y,Z\nSYMM -X,Y,-Z','0 0 0',None),
     'mono':('SYMM -X,Y,-Z','0 .18 0',None),
     'trig':('SYMM -Y,X-Y,Z','0 0 .2','CELL .71073 14 14 16 90 90 120'),
     'hex':('SYMM X-Y,X,Z','0 0 .2','CELL .71073 14 14 16 90 90 120'),
     'cubic':('SYMM -X,-Y,Z\nSYMM -X,Y,-Z\nSYMM Z,X,Y','0 0 0','CELL .71073 14 14 14 90 90 90'),
    }
    out=Path('out/constraints-survey/symmetry');out.mkdir(parents=True,exist_ok=True)
    for name in sys.argv[1:] or configs:
     sym,site,cell=configs[name]
     group={'orth':'P 2 2 2','mono':'P 2','trig':'P 3','hex':'P 6','cubic':'P 2 3'}[name]
     sym='\n'.join('SYMM '+op.as_xyz() for op in sgtbx.space_group_info(group).group().all_ops()[1:])
     s=base.replace('LATT -1','LATT -1\n'+sym)
     if cell:s=s.replace('CELL .71073 14 15 16 90 90 90',cell)
     hkl=survey.probe.hkl_text(s,d_min=1.2,seed=14)
     atom=next(l for l in s.splitlines() if l.startswith('C1 1 '))
     special=re.sub(r'^C1 1 \S+ \S+ \S+', 'C1 1 '+site, atom)
     s=s.replace(atom,special)
     xs=build.build(s).xray_structure
     ops=xs.site_symmetry_table().get(0)
     d=out/name;d.mkdir(exist_ok=True);(d/'t.ins').write_text(s);(d/'t.hkl').write_text(hkl)
     for suffix in ('res','lst','fcf'): (d/f't.{suffix}').unlink(missing_ok=True)
     r=shelxl.run(d.resolve(),'t',flags=('-t1',),mem='2g',timeout=240);(d/'stdout.txt').write_text(r.stdout+r.stderr)
     lst=(d/'t.lst').read_text(encoding='latin-1') if (d/'t.lst').exists() else ''
     res=(d/'t.res').read_text(encoding='latin-1') if (d/'t.res').exists() else ''
     parse=shelxl.read_listing(lst)
     special_block=re.search(r'Special position constraints for C1\s*\n([^\n]+)',lst)
     row=dict(name=name,returncode=r.returncode,errors=parse.errors,site_independent=ops.site_constraints().n_independent_params(),adp_independent=ops.adp_constraints().n_independent_params(),shelxl=special_block.group(1).strip() if special_block else None,count=re.findall(r'\d+ parameters refined using\s+\d+ restraints',res),finished='Total elapsed time:' in r.stdout)
     (d/'summary.json').write_text(json.dumps(row,indent=2)+'\n');print(json.dumps(row),flush=True)


if __name__ == "__main__":
    main()
