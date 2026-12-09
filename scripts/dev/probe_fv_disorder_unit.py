"""Compare takanawa with original and changed UNIT for one disorder control."""
from pathlib import Path
import re
import json
from takanawa import job
root=Path(str(Path.home()) + '/claude/takanawa/.claude/worktrees/sump/out/sump/candidates/shelxl/2023204_control')
text=(root/'t.ins').read_text(encoding='latin-1')
hkl=(root/'t.hkl').read_text(encoding='latin-1')
results={}
for name,content in [('original',text),('changed',re.sub(r'^UNIT .*$', 'UNIT 1 1 1 1 1',text,flags=re.M))]:
    path=Path('out/fv-disorder/tk_unit')/name
    path.mkdir(parents=True,exist_ok=True)
    (path/'t.ins').write_text(content,encoding='latin-1')
    (path/'t.hkl').write_text(hkl,encoding='latin-1')
    tk=job.refine_files(path/'t.ins',strict=True)
    xs=tk.refinement.model.xray_structure
    results[name]={'fvar':tk.refinement.free_variables(),'goof':tk.final.goof,'scale':tk.final.scale,
                   'atoms':[(s.label,list(s.site),s.occupancy,list(s.u_star),s.u_iso) for s in xs.scatterers()]}
    print(name,results[name]['fvar'],results[name]['goof'],flush=True)
print('numerical results identical',results['original']==results['changed'],flush=True)
(Path('out/fv-disorder')/'unit.json').write_text(json.dumps(results,indent=2)+'\n')
