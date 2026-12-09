"""Compare cycle-1 esds with the cached deposited CCDC SHELXL listings."""
from pathlib import Path
from collections import Counter
import json
import probe_i28_scale as base
from takanawa.dev import compare
from takanawa.shelx import restraints as source

out=Path('out/rigu/ccdc')
for number in ('2333601','2506278'):
    saved=out/'shelxl'/f'{number}-1'
    text=(saved/'t.ins').read_text(encoding='latin1');hkl=(saved/'t.hkl').read_text(encoding='latin1')
    printed=base.printed_shifts((saved/'t.lst').read_text(encoding='latin1'))
    r=base.refinement(text,hkl);r.scale=r.model.free_variables[0]**2;r._setup();r._set_weighting();r.ls.build_up()
    su=compare.takanawa_su(r);labels=r._display_labels()
    values={(component+' '+label).upper():value for i,label in enumerate(labels) for component,value in su[i].items() if component != 'occ'}
    resolver=source.Resolver(r.model.ins)
    selected={ref.index for ins in source.read_instructions(r.model.ins) if ins.keyword=='RIGU'
              for sel in resolver.resolve(ins) for ref in sel.atoms}
    selected_labels={labels[i].upper() for i in selected}
    keys=[k for k in printed if k in values and printed[k][1]>=.0005]
    failures=[(k,printed[k][1],values[k]) for k in keys if abs(values[k]-printed[k][1])>.01*printed[k][1]+.000005]
    restricted=[k for k in keys if k.split(' ',1)[1] in selected_labels]
    restricted_fail=[x for x in failures if x[0].split(' ',1)[1] in selected_labels]
    result=dict(compared=len(keys),failures=len(failures),types=dict(Counter(k.split()[0] for k,_,_ in failures)),
                rigu_compared=len(restricted),rigu_failures=len(restricted_fail),examples=failures[:15],rigu_examples=restricted_fail[:15])
    (out/f'{number}-first-su.json').write_text(json.dumps(result,indent=2)+'\n')
    print(number,json.dumps(result),flush=True)
