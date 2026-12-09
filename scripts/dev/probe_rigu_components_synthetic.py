"""Compare component counts on forced synthetic element pairs."""
from pathlib import Path
import re
import probe_restraint_weight_rule as p
from takanawa import job
from takanawa.dev import shelxl

OUT = Path('out/rigu-components')

def main():
    text, hkl = p.micro_inputs(p.SITES, {0:(.22,.24,.26,.04,.05,.06), 1:(.34,.16,.16,-.03,-.04,-.05)}, 20)
    text = text.replace('SFAC C', 'SFAC C N O S P CL FE')
    text = re.sub(r'(?m)^UNIT .*$', 'UNIT 12 2 2 2 2 2 2', text)
    for name, a, b in [('cc',1,1),('so',4,3),('po',5,3),('pn',5,2),('ss',4,4),('fecl',7,6)]:
        ins = re.sub(r'(?m)^C1\s+1\s+', 'C1 %d ' % a, text)
        ins = re.sub(r'(?m)^C2\s+1\s+', 'C2 %d ' % b, ins)
        ins = shelxl.edited(ins, ls_cycles=0, add=['MORE 3','BIND C1 C2','RIGU .004 .008 C1 C2'])
        row = p.survey.run_one(OUT/'synthetic-shelxl',name,ins,hkl,reuse=True)
        td = OUT/'synthetic-takanawa'/name
        td.mkdir(parents=True,exist_ok=True)
        (td/'t.ins').write_text(ins,encoding='latin-1')
        (td/'t.hkl').write_text(hkl,encoding='latin-1')
        tk = job.refine_files(td/'t.ins',strict=True)
        print(name,'SHELXL',row['n_restraints'],'takanawa',tk.refinement.n_restraints,flush=True)

if __name__ == '__main__':
    main()
