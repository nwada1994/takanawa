"""Observe RIGU thresholds and original versus effective sigma."""
from pathlib import Path
import re
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

OUT = Path('out/restraint-table-2/rigu/boundaries')
def main():
    for name, distance, a, b, more in [
        ('below', 1.45, (.0426,.0426,.0426,0,0,0), (.0374,.0374,.0374,0,0,0), []),
        ('above', 1.45, (.0428,.0428,.0428,0,0,0), (.0372,.0372,.0372,0,0,0), []),
        ('capped', .4, (.4,.4,.4,0,0,.38), (.02,.02,.02,0,0,0), ['MORE 3','BIND C1 C2']),
    ]:
        sites = p.SITES.copy(); sites[1] = sites[0] + (distance, 0, 0)
        base, hkl = p.micro_inputs(sites, {0:a, 1:b}, 20)
        text = shelxl.edited(base, ls_cycles=0, add=more + ['RIGU .001 .001 C1 C2'])
        p.survey.run_one(OUT/'shelxl', name, text, hkl)
        lst = (OUT/'shelxl'/name/'t.lst').read_text(encoding='latin-1')
        print(name)
        for line in lst.splitlines():
            if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b',line) or line.startswith(('       Number', ' rms sigma', ' rms deviation')):
                print(line)
if __name__ == '__main__': main()
