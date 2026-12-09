"""Collect automatic-connectivity ordering observations, with checked SHELXL runs."""
from pathlib import Path
import json
import math
import re
import probe_restraints_survey as p

OUT = Path('out/restraint-order/auto-p1')

def polygon(n, radius=1.4):
    return [(5+radius*math.cos(2*math.pi*i/n), 5+radius*math.sin(2*math.pi*i/n), 5) for i in range(n)]

shapes = {
 'chain': [(2+1.4*i, 3, 3) for i in range(5)],
 'branch': [(5,5,5),(6.4,5,5),(3.6,5,5),(5,6.4,5),(5,3.6,5)],
 'triangle': polygon(3,.82)+[(2,2,2),(9,9,9)],
 'square': polygon(4,1.0)+[(9,9,9)],
 'pentagon': polygon(5,1.2),
 'hexagon': polygon(6,1.4),
 'fused': [(4,5,5),(5.4,5,5),(4.7,6.21,5),(4.7,3.79,5),(8,8,8)],
}
orders = [(0,1,2,3,4),(2,0,4,1,3),(4,3,2,1,0),(1,3,0,4,2)]

def make(shape, order):
    sites=shapes[shape]; order=[i for i in order if i<len(sites)]+list(range(5,len(sites)))
    base=p.micro(); lines=base.splitlines(); start=next(i for i,s in enumerate(lines) if s.startswith('C1 1 ')); end=next(i for i,s in enumerate(lines) if s=='HKLF 4')
    atom=[]
    for i in order:
        x,y,z=(v/14 for v in sites[i]); u=.02+i*.005
        atom += [f'C{i+1} 1 {x:.9f} {y:.9f} {z:.9f} 11 {u:.5f} {u+.01:.5f} =', f' {u+.02:.5f} .002 .003 -.001']
    lines[start:end]=atom
    base='\n'.join(lines).replace('14 15 16 90 90 90','14 14 14 90 90 90').replace('LATT 1','LATT -1').replace('UNIT 12', f'UNIT {len(sites)}')+'\n'
    return p.shelxl.edited(base,ls_cycles=0,add=['MORE 3','BOND','CONF','DELU .01 .02','SIMU .004 .008 3','RIGU .004 .008'])

def main():
    hkl=p.probe.hkl_text(make('chain',orders[0]),d_min=1.0,seed=14)
    for shape in shapes:
        for k,order in enumerate(orders):
            name=f'{shape}_{k}'; ins=make(shape,order)
            p.run_one(OUT,name,ins,hkl,reuse=True)
            lst=(OUT/name/'t.lst').read_text(encoding='latin-1')
            (OUT/name/'extract.txt').write_text('\n'.join(line for line in lst.splitlines() if any(s in line for s in ['DELU','SIMU','RIGU','Covalent radii','Bond lengths','Bond angles','Torsion angles']))+'\n')
if __name__=='__main__': main()
