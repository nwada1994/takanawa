"""Probe the RIGU component count in the 1566848 input, sequentially."""
from pathlib import Path
import re
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path('out/rigu-components')

def main():
    base = (OUT/'source/t.ins').read_text()
    hkl = (OUT/'source/t.hkl').read_text()
    base = base.replace('RIGU .00102 .008 C1 C2', 'RIGU .004 .008 S1 O2')
    cases = {'original': base, 'delu': base.replace('RIGU .004 .008', 'DELU .01 .01')}
    # Keep the original geometry and vary the two SFAC identities independently.
    expanded = base.replace('SFAC C H N O S', 'SFAC C H N O S P SI CL BR FE')
    expanded = expanded.replace('UNIT 60 44 4 12 4', 'UNIT 60 44 4 12 4 4 4 4 4 4')
    for label, index in [('C',1),('N',3),('O',4),('P',6),('Si',7),('Cl',8),('Br',9),('Fe',10)]:
        cases['element_'+label] = re.sub(r'(?m)^S1\s+5\s+', 'S1 %d ' % index, expanded)
    cases['oxygen_to_sulfur'] = re.sub(r'(?m)^O2\s+4\s+', 'O2 5 ', base)
    for first, ia, second, ib in [('S',5,'C',1),('S',5,'N',3),('P',6,'C',1),('P',6,'N',3),('Cl',8,'P',6),('Fe',10,'Cl',8),('O',4,'C',1),('N',3,'O',4)]:
        item = re.sub(r'(?m)^S1\s+5\s+', 'S1 %d ' % ia, expanded)
        cases['pair_'+first+'_'+second] = re.sub(r'(?m)^O2\s+4\s+', 'O2 %d ' % ib, item)
    # Change only SFAC position, leaving element identities unchanged.
    reordered = base.replace('SFAC C H N O S', 'SFAC S H N O C').replace('UNIT 60 44 4 12 4', 'UNIT 4 44 4 12 60')
    reordered = re.sub(r'(?m)^([A-Za-z][A-Za-z0-9]*\s+)([15])(\s+[-.0-9]+\s+[-.0-9]+\s+[-.0-9]+\s+[-.0-9]+\s+[-.0-9]+)', lambda m: m.group(1)+('5' if m.group(2)=='1' else '1')+m.group(3), reordered)
    cases['sfac_reordered'] = reordered
    # A forced bond in different directions, with all original U values unchanged.
    for label, xyz in [('x',(.37,.678830,.702766)),('z',(.262922,.678830,.82))]:
        def rotate(m):
            fields=m.group(0).split()
            fields[2:5]=['%.6f'%v for v in xyz]
            return ' '.join(fields)
        item = re.sub(r'(?m)^O2\s+4\s+[^\n]+', rotate, base)
        item = re.sub(r'(?m)^(?:AFIX\s+.*|H\w+\s+2\s+.*)\n', '', item)
        cases['direction_'+label] = item.replace('FVAR ', 'BIND S1 O2\nFVAR ',1)
    # Geometry, coordination, order and ADP probes.
    cases['bind'] = base.replace('FVAR ', 'BIND S1 O2\nFVAR ', 1)
    cases['free'] = base.replace('FVAR ', 'FREE S1 O2\nFVAR ', 1)
    cases['reverse_pair'] = base.replace('S1 O2\n', 'O2 S1\n')
    for d in (.5, .8, 1.2, 1.5):
        def move(m):
            fields=m.group(0).split()
            a=[.262922,.678830,.702766]
            b=[float(x) for x in fields[2:5]]
            fields[2:5]=['%.6f'%(x+d*(y-x)) for x,y in zip(a,b)]
            return ' '.join(fields)
        cases['distance_'+str(d)] = re.sub(r'(?m)^O2\s+4\s+[^\n]+', move, base)
    for name, ins in cases.items():
        ins = shelxl.edited(ins, ls_cycles=0, add=['MORE 3'])
        result = survey.run_one(OUT/'shelxl',name,ins,hkl,reuse=True)
        lst=(OUT/'shelxl'/name/'t.lst').read_text(encoding='latin-1')
        lines=[line.strip() for line in lst.splitlines() if re.search(r'(?:RIGU (?:zz|xz|yz)|DELU)\s+S1\s+O2',line)]
        print(name, result['n_restraints'], result['restrained_goof'], lines, flush=True)

if __name__ == '__main__':
    main()
