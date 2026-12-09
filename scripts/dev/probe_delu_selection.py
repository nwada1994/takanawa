"""Observe DELU selections on bounded synthetic inputs, sequentially."""
from pathlib import Path
import re
import probe_restraints_survey as s
base = s.micro()
# Preserve atom records while inserting local state commands.
def before(text, atom, line):
    return text.replace('\n'+atom+' 1 ', '\n'+line+'\n'+atom+' 1 ', 1)
cases = {}
cases['residue_all'] = (before(before(base,'C1','RESI 1 AAA'),'C4','RESI 2 AAA'), ['DELU_1'])
cases['residue_star'] = (before(before(base,'C1','RESI 1 AAA'),'C4','RESI 2 AAA'), ['DELU_*'])
cases['part_positive'] = (before(before(before(base,'C2','PART 1'),'C3','PART 2'),'C4','PART 0'), ['DELU C1 > C5'])
cases['part_negative'] = (before(before(before(base,'C2','PART -1'),'C3','PART -2'),'C4','PART 0'), ['DELU C1 > C5'])
cases['hydrogen'] = (base.replace('SFAC C','SFAC C H').replace('UNIT 12','UNIT 10 2').replace('C2 1 ','H2 2 '), ['DELU C1 H2 C3 C4 C5'])
cases['eqiv'] = (base, ['EQIV $1 -X, -Y, -Z', 'DELU C1 C2_$1 C3 C4 C5'])
cases['overlap_reverse'] = (base, ['DELU .005 .006 C1 C2 C3', 'DELU .02 .04 C1 > C5'])
cases['overlap_13_12'] = (base, ['DELU .02 .04 C1 > C5', 'BIND C1 C3', 'DELU .005 .006 C1 C2 C3'])
special = base.replace('C1 1 0.142857143 0.133333333 0.125000000', 'C1 1 0 0 0').replace('C2 1 0.246428571 0.133333333 0.125000000', 'C2 1 0.103571429 0 0')
cases['special'] = (special, ['DELU C1 C2'])
riding = base.replace('SFAC C','SFAC C H').replace('UNIT 12','UNIT 12 2').replace('C3 1 ', 'AFIX 43\nH1 2 0.2 0.2 0.2 11 -1.2\nAFIX 0\nC3 1 ')
cases['riding_h'] = (riding, ['DELU C1 H1 C2 C3'])
for name, (text, cmds) in cases.items():
    hkl = s.probe.hkl_text(text, d_min=1.0, seed=14)
    ins = s.shelxl.edited(text, add=['MORE 3'] + cmds, ls_cycles=0)
    s.run_one(Path('out/delu/selection'), name, ins, hkl, reuse=True)
    lst = (Path('out/delu/selection')/name/'t.lst').read_text(encoding='latin-1')
    print(name, re.findall(r'^\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+DELU\s+(\S+)\s+(\S+)', lst, re.M), flush=True)
