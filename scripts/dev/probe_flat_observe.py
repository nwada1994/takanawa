"""Bounded sequential SHELXL observations for FLAT."""
from pathlib import Path
import json
import shutil
import sys
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path(__file__).resolve().parents[2] / 'out/flat/observe'

def main():
    base = survey.micro()
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
    cases = {
        'n8': (base.replace('HKLF 4', 'C7 1 .18 .26 .2 11 .04\nC8 1 .31 .24 .17 11 .04\nHKLF 4'), ['FLAT C1 C2 C3 C4 C5 C6 C7 C8']),
        'riding': (base.replace('SFAC C', 'SFAC C H').replace('UNIT 12', 'UNIT 12 2').replace(' 0.041000 0.004000 0.001000 0.001000\n', ' 0.041000 0.004000 0.001000 0.001000\nAFIX 13\nH1 2 0.303571429 0.213333333 0.200000000 11 -1.2\nAFIX 0\n'), ['FLAT C1 C2 C3 C4 H1']),
        'special': (base.replace('LATT 1', 'LATT 1\nSYMM -x,y,-z').replace('C3 1 0.303571429 0.213333333 0.136250000', 'C3 1 0 0.213333333 0'), ['FLAT C1 C2 C3 C4 C5']),
        'all_res': (base.replace('C1 1', 'RESI 1 LIG\nC1 1'), ['FLAT_* C1 C2 C3 C4 C5']),
        'threshold2': (base, ['FLAT .15 C1 C2 C3 C4']),
        'threshold3': (base, ['FLAT .095 C1 C2 C3 C4']),
        'threshold4': (base, ['FLAT .07 C1 C2 C3 C4']),
        'n4': (base, ['FLAT C1 C2 C3 C4']),
        'n5': (base, ['FLAT C1 C2 C3 C4 C5']),
        'n6': (base, ['FLAT C1 C2 C3 C4 C5 C6']),
        'shuffled': (base, ['FLAT C5 C3 C1 C4 C2 C6']),
        'duplicate_atom': (base, ['FLAT C1 C1 C3 C4 C5']),
        'short': (base, ['FLAT C1 C2 C3']),
        'collinear': (base.replace('C3 1 0.303571429 0.213333333 0.136250000', 'C3 1 0.350000000 0.133333334 0.125000000'), ['FLAT C1 C2 C3 C4 C5']),
        'defs': (base, ['DEFS .03 .2 .005 .06', 'FLAT C1 C2 C3 C4 C5']),
        'sigma': (base, ['FLAT .03 C1 C2 C3 C4 C5']),
        'zero': (base, ['FLAT 0 C1 C2 C3 C4 C5']),
        'negative': (base, ['FLAT -.1 C1 C2 C3 C4 C5']),
        'floor': (base, ['FLAT .00001 C1 C2 C3 C4 C5']),
        'duplicate': (base, ['FLAT C1 C2 C3 C4 C5', 'FLAT C1 C2 C3 C4 C5']),
        'residue': (base.replace('C1 1', 'RESI 1 LIG\nC1 1'), ['FLAT_LIG C1 C2 C3 C4 C5']),
        'range': (base, ['FLAT C1 > C5']),
        'eqiv': (base.replace('C4 1 0.392857143 0.206666667 0.125000000', 'C4 1 0.607142857 0.793333333 0.875000000'), ['EQIV $1 -x,-y,-z', 'FLAT C1 C2 C3 C4_$1 C5']),
        'part': (base.replace('C2 1', 'PART 1\nC2 1').replace('C4 1', 'PART 2\nC4 1').replace('C5 1', 'PART 0\nC5 1'), ['FLAT C1 C2 C3 C4 C5']),
    }
    unknown = set(sys.argv[1:]) - cases.keys()
    if unknown: raise SystemExit('Unknown cases: '+str(unknown))
    OUT.mkdir(parents=True, exist_ok=True)
    results = {}
    for name, (text, commands) in cases.items():
        if len(sys.argv)>1 and name not in sys.argv[1:]: continue
        directory = OUT/name
        if directory.exists(): shutil.rmtree(directory)
        directory.mkdir()
        (directory/'t.ins').write_text(shelxl.edited(text, ls_cycles=0, add=([] if name.startswith('threshold') else ['MORE 3'])+commands), encoding='latin-1')
        (directory/'t.hkl').write_text(hkl, encoding='latin-1')
        result = shelxl.run(directory.resolve(), 't', flags=('-t1',), mem='2g', timeout=240)
        (directory/'stdout.txt').write_text(result.stdout+result.stderr)
        if result.returncode or not (directory/'t.lst').exists(): raise RuntimeError((name,result.returncode,result.stdout,result.stderr))
        lst = (directory/'t.lst').read_text(encoding='latin-1')
        parsed = shelxl.read_listing(lst)
        results[name] = dict(errors=parsed.errors, restraints=parsed.n_restraints, goof=parsed.goof, restrained_goof=parsed.restrained_goof)
        print(name, json.dumps(results[name]), flush=True)
    (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')

if __name__ == '__main__': main()
