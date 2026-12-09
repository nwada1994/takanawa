"""Discriminate residue expansion and symmetry-image table ordering."""
import argparse
import json
from pathlib import Path
import re

import probe_restraint_combo_synthetic as base
import probe_restraints_survey as survey
from takanawa.dev import shelxl

OUT = Path('out/restraint-combinations/order')


def residue_base(numbers=(20,3,10)):
    text, hkl = base.case('90 90 90',0,drop=('DFIX','DANG','SADI','FLAT','CHIV','SIMU','ISOR','BIND'))
    lines=[]
    for line in text.splitlines():
        match=re.match(r'C(\d+) 1 ',line)
        if match:
            n=int(match[1])-1
            if n%4==0:
                lines.append('RESI %d %s' % (numbers[n//4], 'LIG' if n//4 != 1 else 'OTH'))
            line=re.sub(r'^C\d+', 'C%d' % (n%4+1),line)
        lines.append(line)
    return '\n'.join(lines)+'\n',hkl


def cases():
    text,hkl=residue_base()
    for kind in ('DFIX','DANG'):
        yield kind+'_deferred',text,hkl,[
            kind+' 1.31 .031 C1_20 C2_20',kind+'_* 1.72 .042 C1 C2',
            kind+'_LIG 1.83 .053 C2 C3',kind+' 2.14 .064 C3_3 C4_3']
        yield kind+'_pairs',text,hkl,[kind+'_* 1.72 .042 C1 C2 C3 C4',
                                    kind+'_* 1.83 .053 C2 C3 C1 C4']
    yield 'sadi_deferred',text,hkl,['SADI_* .042 C1 C2 C3 C4',
        'SADI .031 C1_20 C3_20 C2_20 C4_20',
        'SADI_LIG .053 C1 C4 C2 C3']
    yield 'sadi_explicit',text,hkl,['SADI .031 C1_20 C2_20 C3_20 C4_20',
        'SADI .053 C1_3 C2_3 C3_3 C4_3', 'SADI .042 C1_10 C2_10 C3_10 C4_10']
    eq=['EQIV $1 1-X,1-Y,1-Z','EQIV $2 1+X,Y,Z']
    commands=['DFIX_20 4 .21 C1 C2_$1','DANG_3 5 .22 C1 C2_$2',
              'DANG_20 2.3 .06 C1 C3','DFIX_3 1.7 .05 C2 C3',
              'DFIX_10 6 .23 C2_$1 C3','DANG_10 3.1 .07 C1 C4',
              'DFIX_20 1.8 .04 C3 C4','DANG_3 7 .24 C3 C4_$1',
              'SADI_10 .12 C1 C2 C3 C4','SADI_20 .13 C1 C2_$1 C3 C4']
    yield 'eqiv',text,hkl,eq+commands
    yield 'eqiv_reverse',text,hkl,eq+commands[::-1]
    yield 'eqiv_both',text,hkl,eq+[
        'DFIX_20 2 .05 C1_$1 C2_$1', 'DANG_20 2 .05 C3_$2 C4_$2',
        'DFIX_20 3 .06 C3 C4', 'SADI_3 .02 C1_$1 C2_$1 C3 C4']
    # Mixed distance targets and sigmas distinguish source order from grouping.
    yield 'group_targets',text,hkl,[
        'DFIX_20 1.8 .04 C1 C2','DFIX_20 1.7 .03 C2 C3',
        'DFIX_3 1.8 .04 C1 C2','DFIX_3 1.7 .03 C2 C3',
        'DANG_20 1.8 .04 C3 C4','DFIX_10 1.8 .06 C3 C4']

    yield 'sort_keys',text,hkl,[
        'DFIX_20 2.8 .03 C1 C2', 'DFIX_20 1.9 .05 C2 C3',
        'DFIX_3 2.8 .06 C1 C2', 'DFIX_3 1.8 .07 C2 C3',
        'DFIX_10 2.8 .03 C3 C4', 'DFIX_20 2.8 .01 C3 C4',
        'DANG_20 3.8 .04 C1 C3', 'DANG_3 2.9 .02 C1 C3',
        'DANG_10 3.8 .02 C1 C3']
    yield 'eqiv_sort',text,hkl,eq+[
        'DANG_20 8 .31 C1 C2_$1', 'DFIX_3 4 .35 C1 C2_$2',
        'DFIX_10 8 .29 C2_$1 C3','DANG_3 6 .24 C3 C4_$1',
        'DFIX_20 8 .31 C3 C4_$2', 'SADI_10 .12 C1 C2_$1 C3 C4',
        'SADI_20 .15 C1 C2 C3 C4']
    yield 'sadi_same_sigma',text,hkl,[
        'SADI_* .042 C1 C2 C3 C4','SADI .042 C1_20 C3_20 C2_20 C4_20']
    yield 'same_target_mixed',text,hkl,[
        'DFIX_20 2.4 .04 C1 C2', 'DANG_3 2.4 .04 C1 C2',
        'DFIX_10 2.4 .03 C1 C2', 'DANG_20 2.4 .03 C3 C4']

    yield 'type_vs_target',text,hkl,[
        'DFIX_20 3.4 .05 C1 C2', 'DANG_3 1.2 .06 C1 C2',
        'DFIX_10 -4.1 .07 C3 C4', 'DANG_10 .8 .08 C1 C3']
    yield 'image_vs_target',text,hkl,eq+[
        'DFIX_20 1.1 .11 C1 C2_$1','DANG_20 1.2 .12 C3 C4_$2',
        'DFIX_3 4.2 .13 C1 C2', 'DANG_3 3.8 .14 C3 C4',
        'DFIX_10 1.1 .11 C1 C2', 'DANG_10 1.2 .12 C3 C4']
    yield 'explicit_vs_star',text,hkl,[
        'DFIX_* 1.8 .04 C1 C2 C3 C4', 'DFIX_3 1.8 .04 C2 C3',
        'DFIX_LIG 1.8 .04 C1 C3', 'DFIX_10 1.8 .04 C2 C4']
    yield 'star_sadi_equal',text,hkl,[
        'SADI_* .04 C1 C2 C3 C4', 'SADI_* .04 C1 C3 C2 C4',
        'SADI .04 C1_20 C4_20 C2_20 C3_20']


def run(name,text,hkl,commands,reuse=False):
    text=shelxl.edited(text,add=commands)
    survey.run_one(OUT/'shelxl',name,text,hkl,reuse)
    content=(OUT/'shelxl'/name/'t.lst').read_text(encoding='latin-1')
    summary=content.split(' Summary of restraints for',1)[1].split(' Reflections read',1)[0]
    block=re.search(r' Disagreeable restraints before cycle\s+1\n.*? Summary of restraints applied',content,re.S)
    if block is None:
        raise RuntimeError('Missing table '+name)
    table=[line for line in block[0].splitlines() if re.search(r'    (?:D(?:FIX|ANG)|SAME/SADI) ',line)]
    print(name,flush=True)
    print(summary,flush=True)
    print('\n'.join(table),flush=True)
    report=dict(name=name,commands=commands,summary=summary,rows=table)
    (OUT/(name+'.json')).write_text(json.dumps(report,indent=2)+'\n')
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--reuse',action='store_true')
    parser.add_argument('--cases',nargs='*')
    args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    reports=[run(n,t,h,c,args.reuse) for n,t,h,c in cases() if not args.cases or n in args.cases]
    (OUT/'results.json').write_text(json.dumps(reports,indent=2)+'\n')
