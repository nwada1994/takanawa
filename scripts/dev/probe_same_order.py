"""Collect checked, sequential SAME ordering observations (development only).

PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_same_order.py train
Every run uses takanawa.dev.shelxl.run via the checked survey runner.
"""
from __future__ import annotations
import argparse
import json
import math
import random
import re
import hashlib
from pathlib import Path
import probe_restraints_survey as survey

OUT = Path('out/same-order')

def polygon(n):
    radius = 1.4 / (2 * math.sin(math.pi/n))
    return [(radius*math.cos(2*math.pi*i/n), radius*math.sin(2*math.pi*i/n), 0) for i in range(n)]

SHAPES = {
    'chain3': [(1.4*i, .18*(i%2), .08*(i%3)) for i in range(3)],
    'chain4': [(1.4*i, .18*(i%2), .08*(i%3)) for i in range(4)],
    'chain5': [(1.4*i, .18*(i%2), .08*(i%3)) for i in range(5)],
    'chain7': [(1.4*i, .18*(i%2), .08*(i%3)) for i in range(7)],
    'triangle': polygon(3), 'square': polygon(4), 'pentagon': polygon(5),
    'hexagon': polygon(6), 'heptagon': polygon(7),
    'branch3': [(0,0,0),(1.45,0,0),(-.71,1.22,0),(-.71,-1.22,0)],
    'branch4': [(0,0,0),(1.4,0,0),(-1.4,0,0),(0,1.4,0),(0,-1.4,0)],
    'tbranch': [(0,0,0),(1.4,0,0),(2.8,0,0),(1.4,1.4,0),(1.4,2.8,0)],
    'fused': [(0,0,0),(1.4,0,0),(.7,1.21,0),(.7,-1.21,0),(2.8,0,0)],
    'disconnected': [(0,0,0),(1.4,0,0),(0,4,0),(1.4,4,0),(2.8,4,0)],
    'external': [(0,0,0),(1.4,0,0),(2.8,0,0),(2.8,1.4,0),(4.2,1.4,0)],
}

def make(shape='chain5', seed=1, mode='base', copies=2):
    rng = random.Random(seed)
    sites = SHAPES[shape]
    n = len(sites)
    order = list(range(n))
    if mode in ('target_shuffle','both_shuffle','residue_shuffle'):
        rng.shuffle(order)
    if shape == 'external':
        order = [0,2,3,4,1]
    ref_order = [0,2,3,4] if shape == 'external' else list(range(n))
    if mode in ('ref_shuffle','both_shuffle'):
        rng.shuffle(ref_order)
    if mode == 'reverse':
        ref_order.reverse()
    resi = mode.startswith('residue') or mode.startswith('suffix')
    coords = {}; atom_order = []; fragments=[]
    header = ['TITL SAME order synthetic '+shape+' '+mode, 'CELL .71073 40 40 40 90 90 90',
              'ZERR 1 .001 .001 .001 0 0 0', 'LATT -1','SFAC C','DISP C 0 0 0',
              'UNIT '+str(n*copies),'L.S. 0','WGHT .03 .5','FVAR .8','MORE 3','BOND']
    body=[]; commands=[]
    def label(k,i):
        return f'C{i+1}_{k+1}' if resi else f'{chr(65+k)}{i+1}'
    for k in range(copies):
        if resi: body.append(f'RESI {k+1} LIG')
        seq = order if k else list(range(n))
        if k:
            refs = [label(0,i) for i in ref_order]
            if mode == 'reverse_range':
                refs = [label(0,n-1),'<',label(0,0)]
            if mode == 'range':
                refs = [label(0,0),'>',label(0,n-1)]
            suffix = {'suffix_star':'_*','suffix_class':'_LIG','suffix_number':f'_{k+1}'}.get(mode,'')
            if suffix: refs=[f'C{i+1}_1' for i in ref_order]
            line = 'SAME'+suffix+' .02 .04 '+' '.join(refs)
            body.append(line)
            commands.append(dict(kind='same',reference=[label(0,i) for i in (list(reversed(range(n))) if mode=='reverse_range' else ref_order)],
                                 target=[label(k,i) for i in seq[:len(ref_order)]],sigmas=[.02,.04],suffix=suffix))
            if mode == 'duplicate': body.append(line); commands.append(commands[-1].copy())
        for i in seq:
            site=sites[i]
            # Distinct, deterministic perturbations eliminate geometric ties.
            p=[site[d]*(1+.027*k)+rng.uniform(-.045,.045)+8+10*k if d==2
               else site[d]*(1+.027*k)+rng.uniform(-.045,.045)+8 for d in range(3)]
            atom=label(k,i); coords[atom]=[round(x/40,9)*40 for x in p]; atom_order.append(atom)
            body.append(f'{atom.split("_")[0]} 1 '+ ' '.join(f'{x/40:.9f}' for x in p)+' 11 .035')
        fragments.append([label(k,i) for i in seq])
    if mode in ('sadi_first','sadi_last','sadi_bridge','different_sigma'):
        a,b=fragments[0][:2]; c,d=fragments[0][1:3]
        sigma=.03 if mode=='different_sigma' else .02
        pairs=[[a,b],[c,d]]
        if mode == 'sadi_bridge': pairs.append(fragments[1][:2])
        line=f'SADI {sigma} '+' '.join(x for p in pairs for x in p)
        command=dict(kind='sadi',pairs=pairs,sigma=sigma)
        if mode=='sadi_last': body.append(line);commands.append(command)
        else: header.append(line); commands.insert(0,command)
    # Residue zero and different reference geometry are independent probes.
    if mode == 'ref_different':
        for atom in fragments[0]:
            coords[atom][0] += .13*int(atom[1:])**2
        for idx,line in enumerate(body):
            if line.startswith('A'):
                name=line.split()[0];body[idx]=name+' 1 '+' '.join(f'{x/40:.9f}' for x in coords[name])+' 11 .035'
    ins='\n'.join(header+body+['HKLF 4','END',''])
    return ins,dict(family=shape,mode=mode,seed=seed,order=atom_order,coords=coords,commands=commands,more=3)

def cases(split):
    if split=='train':
        for i,shape in enumerate(SHAPES):
            for j,mode in enumerate(('base','ref_shuffle','target_shuffle')):
                yield f'{shape}_{mode}',make(shape,100+i*7+j,mode)
        for i,mode in enumerate(('both_shuffle','reverse','range','reverse_range','duplicate','sadi_first','sadi_last','sadi_bridge','different_sigma','ref_different','residue','residue_shuffle','suffix_star','suffix_class','suffix_number')):
            yield 'state_'+mode,make('chain5',300+i,mode,3 if mode in ('sadi_bridge','duplicate','suffix_star','suffix_class','suffix_number') else 2)
        for i,shape in enumerate(('chain4','branch3','pentagon')):
            yield shape+'_three',make(shape,500+i,'base',3)
    else:
        for i in range(20):
            shape=list(SHAPES)[(i*7+3)%len(SHAPES)]
            mode=('base','ref_shuffle','both_shuffle','target_shuffle','sadi_first')[i%5]
            yield f'new_{i:02d}_{shape}_{mode}',make(shape,900+i,mode,3 if i%3==0 else 2)

def edited_cases(split):
    """Focused syntax/degeneracy cohorts, including frozen residue holdouts."""
    if split=='explore':
        configs=[('chain_equal','chain5','base','equal'),('branch_equal','branch4','base','equal'),
                 ('hex_equal','hexagon','base','equal'),('chain_sigma_reverse','chain5','base','reverse'),
                 ('sadi_reverse','chain5','sadi_first','sadi')]
        for name,shape,mode,change in configs:
            ins,meta=make(shape,100,mode)
            if change=='equal':ins=ins.replace('SAME .02 .04','SAME .02 .02')
            elif change=='reverse':ins=ins.replace('SAME .02 .04','SAME .04 .02')
            else:ins=ins.replace('SADI 0.02','SADI .07')
            yield name,(ins,meta)
    elif split=='suffix':
        modes=('one_before2','one_before3','two_unqualified','one_unqualified2','one_unqualified3',
               'only_class3','explicit_ref2','explicit_star0','number0','none')
        for mode in modes:
            ins,meta=make('chain5',600,'suffix_star',3)
            lines=ins.splitlines();indices=[i for i,l in enumerate(lines) if l.startswith('SAME')]
            if mode=='one_before2':lines.pop(indices[1])
            if mode=='one_before3':lines.pop(indices[0])
            if mode in ('two_unqualified','one_unqualified2','one_unqualified3'):
                lines=[re.sub(r'_(1)(?= |$)','',l) if l.startswith('SAME') else l for l in lines]
                if mode.endswith('2'):lines.pop(indices[1])
                if mode.endswith('3'):lines.pop(indices[0])
            if mode=='only_class3':lines=[l.replace('RESI 1 LIG','RESI 1 OLD').replace('RESI 2 LIG','RESI 2 OLD').replace('SAME_*','SAME_LIG') for l in lines]
            if mode=='explicit_ref2':lines=[l.replace('_1','_2') if l.startswith('SAME') else l for l in lines]
            if mode=='explicit_star0':lines=[l.replace('SAME_*','SAME_0') for l in lines]
            if mode=='number0':lines=[l.replace('SAME_*','SAME_2') for l in lines]
            if mode=='none':lines=[l.replace('SAME_*','SAME') for l in lines]
            yield mode,('\n'.join(lines)+'\n',dict(meta,mode=mode))
    elif split=='class-equal':
        for copies in (2,3):
            for qualified in (False,True):
                for equal in (False,True):
                    ins,meta=make('chain5',700,'suffix_class',copies)
                    lines=[];first=True
                    for line in ins.splitlines():
                        if line.startswith('SAME'):
                            if not first:continue
                            first=False
                            if not qualified:line=line.replace('_1','')
                            if equal:line=line.replace('.02 .04','.02 .02')
                        lines.append(line)
                    name=f'c{copies}_q{int(qualified)}_e{int(equal)}'
                    yield name,('\n'.join(lines)+'\n',dict(meta,mode=name))
    elif split=='class-four':
        modes=('qualified','unqualified','equal','class_numbers','ref_reverse','ref_shuffle','first3','class_subset','star_nonzero')
        for mode in modes:
            ins,meta=make('chain5',800,'suffix_class',4)
            body=[];first=True
            for line in ins.splitlines():
                if line.startswith('SAME'):
                    if not first:continue
                    first=False
                    if mode!='qualified':line=line.replace('_1','')
                    if mode=='equal':line=line.replace('.02 .04','.02 .02')
                    if mode=='ref_reverse':line=line[:line.index(' C1')]+' C5 C4 C3 C2 C1'
                    if mode=='ref_shuffle':line=line[:line.index(' C1')]+' C1 C4 C2 C5 C3'
                    if mode=='first3':line=line[:line.index(' C1')]+' C3 C2 C1'
                    if mode=='star_nonzero':line=line.replace('_LIG','_*')
                if mode=='class_numbers' and line.startswith('RESI'):
                    line=line.replace('RESI 1','RESI 30').replace('RESI 2','RESI 10').replace('RESI 3','RESI 40').replace('RESI 4 ','RESI 20 ')
                if mode=='class_subset' and line.startswith('RESI 2'):line=line.replace('LIG','OLD')
                if mode=='star_nonzero' and line.startswith('RESI 1'):line='RESI 0'
                body.append(line)
            yield mode,('\n'.join(body)+'\n',dict(meta,mode=mode))
    elif split=='class-holdout':
        for k in range(20):
            shape=list(SHAPES)[(k*11+2)%len(SHAPES)]
            copies=3+k%2
            ins,meta=make(shape,1200+k,'suffix_class',copies)
            lines=[];first=True
            for line in ins.splitlines():
                if line.startswith('SAME'):
                    if not first and k%4!=0:continue
                    first=False
                    if k%5!=0:line=line.replace('_1','')
                    if k%3==0:line=line.replace('_LIG','_*')
                    if k%4==1:line=line.replace('.02 .04','.031 .017')
                    if k%4==2:line=line.replace('.02 .04','.023 .023')
                if line.startswith('SAME') and k%3==1:line=line.replace('_1','_40')
                if line.startswith('RESI') and k%3==1:
                    parts=line.split();parts[1]=str([40,10,30,20][int(parts[1])-1]);line=' '.join(parts)
                lines.append(line)
            name=f'new_{k:02d}_{shape}'
            yield name,('\n'.join(lines)+'\n',dict(meta,mode='class_holdout'))
    elif split=='extra':
        for k,mode in enumerate(('short_target','reference_rows','self_same','shared_atoms','duplicate_reference','independent','different_sigmas','default_more','sadi_inverted','more0','more1','more2','more0_geometry')):
            ins,meta=make('chain5',1509 if mode=='more0_geometry' else 1500+k,'base',4 if mode=='independent' else 2)
            if mode=='more0':meta['connectivity_source']='../more0_geometry'
            lines=ins.splitlines()
            if mode=='short_target':lines=[l for l in lines if not re.match(r'^B[45] ',l)]
            if mode=='reference_rows':
                indices=[i for i,l in enumerate(lines) if re.match(r'^A[1-5] ',l)];rows=[lines[i] for i in indices][::-1]
                for i,l in zip(indices,rows):lines[i]=l
            if mode=='self_same':
                lines=[l for l in lines if not l.startswith('SAME')];index=next(i for i,l in enumerate(lines) if l.startswith('A1 '));lines.insert(index,'SAME .02 .04 A1 A2 A3 A4 A5')
            if mode=='shared_atoms':
                lines=[l for l in lines if not l.startswith('SAME')];index=next(i for i,l in enumerate(lines) if l.startswith('A2 '));lines.insert(index,'SAME .02 .04 A1 A2 A3 A4')
            if mode=='duplicate_reference':lines=[l.replace('A1 A2 A3 A4 A5','A1 A1 A3 A4 A5') if l.startswith('SAME') else l for l in lines]
            if mode=='independent':
                indices=[i for i,l in enumerate(lines) if l.startswith('SAME')];lines[indices[1]]='REM independent reference fragment';lines[indices[2]]='SAME .02 .04 C1 C2 C3 C4 C5'
            if mode=='different_sigmas':
                index=next(i for i,l in enumerate(lines) if l.startswith('SAME'));lines.insert(index,'SAME .03 .05 A1 A2 A3 A4 A5')
            if mode=='default_more':lines=[l for l in lines if not l.startswith('MORE')]
            if mode in ('more0','more1','more2'):lines=[('MORE '+mode[-1]) if l.startswith('MORE') else l for l in lines]
            if mode=='sadi_inverted':lines.insert(10,'SADI .02 B2 B1 A3 A2 A2 A1')
            yield mode,('\n'.join(lines)+'\n',dict(meta,mode=mode))

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('split',choices=['train','holdout','explore','suffix','class-equal','class-four','class-holdout','extra']);ap.add_argument('--only',nargs='*');args=ap.parse_args()
    data=list(cases(args.split) if args.split in ('train','holdout') else edited_cases(args.split))
    template=data[0][1][0] if args.split in ('train','holdout') else make('chain3',100,'base')[0]
    hkl=survey.probe.hkl_text(template,d_min=1.3,seed=41)
    survey.EXPECTED_INPUT_ERRORS['explicit_star0']=('CANNOT RESOLVE SAME_0',)
    for name,(ins,meta) in data:
        if args.only and name not in args.only: continue
        survey.run_one(OUT/args.split,name,ins,hkl,reuse=True)
        meta['ins_sha256']=hashlib.sha256(ins.encode('latin1')).hexdigest()
        (OUT/args.split/name/'case.json').write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__': main()
