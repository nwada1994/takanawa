"""Test ten rotation/eligibility families against untied SHELXL output."""
from pathlib import Path
from collections import Counter
import contextlib
import io
import itertools
import re
with contextlib.redirect_stdout(io.StringIO()):
    import analyze_restraint_order_auto as old

ROOT = Path('out/restraint-order/untied')

def read(path):
    order, nb, delu, simu, rigu = old.read(path)
    ins = (path/'t.ins').read_text()
    line = re.search(r'^DELU\s+\.01\s+\.02([^\n]*)', ins, re.M)
    selected = {int(n) for n in re.findall(r'C(\d+)', line.group(1))} if line.group(1).strip() else set(order)
    return path.name, order, nb, delu, rigu, selected

def predict(case, settings, rotation, eligible):
    _, order, nb, _, _, selected = case
    ordering, inner_reverse, pos, keep, traverse_lower = settings
    rank = {a: i for i, a in enumerate(order)}
    def neighbors(a):
        values = nb[a]
        if ordering == 'reverse': return values[::-1]
        if ordering == 'index': return sorted(values, key=rank.get)
        return values
    result=[]
    for i in order:
        if i not in selected: continue
        found=[]
        ns=neighbors(i)
        for n in ns:
            if eligible == 'selected' and n not in selected: continue
            if not traverse_lower and rank[n] < rank[i]: continue
            inner=neighbors(n)
            if inner_reverse: inner=inner[::-1]
            seq=[]
            if pos == 'before': seq.append(n)
            for m in inner:
                if m == i:
                    if pos == 'self': seq.append(n)
                else: seq.append(m)
            if pos == 'after': seq.append(n)
            for m in seq:
                if m in selected and rank[m] > rank[i]:
                    if keep == 'last' and m in found: found.remove(m)
                    if m not in found: found.append(m)
        if found:
            lower=sum(rank[n] < rank[i] for n in ns)
            count=sum(rank[n] < rank[i] and n in selected for n in ns)
            shift={'zero':0,'one':1,'lower':lower,'lower_selected':count,
                   'lower_parity':lower%2,'lower_plus_one':lower+1}[rotation] % len(found)
            found=found[shift:]+found[:shift]
            result.extend((i,j) for j in found)
    return result

def main():
    cases=[read(p) for p in sorted(ROOT.iterdir()) if (p/'complete.json').exists()]
    print('cases',len(cases),'selected',sum('_sel' in c[0] for c in cases))
    print('DELU=RIGU',sum(c[3]==c[4] for c in cases),'/',len(cases))
    params=list(itertools.product(('printed','reverse','index'),(False,True),('before','self','after'),('first','last'),(False,True)))
    for rotation, eligible in itertools.product(('one','lower','lower_selected','lower_parity','lower_plus_one'),('all','selected')):
        best=(-1,None,None)
        for settings in params:
            hits=[c[0] for c in cases if predict(c,settings,rotation,eligible)==c[3]]
            if len(hits)>best[0]: best=(len(hits),settings,hits)
        print('family',rotation,eligible,'best',best[0],'/',len(cases),'settings',best[1], 'miss',','.join(c[0] for c in cases if c[0] not in best[2]))
    base=('printed',False,'before','first',True)
    for name,order,nb,delu,rigu,selected in cases:
        print('case',name,'order',order,'neighbors',nb,'selected',sorted(selected),'DELU',delu,'pred',predict((name,order,nb,delu,rigu,selected),base,'zero','all'))

if __name__ == '__main__': main()
