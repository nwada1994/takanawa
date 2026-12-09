"""Compare traversal rule families against complete automatic-connectivity probes."""
from pathlib import Path
import itertools
import re
import probe_delu_order_brute as brute

ROOT=Path('out/restraint-order/auto-p1')

def read(path):
    ins=(path/'t.ins').read_text(); lst=(path/'t.lst').read_text(encoding='latin-1')
    order=[int(x) for x in re.findall(r'^C(\d+) 1 ',ins,re.M)]
    section=lst.split('Covalent radii and connectivity table',1)[1].split('Summary of restraints',1)[0]
    nb={i:[] for i in order}
    for a,tail in re.findall(r'^ C(\d+) - ([^\n]+)',section,re.M):
        nb[int(a)]=[int(x) for x in re.findall(r'C(\d+)',tail)]
    def rows(kind,component=''):
        pat=rf'^\s*[-\d.]+\s+[\d.]+\s+{kind} {component}C(\d+) C(\d+)'
        return [(int(a),int(b)) for a,b in re.findall(pat,lst,re.M)]
    return order,nb,rows('DELU'),rows('SIMU','U11 '),rows('RIGU','zz ')

families=list(itertools.product(['printed','index','reverse'], ['before','self','after'], ['first','last']))
results={key:[] for key in families}
cases=[]
for path in sorted(ROOT.iterdir()):
    if not (path/'complete.json').exists(): continue
    order,nb,expected,simu,rigu=read(path)
    if not expected: raise ValueError(path)
    rank={a:i for i,a in enumerate(order)}
    for family in families:
        variant,pos,keep=family
        neighbors={a:(v if variant=='printed' else sorted(v,key=rank.get,reverse=variant=='reverse')) for a,v in nb.items()}
        matched=False
        for no,mo,only in itertools.product('fr','fr',[True,False]):
            rule=('f',no,mo,pos,keep,only,'sort')
            if brute.run(order,neighbors,rule)==expected: matched=True; break
        if matched: results[family].append(path.name)
    cases.append((path.name,order,nb,expected,simu,rigu))
for name,order,nb,delu,simu,rigu in cases:
    print(name,'order=',order,'connectivity=',nb,'DELU=',delu,'SIMU=',simu,'RIGU=',rigu)
print('FAMILY RESULTS (each case may match a different parameterization):')
for k,v in results.items(): print(k,len(v),'/',len(cases),' '.join(v))
print('SIMU exact',sum(c[3]==c[4] for c in cases),'/',len(cases))
print('RIGU exact',sum(c[3]==c[5] for c in cases),'/',len(cases))
bond_ok=0
for path in sorted(ROOT.iterdir()):
    if not (path/'complete.json').exists(): continue
    _, nb, *_ = read(path)
    lst=(path/'t.lst').read_text(encoding='latin-1')
    section=lst.split(' Bond lengths and angles\n',1)[1].split(' Selected torsion angles',1)[0]
    bond={a:[] for a in nb}; current=None
    for line in section.splitlines():
        header=re.match(r'^ C(\d+) -\s+Distance',line)
        entry=re.match(r'^ C(\d+)\s+\d+\.\d+',line)
        if header: current=int(header.group(1))
        elif entry and current is not None: bond[current].append(int(entry.group(1)))
    bond_ok+=bond==nb
print('BOND equals printed connectivity',bond_ok,'/',len(cases))
