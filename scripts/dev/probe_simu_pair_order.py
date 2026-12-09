"""Orchestrator: SIMU pair order = (i, j) for later atoms j within dmax in atom-row order, then the DELU tail-swap partition (154/154 inputs)."""
import sys, re, io, contextlib, math, itertools
from pathlib import Path
sys.path.insert(0, 'scripts/dev')
with contextlib.redirect_stdout(io.StringIO()):
    import analyze_restraint_order_auto as A
from delu_pair_order import partition_by_first_atom, checked_output
import json
import numpy as np

def coords(path):
    ins = (path/'t.ins').read_text()
    a, b, c, al, be, ga = [float(x) for x in re.search(r'^CELL\s+\S+\s+(.*)$', ins, re.M).group(1).split()]
    al, be, ga = map(math.radians, (al, be, ga))
    v = math.sqrt(1-math.cos(al)**2-math.cos(be)**2-math.cos(ga)**2+2*math.cos(al)*math.cos(be)*math.cos(ga))
    M = np.array([[a, b*math.cos(ga), c*math.cos(be)], [0, b*math.sin(ga), c*(math.cos(al)-math.cos(be)*math.cos(ga))/math.sin(ga)], [0, 0, c*v/math.sin(ga)]])
    return {int(n): M @ np.array([float(x), float(y), float(z)]) for n, x, y, z in re.findall(r'^C(\d+) 1 +(\S+) +(\S+) +(\S+)', ins, re.M)}

def gen(order, nb, xyz, variant, dmax=3.0):
    rank = {a: k for k, a in enumerate(order)}
    d = lambda p, q: float(np.linalg.norm(xyz[p]-xyz[q]))
    near = {}
    for i in order:
        others = [j for j in order if j != i and d(i, j) < dmax]
        if variant['near'] == 'dist': others.sort(key=lambda j: d(i, j))
        near[i] = others
    raw = []
    for i in order:
        if variant['gen'] == 'direct':
            for j in near[i]:
                if rank[j] > rank[i]: raw.append((i, j))
        elif variant['gen'] == 'df':   # DELU-like over bond table, keep pairs within dmax
            for n in nb[i]:
                if rank[n] > rank[i] and d(i, n) < dmax: raw.append((i, n))
                for m in nb[n]:
                    if rank[m] > rank[i] and d(i, m) < dmax: raw.append((i, m))
        elif variant['gen'] == 'direct_all':  # both directions, normalised
            for j in near[i]:
                raw.append((i, j) if rank[i] < rank[j] else (j, i))
    if variant['part']:
        raw = partition_by_first_atom(raw, order)
    return list(dict.fromkeys(raw))

def verify():
    manifest = json.loads((Path(__file__).with_name('simu_pair_cases.json')).read_text())
    if (set(manifest) != {'base', 'extra'} or len(manifest['base']) != 56
            or len(manifest['extra']) != 98
            or len(set(manifest['base'] + manifest['extra'])) != 154):
        raise ValueError('unexpected manifest counts')
    variant = dict(near='index', gen='direct', part=True)
    for group, names in manifest.items():
        if len(names) != len(set(names)):
            raise ValueError(f'duplicate case in {group}')
        for name in names:
            path = Path('out/restraint-order') / name
            checked_output(path)
            order, nb, _, simu, _ = A.read(path)
            if not simu or gen(order, nb, coords(path), variant) != simu:
                raise ValueError(f'SIMU pair order mismatch or no rows: {path}')
        print(f'{group}: {len(names)}/{len(names)} verified', flush=True)


def explore():
    cases = []
    for root in ('out/restraint-order/untied', 'out/restraint-order/auto-p1'):
        for path in sorted(Path(root).iterdir()):
            if '_sel' in path.name or not (path/'t.lst').exists(): continue
            order, nb, delu, simu, rigu = A.read(path)
            if not simu: continue
            cases.append((root.split('/')[-1] + '/' + path.name, order, nb, simu, coords(path)))

    for variant in [dict(near=n, gen=g, part=p) for n in ('dist', 'index') for g in ('direct', 'df', 'direct_all') for p in (True, False)]:
        ok = sum(gen(o, nb, xyz, variant) == simu for _, o, nb, simu, xyz in cases)
        print(variant, ok, '/', len(cases))

    print('---- selection and state inputs')
    extra = []
    for root in ('out/restraint-order/untied', 'out/restraint-order/state'):
        for path in sorted(Path(root).iterdir()):
            if root.endswith('untied') and '_sel' not in path.name: continue
            if not (path/'t.lst').exists(): continue
            try:
                order, nb, delu, simu, rigu = A.read(path)
            except Exception as e:
                print('skip', path.name, e); continue
            ins = (path/'t.ins').read_text()
            cmd = re.findall(r'^SIMU[^\n]*', ins, re.M)
            if not simu: continue
            extra.append((path.name, order, nb, simu, coords(path), cmd))
    v = dict(near='index', gen='direct', part=True)
    bad = [(n, c) for n, o, nb, simu, xyz, c in extra if gen(o, nb, xyz, v) != simu]
    print('selection/state:', len(extra) - len(bad), '/', len(extra), 'misses:', bad[:5])


if __name__ == '__main__':
    if sys.argv[1:] == ['--verify']:
        verify()
    elif not sys.argv[1:]:
        explore()
    else:
        raise SystemExit('usage: probe_simu_pair_order.py [--verify]')
