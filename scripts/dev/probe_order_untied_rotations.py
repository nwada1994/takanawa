"""Orchestrator: rotations, counters and list side effects against the untied DELU order (best 84/99 groups)."""
import sys, io, contextlib
from pathlib import Path
sys.path.insert(0, 'scripts/dev')
with contextlib.redirect_stdout(io.StringIO()):
    import analyze_restraint_order_auto as A
ROOT = Path('out/restraint-order/untied')
cases = []
for path in sorted(ROOT.iterdir()):
    if '_sel' in path.name or not (path/'t.lst').exists(): continue
    order, nb, delu, simu, rigu = A.read(path)
    cases.append((path.name, order, nb, delu))

def df(i, nb, rank):
    out = []
    for n in nb[i]:
        seq = [n] + [m for m in nb[n] if m != i]
        for j in seq:
            if rank[j] > rank[i] and j not in out: out.append(j)
    return out

for name, order, nb, delu in cases:
    rank = {a: k for k, a in enumerate(order)}
    P = {a: k+1 for k, a in enumerate(order)}
    groups = {}
    for p in delu: groups.setdefault(p[0], []).append(p[1])
    lists = ' '.join('%d:%s' % (P[a], ''.join(str(P[b]) for b in nb[a])) for a in order if nb[a])
    parts = []
    for f in [a for a in order if a in groups]:
        got = df(f, nb, rank); obs = groups[f]
        parts.append('%d[%s%s]' % (P[f], ''.join(str(P[j]) for j in obs), '' if got == obs else '≠' + ''.join(str(P[j]) for j in got)))
    print(f'{name:11s} {lists:34s}', ' '.join(parts))

def full(i, nb, include_self=False):
    out = []
    for n in nb[i]:
        seq = [n] + [m for m in nb[n] if (m != i or include_self)]
        for j in seq:
            if j not in out and (j != i or include_self): out.append(j)
    return out

def variants(i, nb, rank):
    f = full(i, nb)
    hi = lambda L: [j for j in L if rank[j] > rank[i]]
    has_lower = any(rank[j] < rank[i] for j in f)
    yield 'df', hi(f)
    yield 'rot1', hi(f[1:] + f[:1])
    yield 'rot1_if_lower', hi(f[1:] + f[:1]) if has_lower else hi(f)
    # rotate so that list starts after the first lower element
    k = next((x for x, j in enumerate(f) if rank[j] < rank[i]), None)
    yield 'after_first_lower', hi(f[k+1:] + f[:k+1]) if k is not None else hi(f)
    k2 = max((x for x, j in enumerate(f) if rank[j] < rank[i]), default=None)
    yield 'after_last_lower', hi(f[k2+1:] + f[:k2+1]) if k2 is not None else hi(f)

print('---- variant scores (untied, no selection)')
from collections import Counter
score = Counter(); tot = 0; miss = {}
for name, order, nb, delu in cases:
    rank = {a: k for k, a in enumerate(order)}
    P = {a: k+1 for k, a in enumerate(order)}
    groups = {}
    for p in delu: groups.setdefault(p[0], []).append(p[1])
    for f in [a for a in order if a in groups]:
        tot += 1
        for v, pred in variants(f, nb, rank):
            if pred == groups[f]: score[v] += 1
            else: miss.setdefault(v, []).append('%s G%d obs %s pred %s full %s' % (name, P[f], ''.join(str(P[j]) for j in groups[f]), ''.join(str(P[j]) for j in pred), ''.join(str(P[j]) for j in full(f, nb))))
print(tot, dict(score))
for v in ('rot1_if_lower',):
    print(v, 'misses:')
    for m in miss.get(v, []): print('   ', m)

print('---- valid rotations of the full depth-first list')
for name, order, nb, delu in cases:
    rank = {a: k for k, a in enumerate(order)}
    P = {a: k+1 for k, a in enumerate(order)}
    groups = {}
    for p in delu: groups.setdefault(p[0], []).append(p[1])
    row = []
    for i in [a for a in order if a in groups]:
        f = full(i, nb)
        ok = [r for r in range(len(f)) if [j for j in (f[r:] + f[:r]) if rank[j] > rank[i]] == groups[i]]
        row.append('G%d full=%s r=%s' % (P[i], ''.join(str(P[j]) for j in f), ','.join(map(str, ok))))
    print(f'{name:11s}', ' | '.join(row))

print('---- rotation of the higher-only depth-first list')
for name, order, nb, delu in cases:
    rank = {a: k for k, a in enumerate(order)}
    P = {a: k+1 for k, a in enumerate(order)}
    groups = {}
    for p in delu: groups.setdefault(p[0], []).append(p[1])
    row = []
    for gi, i in enumerate([a for a in order if a in groups]):
        h = [j for j in full(i, nb) if rank[j] > rank[i]]
        ok = [r for r in range(len(h)) if h[r:] + h[:r] == groups[i]]
        nlow_nb = sum(rank[n] < rank[i] for n in nb[i])
        nlow = sum(rank[j] < rank[i] for j in full(i, nb))
        row.append('G%d h=%s k=%s lowNB=%d low=%d' % (P[i], ''.join(str(P[j]) for j in h), ','.join(map(str, ok)) or 'NONE', nlow_nb, nlow))
    print(f'{name:11s}', ' | '.join(row))

print('---- counters mod len(h)')
from collections import defaultdict
score = defaultdict(int); n = 0
fails = defaultdict(list)
for name, order, nb, delu in cases:
    rank = {a: k for k, a in enumerate(order)}
    P = {a: k+1 for k, a in enumerate(order)}
    groups = {}
    for p in delu: groups.setdefault(p[0], []).append(p[1])
    C = Fl = L = B = 0
    gis = [a for a in order if a in groups]
    for gi, i in enumerate(gis):
        f = full(i, nb); h = [j for j in f if rank[j] > rank[i]]
        ok = {r for r in range(len(h)) if h[r:] + h[:r] == groups[i]}
        low = len(f) - len(h)
        lownb = sum(rank[x] < rank[i] for x in nb[i])
        cands = dict(gi=gi, C=C, Fl=Fl, L=L, low=low, lownb=lownb, rank=rank[i], B=B,
                     gi_low=gi*low, lowC=low+C, rankm1=max(rank[i]-0, 0))
        if len(h) > 1:
            n += 1
            for kname, v in cands.items():
                if v % len(h) in ok: score[kname] += 1
                else: fails[kname].append('%s G%d' % (name, P[i]))
        C += len(groups[i]); Fl += len(f); L += low; B += len(nb[i])
print('groups with len(h)>1:', n, dict(score))
for k in ('gi', 'low', 'L', 'rank'):
    print(k, 'fails:', fails[k])

print('---- side-effect mutations of the neighbour lists')
import itertools as it
def simulate(order, nb0, rank, mut, pos, rot_i):
    nb = {a: list(v) for a, v in nb0.items()}
    res = {}
    for i in order:
        L = nb[i][rot_i:] + nb[i][:rot_i] if nb[i] else []
        out = []
        for n in L:
            seq = []
            if pos == 'before': seq.append(n)
            for m in nb[n]:
                if m == i:
                    if pos == 'self': seq.append(n)
                    continue
                seq.append(m)
            if pos == 'after': seq.append(n)
            for j in seq:
                if rank[j] > rank[i] and j not in out: out.append(j)
            if mut == 'i_to_end' and i in nb[n]:
                nb[n].remove(i); nb[n].append(i)
            elif mut == 'i_to_front' and i in nb[n]:
                nb[n].remove(i); nb[n].insert(0, i)
            elif mut == 'rot_n':
                nb[n] = nb[n][1:] + nb[n][:1]
        if mut == 'rot_i':
            nb[i] = nb[i][1:] + nb[i][:1]
        res[i] = out
    return res
for mut, pos, rot_i in it.product(['none', 'i_to_end', 'i_to_front', 'rot_n', 'rot_i'], ['before', 'self', 'after'], [0, 1]):
    good = tot = 0
    for name, order, nb, delu in cases:
        rank = {a: k for k, a in enumerate(order)}
        groups = {}
        for p in delu: groups.setdefault(p[0], []).append(p[1])
        r = simulate(order, nb, rank, mut, pos, rot_i)
        for i in groups:
            tot += 1; good += r[i] == groups[i]
    print(mut, pos, rot_i, good, '/', tot)
