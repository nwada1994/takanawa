"""Orchestrator: depth-first rule per DELU group (first group 28/28; later groups mostly a rotation)."""
import sys, io, contextlib, itertools
sys.path.insert(0, 'scripts/dev')
with contextlib.redirect_stdout(io.StringIO()):
    import analyze_restraint_order_auto as A

def df(i, nb, rank, lower_traverse, pos):
    out = []
    for n in nb[i]:
        if rank[n] < rank[i] and not lower_traverse:
            continue
        seq = []
        if pos == 'before': seq.append(n)
        for m in nb[n]:
            if m == i:
                if pos == 'self': seq.append(n)
                continue
            seq.append(m)
        if pos == 'after': seq.append(n)
        for j in seq:
            if rank[j] > rank[i] and j not in out:
                out.append(j)
    return out

for variant in itertools.product([False, True], ['before', 'self', 'after']):
    g1 = gall = tot = 0
    bad = []
    for name, order, nb, delu, simu, rigu in A.cases:
        rank = {a: k for k, a in enumerate(order)}
        groups = {}
        for p in delu: groups.setdefault(p[0], []).append(p[1])
        firsts = [a for a in order if a in groups]
        for k, f in enumerate(firsts):
            ok = df(f, nb, rank, *variant) == groups[f]
            tot += 1; gall += ok
            if k == 0: g1 += ok
            if k == 0 and not ok: bad.append(name)
    print(variant, 'first group', g1, '/ 28', 'all groups', gall, '/', tot, 'G1 misses', bad)
print('---- misses with (True, before), in line positions')
for name, order, nb, delu, simu, rigu in A.cases:
    rank = {a: k for k, a in enumerate(order)}
    P = {a: k+1 for k, a in enumerate(order)}
    groups = {}
    for p in delu: groups.setdefault(p[0], []).append(p[1])
    lists = ' '.join('%d:%s' % (P[a], ''.join(str(P[b]) for b in nb[a])) for a in order if nb[a])
    for f in [a for a in order if a in groups]:
        got = df(f, nb, rank, True, 'before')
        if got != groups[f]:
            print(f'{name:11s} {lists:38s} G{P[f]} obs', ''.join(str(P[j]) for j in groups[f]), 'pred', ''.join(str(P[j]) for j in got))
