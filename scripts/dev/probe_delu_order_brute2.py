"""Extend the brute force: internal neighbour-list variants (printed = distance order,
index order, auto-in-index-order with BIND appended / prepended)."""
import itertools
import probe_delu_order_brute as b

AUTO = [(1,2),(2,3),(3,4),(3,5),(4,5)]
EDIT = {'chain': ([(3,5),(4,5)], [(4,5),(5,6)]), 'branch': ([(3,4),(4,5)], [(2,4),(2,5),(2,6)]),
        'ring4': ([(3,5)], [(2,5)]), 'ring5': ([(3,5)], [(1,5)]),
        'ring6': ([(3,5),(4,5)], [(4,5),(5,6),(1,6)]), 'ring3': ([], []), 'perm': ([], [])}

def variants(name, order, printed):
    rank = {a: k for k, a in enumerate(order)}
    free, bind = EDIT[name]
    auto = [e for e in AUTO if e not in free]
    out = {'printed': printed,
           'index': {a: sorted(v, key=rank.get) for a, v in printed.items()},
           'rindex': {a: sorted(v, key=rank.get, reverse=True) for a, v in printed.items()}}
    for tag, front in (('bind_end', False), ('bind_front', True)):
        nb = {a: [] for a in order}
        # auto bonds found scanning atoms in line order
        for a in order:
            for c in order:
                if c != a and ((a, c) in auto or (c, a) in auto):
                    nb[a].append(c)
        for x, y in bind:
            for a, c in ((x, y), (y, x)):
                if c in nb[a]:
                    nb[a].remove(c)
                nb[a].insert(0, c) if front else nb[a].append(c)
        out[tag] = nb
    return out

rules = list(itertools.product('fr', 'fr', 'fr', ['before', 'self', 'after'], ['first', 'last'], [True, False], ['sort']))
res = []
for lv in ['printed', 'index', 'rindex', 'bind_end', 'bind_front']:
    for rule in rules:
        ok = []
        for name, (order, nb, obs) in b.G.items():
            v = variants(name, order, nb)[lv]
            if b.run(order, v, rule) == b.parse(obs):
                ok.append(name)
        res.append((len(ok), lv, rule, ok))
res.sort(key=lambda t: -t[0])
for t in res[:10]:
    print(t)
