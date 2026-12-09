"""Brute-force traversal rules for shelxl's DELU pair order (findings/restraint-table.md)."""
import itertools

G = {
 'chain': ([1,2,3,4,5,6], {1:[2],2:[1,3],3:[4,2],4:[3,5],5:[4,6],6:[5]}, '12,13,24,23,34,35,45,46,56'),
 'branch': ([1,2,3,4,5,6], {1:[2],2:[1,3,4,5,6],3:[5,2],4:[2],5:[3,2],6:[2]}, '12,13,14,15,16,25,24,23,26,35,36,34,45,46,56'),
 'ring4': ([1,2,3,4,5], {1:[2],2:[1,3,5],3:[4,2],4:[3,5],5:[4,2]}, '12,13,15,24,25,23,35,34,45'),
 'ring5': ([1,2,3,4,5], {1:[2,5],2:[1,3],3:[4,2],4:[3,5],5:[4,1]}, '12,13,15,14,23,24,25,34,35,45'),
 'ring6': ([1,2,3,4,5,6], {1:[2,6],2:[1,3],3:[4,2],4:[3,5],5:[4,6],6:[5,1]}, '12,13,16,15,23,24,26,34,35,45,46,56'),
 'ring3': ([1,2,3,4,5], {1:[2],2:[1,3],3:[4,5,2],4:[3,5],5:[3,4]}, '12,13,24,25,23,35,34,45'),
 'perm': ([3,1,5,2,4], {3:[4,5,2],1:[2],5:[3,4],2:[1,3],4:[3,5]}, '34,35,32,31,12,54,52,24'),
}

def parse(s):
    return [(int(p[0]), int(p[1])) for p in s.split(',')]

def run(order, nb, rule):
    rank = {a: k for k, a in enumerate(order)}
    norm = lambda a, b: (a, b) if rank[a] < rank[b] else (b, a)
    io, no, mo, bond_at, keep, only_first, final = rule
    seq = []
    atoms = order if io == 'f' else order[::-1]
    for i in atoms:
        ns = nb[i] if no == 'f' else nb[i][::-1]
        for n in ns:
            ms = nb[n] if mo == 'f' else nb[n][::-1]
            out = []
            if bond_at == 'before':
                out.append(('B', i, n))
            for m in ms:
                if m == i:
                    if bond_at == 'self':
                        out.append(('B', i, n))
                    continue
                out.append(('A', i, m))
            if bond_at == 'after':
                out.append(('B', i, n))
            for kind, a, b in out:
                if only_first and rank[b] < rank[a]:
                    continue
                seq.append(norm(a, b))
    if bond_at == 'bondsfirst':
        pass
    if keep == 'first':
        seen, res = set(), []
        for p in seq:
            if p not in seen:
                seen.add(p); res.append(p)
    else:
        last = {p: k for k, p in enumerate(seq)}
        res = sorted(last, key=last.get)
    if final == 'sort':
        res = sorted(res, key=lambda p: rank[p[0]])  # stable
    return res

def main():
  rules = list(itertools.product('fr', 'fr', 'fr', ['before', 'self', 'after'], ['first', 'last'], [True, False], ['sort', 'none']))
  best = []
  for rule in rules:
      ok = [name for name, (order, nb, obs) in G.items() if run(order, nb, rule) == parse(obs)]
      best.append((len(ok), rule, ok))
  best.sort(key=lambda t: -t[0])
  for t in best[:12]:
      print(t)

if __name__ == '__main__':
    main()
