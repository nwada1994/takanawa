"""Evaluate bounded connectivity-order hypotheses against saved DELU cases."""
from pathlib import Path
import re

root = Path(str(Path.home()) + '/claude/takanawa/out/delu-table/order')
for variant in range(5):
    matched = 0
    print('hypothesis', variant + 1)
    for name in ('chain', 'branch', 'square', 'pentagon', 'hexagon', 'triangle', 'reordered'):
        text = (root/name/'t.lst').read_text(encoding='latin-1')
        block = re.search(r'Covalent radii and connectivity table.*?\n\n(.*?)\n\n', text, re.S).group(1)
        adj = {}
        for line in block.splitlines():
            if ' - ' in line:
                a, b = line.strip().split(' - ', 1)
                adj[a] = re.findall(r'C\d+', b)
        order = list(adj)
        expected = re.findall(r'^\s+[-\d.]+\s+[\d.]+\s+DELU\s+(C\d+)\s+(C\d+)', text, re.M)
        got = []
        for i, atom in enumerate(order):
            candidates = []
            neighbors = adj[atom]
            if variant in (1, 3):
                neighbors = list(reversed(neighbors))
            for neighbor in neighbors:
                walk = adj[neighbor]
                if variant in (2, 3):
                    walk = list(reversed(walk))
                seq = [neighbor] + walk if variant != 4 else walk + [neighbor]
                for other in seq:
                    if other not in order[i + 1:]:
                        continue
                    if other in candidates:
                        candidates.remove(other)
                    candidates.append(other)
            got.extend((atom, other) for other in candidates)
        ok = got == expected
        matched += ok
        if not ok:
            print(name, 'expected', expected, 'got', got)
    print('matches', matched, '/ 7')
