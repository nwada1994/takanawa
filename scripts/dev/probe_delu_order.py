"""Observe DELU order on controlled connectivity graphs, sequentially."""
from pathlib import Path
import re
import probe_restraints_survey as p

base = p.micro()
hkl = p.probe.hkl_text(base, d_min=1.0, seed=14)
out = Path('out/delu-table/order')
cases = {
    'chain': ['FREE C3 C5', 'FREE C4 C5', 'BIND C4 C5', 'BIND C5 C6'],
    'branch': ['FREE C3 C4', 'FREE C4 C5', 'BIND C2 C4', 'BIND C2 C5', 'BIND C2 C6'],
    'square': ['FREE C3 C5', 'BIND C2 C5'],
    'pentagon': ['FREE C3 C5', 'BIND C2 C5'],
    'hexagon': ['FREE C3 C5', 'FREE C4 C5', 'BIND C4 C5', 'BIND C5 C6', 'BIND C1 C6'],
    'triangle': [],
    'reordered': [],
}
for name, commands in cases.items():
    text = base
    if name == 'pentagon':
        commands = ['FREE C3 C5', 'BIND C1 C5']
    if name == 'reordered':
        lines = text.splitlines(keepends=True)
        start = next(i for i, line in enumerate(lines) if line.startswith('C1 1 '))
        atoms = [lines[start + 2*i:start + 2*i + 2] for i in range(6)]
        lines[start:start+12] = sum((atoms[i] for i in (2, 0, 4, 1, 3, 5)), [])
        text = ''.join(lines)
    text = p.shelxl.edited(text, ls_cycles=0, add=['MORE 3', *commands, 'DELU .01 .02'])
    p.run_one(out, name, text, hkl, reuse=True)
    lst = (out/name/'t.lst').read_text(encoding='latin-1')
    connectivity = re.search(r'Covalent radii and connectivity table.*?\n\n(.*?)\n\n', lst, re.S)
    sigma = re.search(r'Sigma and atom pairs for rigid bond \(DELU\) restraints\n(.*?)\n\n', lst, re.S)
    rows = re.findall(r'^\s+[-\d.]+\s+[\d.]+\s+DELU\s+(C\d+)\s+(C\d+)', lst, re.M)
    print(name, '\nconnectivity:', connectivity.group(1) if connectivity else 'MISSING', '\nsigma:', sigma.group(1) if sigma else 'MISSING', '\nrows:', rows, flush=True)
