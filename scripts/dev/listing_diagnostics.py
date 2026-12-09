"""Readers and counters for the diagnostic sections of SHELXL's listings (step L-6e,
docs/findings/listing-diagnostics.md): Analysis of variance, Fourier peaks appended to .res, Shortest distances
between peaks, the first Summary of restraints and Idealized hydrogen atom generation.  Pure text readers: they
use no takanawa code and run no program."""
from pathlib import Path
import hashlib
import re

MAIN = Path(str(Path.home()) + '/claude/takanawa')


def shelxl_listings(root=MAIN / 'out'):
    """(path, text) of each saved SHELXL listing, one per content (the first line of the heading is not compared)."""
    seen = set()
    for lst in sorted(Path(root).rglob('*.lst')):
        try:
            text = lst.read_text(encoding='latin-1')
        except OSError:
            continue
        if 'SHELXL' not in text[:2500] or 'takanawa' in text[:800]:
            continue
        key = hashlib.md5(text.split('\n', 6)[-1].encode('latin-1')).hexdigest()
        if key in seen:
            continue
        seen.add(key)
        yield lst, text


def _numbers(line):
    return [float(x) for x in re.findall(r'-?\d+\.\d*|inf', line.replace('inf', '99999.'))]


def analysis_of_variance(text):
    """The two tables of the last `Analysis of variance` block of a listing: {'fc': {...}, 'res': {...}} with
    'edges' (the 11 printed values), 'n', 'goof', 'k' and (resolution) 'r1' lists; None where there is no block."""
    lines = text.splitlines()
    starts = [i for i, l in enumerate(lines) if l.startswith(' Analysis of variance for reflections')]
    if not starts:
        return None
    block = lines[starts[-1]:starts[-1] + 40]
    out, cur = {}, None
    for l in block:
        s = l.strip()
        if s.startswith('Fc/Fc(max)'):
            cur = out.setdefault('fc', {})
            cur['edges'] = _numbers(s)
        elif s.startswith('Resolution(A)'):
            cur = out.setdefault('res', {})
            cur['edges'] = _numbers(s)
        elif cur is not None and s.startswith('Number in group'):
            cur['n'] = _numbers(s[len('Number in group'):])
        elif cur is not None and s.startswith('GooF'):
            cur['goof'] = _numbers(s[4:])
        elif cur is not None and s.startswith('K '):
            cur['k'] = _numbers(s[1:])
        elif cur is not None and s.startswith('R1'):
            cur['r1'] = _numbers(s[2:])
        elif s.startswith('Recommended') or s.startswith('Most Disagreeable'):
            break
    return out


def fcf_reflections(path):
    """(h k l Fo^2 sigma Fc phase array, F_calc_maximum, cell (6), list code) of a SHELXL .fcf."""
    import numpy as np
    t = Path(path).read_text(encoding='latin-1').split('\n')
    head = [i for i, l in enumerate(t) if l.strip() == '_refln_phase_calc' or l.strip() == '_refln_observed_status']
    if not head:
        return None
    i = head[0]
    cols = [l.strip() for l in t[:i + 1] if l.strip().startswith('_refln_')]
    rows = [l.split() for l in t[i + 1:] if l.strip() and not l.startswith('#')]
    body = '\n'.join(t)
    fmax = float(re.search(r'_shelx_F_calc_maximum\s+(\S+)', body).group(1))
    cell = [float(re.search(r'_cell_%s\s+(\S+)' % n, body).group(1))
            for n in ('length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma')]
    code = int(re.search(r'_shelx_refln_list_code\s+(\d+)', body).group(1))
    try:
        arr = np.array([[float(x) for x in r[:7]] for r in rows if len(r) >= 7])
    except ValueError:
        return None         # a .fcf with a column of letters (LIST 4 with the observed status)
    return arr, fmax, cell, code


def q_table(text):
    """[(name, x, y, z, sof, u, peak, [(distance, label)])] of the `Fourier peaks appended to .res file` table
    (the last one of a listing); None where there is none."""
    lines = text.split('\n')
    starts = [i for i, l in enumerate(lines) if l.startswith(' Fourier peaks appended to .res file')]
    if not starts:
        return None
    k = starts[-1] + 4
    rows = []
    while k < len(lines) and lines[k].strip():
        words = lines[k].split()
        name, n, x, y, z, sof, u, peak = words[0], int(words[1]), *[float(v) for v in words[2:8]]
        rest = words[8:]
        near = [(float(rest[i]), rest[i + 1]) for i in range(0, len(rest) - 1, 2)]
        rows.append((name, x, y, z, sof, u, peak, near))
        k += 1
    return rows


def peak_distances(text):
    """[(i, j, distance)] of the `Shortest distances between peaks` table, or None."""
    lines = text.split('\n')
    starts = [i for i, l in enumerate(lines) if l.startswith(' Shortest distances between peaks')]
    if not starts:
        return None
    k = starts[-1] + 2
    pairs = []
    while k < len(lines) and lines[k].strip():
        words = lines[k].split()
        for m in range(0, len(words) - 2, 3):
            pairs.append((int(words[m]), int(words[m + 1]), float(words[m + 2])))
        k += 1
    return pairs
