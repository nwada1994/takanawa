"""Section matrix and layout comparisons of the SHELXL and takanawa listings (step L-6-0).

usage: probe_listing_matrix2.py [matrix | summary | blanks | shapes ID... | trail | corr | CASE...]

  matrix (default)  per input: SHELXL count / takanawa count of every section heading
                    (CASE... limits the inputs)
  summary           per section: in how many inputs each program writes it
  blanks            blank lines before and after each heading, SHELXL vs takanawa
  shapes ID...      the distinct heading lines of the sections ID (digits as '#')
  trail [stdout]    blanks at the end of the lines: where SHELXL and takanawa pad
                    differently, and which lines only SHELXL writes padded
                    (`stdout` compares the standard output files instead of the listings)
  corr              size and range of the `Largest correlation matrix elements`
                    tables of every SHELXL listing
  gaps [stdout]     blank lines between every two neighbouring lines that both programs
                    write next to each other (equal layout, digits as '#'): where the number
                    of blank lines differs, grouped by section of the first line
                    (`stdout` compares the standard output files)

summary, blanks, shapes and trail use only the inputs that both programs ran through to
the final structure factor calculation (section 25a), so a count is a number of inputs.

SHELXL listings come from out/l6survey/<case>/shelxl/ (added inputs) or, for the saved
L-0 inputs, from the main checkout's out/listing-survey/<case>/shelxl/.
takanawa listings come from out/l6survey/<case>/takanawa/.
"""
from collections import Counter, defaultdict
from pathlib import Path
import difflib
import os
import re
import sys
from listing_sections2 import COMPILED, SECTIONS, scan, shape, trailing_blanks

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')
OLD = MAIN / 'out/listing-survey'
# the takanawa listings: out/l6survey of this checkout, or the directory in $L6_OUT (step L-6a:
# out/l6a/before, out/l6a/after), which holds <case>/takanawa/ only; the SHELXL listings are read
# from the added inputs' directory (here or in the main checkout) and from the saved inputs'
NEW = Path(os.environ['L6_OUT']) if os.environ.get('L6_OUT') else ROOT / 'out/l6survey'
SHELXL_DIRS = (NEW, ROOT / 'out/l6survey', MAIN / 'out/l6survey', OLD)
MODES = ('matrix', 'summary', 'blanks', 'shapes', 'trail', 'corr', 'gaps')


def path_of(case, program, name='t.lst'):
    for base in (SHELXL_DIRS if program == 'shelxl' else (NEW,)):
        p = base / case / program / name
        if p.exists():
            return p
    return None


def lst_of(case, program):
    p = path_of(case, program)
    return p.read_text(encoding='latin-1') if p else None


def all_cases():
    return sorted({p.name for p in NEW.iterdir() if p.is_dir()})


def finished_pairs():
    """[(case, SHELXL text, takanawa text)] of the inputs both programs ran through."""
    out = []
    for c in all_cases():
        s, t = lst_of(c, 'shelxl'), lst_of(c, 'takanawa')
        if s is not None and t is not None and scan(s).get('25a') and scan(t).get('25a'):
            out.append((c, s, t))
    return out


def heading_ids(line):
    return [i for i, _, rx in COMPILED if rx.search(line)]


def summary(pairs):
    print('inputs run through by both programs (%d): %s' % (len(pairs), ' '.join(c for c, _, _ in pairs)))
    res = {c: (scan(s), scan(t)) for c, s, t in pairs}
    for i, name, _ in SECTIONS:
        a = sum(1 for c in res if res[c][0].get(i))
        b = sum(1 for c in res if res[c][1].get(i))
        if a or b:
            print('%-5s %-48s shelxl %2d  takanawa %2d' % (i, name[:48], a, b))


def matrix(only):
    res = {}
    for c in all_cases():
        if only and c not in only:
            continue
        s, t = lst_of(c, 'shelxl'), lst_of(c, 'takanawa')
        if s is None or t is None:
            continue
        res[c] = (scan(s), scan(t))
    cs = list(res)
    print('case: ' + ' '.join(cs))
    for i, name, _ in SECTIONS:
        row = []
        for c in cs:
            a, b = res[c][0].get(i, 0), res[c][1].get(i, 0)
            row.append('%d/%d' % (a, b) if (a or b) else '.')
        print('%-5s %-48s %s' % (i, name[:48], ' '.join(row)))


def blank_stats(text):
    """{section: Counter((blank lines before, blank lines after))} over the headings."""
    lines = text.splitlines()
    out = {}
    for k, line in enumerate(lines):
        for i in heading_ids(line):
            b = 0
            while k - 1 - b >= 0 and not lines[k - 1 - b].strip():
                b += 1
            a = 0
            while k + 1 + a < len(lines) and not lines[k + 1 + a].strip():
                a += 1
            out.setdefault(i, Counter())[(b, a)] += 1
    return out


def blanks(pairs):
    print('inputs run through by both programs: %d' % len(pairs))
    tot = {}
    for c, s, t in pairs:
        bs, bt = blank_stats(s), blank_stats(t)
        for i in set(bs) & set(bt):          # only where both programs write the section
            tot.setdefault(i, [Counter(), Counter()])
            tot[i][0].update(bs[i])
            tot[i][1].update(bt[i])
    for i, name, _ in SECTIONS:
        if i in tot:
            print('%-5s %-45s S(before,after)=%s  T=%s' % (
                i, name[:45], dict(tot[i][0].most_common(3)), dict(tot[i][1].most_common(3))))


def shapes(pairs, ids):
    rx = {i: r for i, _, r in COMPILED}
    for sid in ids:
        print('==', sid)
        seen = {}
        for c, s, t in pairs:
            a = [shape(x) for x in s.splitlines() if rx[sid].search(x)]
            b = [shape(x) for x in t.splitlines() if rx[sid].search(x)]
            if a or b:
                seen.setdefault((tuple(sorted(set(a))), tuple(sorted(set(b)))), []).append(c)
        for (a, b), cs in seen.items():
            print(' cases:', ' '.join(cs))
            print('  S:', *[repr(x) for x in a[:3]], sep='\n     ')
            print('  T:', *[repr(x) for x in b[:3]], sep='\n     ')


def section_of_lines(text):
    """[(section id, line)]. A line belongs to the last heading above it, except a single
    line between blank lines in front of a heading (the title line SHELXL writes above
    the ATOM table), which belongs to that heading. None before the first heading."""
    lines = text.splitlines()
    ids = [heading_ids(x) for x in lines]
    cur, out = None, []
    for k, line in enumerate(lines):
        if ids[k]:
            cur = ids[k][0]
            out.append((cur, line))
            continue
        alone = line.strip() and (k == 0 or not lines[k - 1].strip()) \
            and k + 1 < len(lines) and not lines[k + 1].strip()
        nxt = next((j for j in range(k + 1, len(lines)) if lines[j].strip()), None)
        if alone and nxt is not None and ids[nxt]:
            out.append((ids[nxt][0], line))
        else:
            out.append((cur, line))
    return out


def trail(pairs, stdout=False):
    print('inputs run through by both programs: %d' % len(pairs))
    if stdout:
        pairs = [(c, path_of(c, 'shelxl', 'stdout.txt').read_text(encoding='latin-1'),
                  path_of(c, 'takanawa', 'stdout.txt').read_text(encoding='latin-1')) for c, _, _ in pairs]
    # 1. heading lines: total length (the trailing blanks included) in each program
    print('\n-- heading lines: total length of the line (blanks at the end included)')
    length = {'S': defaultdict(Counter), 'T': defaultdict(Counter)}
    for c, s, t in pairs:
        for key, text in (('S', s), ('T', t)):
            for line in text.splitlines():
                for i in heading_ids(line):
                    length[key][i][len(line)] += 1
    for i, name, _ in SECTIONS:
        if i in length['S'] and i in length['T']:
            ls, lt = sorted(length['S'][i]), sorted(length['T'][i])
            print('%-5s %-40s shelxl %-26s takanawa %s' % (i, name[:40], ls[:5], lt[:5]))
    # 2. lines with the same layout (digits as '#', blanks at the end dropped) in both
    #    listings, aligned per input, whose total length differs
    print('\n-- lines of equal layout whose length differs: section, lines, (SHELXL blanks, takanawa blanks)')
    diff = defaultdict(Counter)
    example = {}
    n_equal = 0
    for c, s, t in pairs:
        sl, tl = section_of_lines(s), section_of_lines(t)
        a, b = [shape(x) for _, x in sl], [shape(x) for _, x in tl]
        for blk in difflib.SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks():
            for k in range(blk.size):
                (sec, ls), (_, lt) = sl[blk.a + k], tl[blk.b + k]
                if not ls.strip():
                    continue
                n_equal += 1
                if len(ls) != len(lt):
                    diff[sec][(trailing_blanks(ls), trailing_blanks(lt))] += 1
                    example.setdefault(sec, (c, shape(ls)[:70]))
    print('lines of equal layout compared: %d' % n_equal)
    for sec, cnt in sorted(diff.items(), key=lambda kv: str(kv[0])):
        print('%-5s %3d lines, e.g. %s: %s' % (sec, sum(cnt.values()), example[sec][0], dict(cnt.most_common(3))))
        print('      %r' % example[sec][1])
    if stdout:
        return
    # 3. sections that only SHELXL writes: lines SHELXL pads (all SHELXL listings)
    print('\n-- SHELXL lines with blanks at the end, in sections takanawa does not write (all SHELXL listings)')
    written = {i for _, _, t in pairs for i in scan(t)}
    cnt, ex = Counter(), {}
    for c in all_cases():
        s = lst_of(c, 'shelxl')
        if s is None:
            continue
        for sec, line in section_of_lines(s):
            if sec not in written and line.strip() and trailing_blanks(line):
                cnt[sec] += 1
                ex.setdefault(sec, (c, len(line), shape(line)[:50]))
    for sec, n in sorted(cnt.items(), key=lambda kv: str(kv[0])):
        print('%-5s %4d lines, e.g. %s, length %d: %r' % ((sec,) + (n,) + ex[sec]))


def gaps(pairs, stdout=False):
    """Blank lines between neighbouring lines (step L-6a).  The non-blank lines of both listings are
    aligned by their layout; for two lines that are next to each other in both sequences the numbers
    of blank lines between them are compared (lines that only one program writes, as a section or a
    warning, break the neighbourhood)."""
    if stdout:
        pairs = [(c, path_of(c, 'shelxl', 'stdout.txt').read_text(encoding='latin-1'),
                  path_of(c, 'takanawa', 'stdout.txt').read_text(encoding='latin-1')) for c, _, _ in pairs]
    print('inputs run through by both programs: %d' % len(pairs))
    bad, total = defaultdict(Counter), 0
    example = {}
    for c, s, t in pairs:
        def prep(text):
            lines = text.splitlines()
            sec = dict()
            cur = None
            keep = []
            for k, line in enumerate(lines):
                ids = heading_ids(line)
                if ids:
                    cur = ids[0]
                if line.strip():
                    keep.append((k, shape(line), cur))
            return keep
        a, b = prep(s), prep(t)
        sm = difflib.SequenceMatcher(None, [x[1] for x in a], [x[1] for x in b], autojunk=False)
        for blk in sm.get_matching_blocks():
            for j in range(blk.size - 1):
                (ka, _, sec), (ka2, _, _) = a[blk.a + j], a[blk.a + j + 1]
                (kb, _, _), (kb2, _, _) = b[blk.b + j], b[blk.b + j + 1]
                total += 1
                gs, gt = ka2 - ka - 1, kb2 - kb - 1
                if gs != gt:
                    bad[sec][(gs, gt)] += 1
                    example.setdefault((sec, gs, gt), (c, a[blk.a + j][1][:60], a[blk.a + j + 1][1][:40]))
    print('neighbouring line pairs compared: %d, with a different number of blank lines: %d'
          % (total, sum(sum(v.values()) for v in bad.values())))
    for sec in sorted(bad, key=str):
        for (gs, gt), n in sorted(bad[sec].items(), key=lambda kv: -kv[1]):
            c, l1, l2 = example[(sec, gs, gt)]
            print('%-5s after %-3s lines: SHELXL %d, takanawa %d blank lines  (%s: %r -> %r)'
                  % (sec, n, gs, gt, c, l1, l2))


def corr_blocks(text):
    """[(None, [|r|...])] of the correlation tables; [(threshold, [])] for `No correlation`."""
    lines, res = text.splitlines(), []
    for k, line in enumerate(lines):
        if line.startswith(' No correlation matrix elements larger'):
            res.append((float(line.split()[-1]), []))
        elif line.startswith(' Largest correlation matrix elements'):
            vals, j = [], k + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            while j < len(lines) and lines[j].strip():
                vals += [abs(float(v)) for v in re.findall(r'(?<![\d.])(-?\d\.\d{3})(?= \S)', lines[j])]
                j += 1
            res.append((None, vals))
    return res


def corr_pairs(text):
    """[(|r|, name 1, name 2)] of the first correlation table, in the order printed."""
    lines = text.splitlines()
    for k, line in enumerate(lines):
        if line.startswith(' Largest correlation matrix elements'):
            j, out = k + 1, []
            while j < len(lines) and not lines[j].strip():
                j += 1
            while j < len(lines) and lines[j].strip():
                out += [(abs(float(v)), a, b) for v, a, b in re.findall(
                    r'(-?\d\.\d{3}) (.+?) / (.+?)(?=\s{3,}-?\d\.\d{3} |\s*$)', lines[j])]
                j += 1
            return out
    return []


def corr():
    for c in all_cases():
        p = path_of(c, 'shelxl')
        if p is None:
            continue
        ins = path_of(c, 'shelxl', 't.ins').read_text(encoding='latin-1')
        m = re.search(r'^MORE\s+(-?\d)', ins, re.M)
        more = m.group(1) if m else 'default'
        for thr, vals in corr_blocks(p.read_text(encoding='latin-1')):
            if vals:
                print('%-15s MORE %-7s %3d elements, |r| from %.3f to %.3f' % (c, more, len(vals), min(vals), max(vals)))
            else:
                print('%-15s MORE %-7s none larger than %.3f' % (c, more, thr))
    # the MORE 2 table against the largest elements of the MORE 3 table (same input, same cycle)
    if path_of('more2', 'shelxl') and path_of('more3', 'shelxl'):
        a, b = corr_pairs(lst_of('more2', 'shelxl')), corr_pairs(lst_of('more3', 'shelxl'))
        top = sorted(b, key=lambda e: -e[0])[:len(a)]
        print('more2 table (%d elements) equals the %d largest of the more3 table (%d elements): %s' % (
            len(a), len(a), len(b), {x[1:] for x in a} == {x[1:] for x in top}))


def main():
    args = sys.argv[1:]
    mode = args[0] if args and args[0] in MODES else 'matrix'
    rest = args[1:] if args and args[0] in MODES else args
    if mode == 'matrix':
        matrix(rest)
    elif mode == 'summary':
        summary(finished_pairs())
    elif mode == 'blanks':
        blanks(finished_pairs())
    elif mode == 'shapes':
        shapes(finished_pairs(), rest)
    elif mode == 'trail':
        trail(finished_pairs(), stdout='stdout' in rest)
    elif mode == 'corr':
        corr()
    elif mode == 'gaps':
        gaps(finished_pairs(), stdout='stdout' in rest)


main()
