"""Read the parameter tables and the correlation tables of past SHELXL listings and count what the rules of
takanawa's tables (src/takanawa/cycle_tables.py) rest on (step L-6c, docs/findings/listing-atoms.md).  shelxl is
not run: the listings are the saved ones of the main checkout's out/ (SHELXL 2025/1, one copy of each content).

usage: probe_listing_atoms_rules.py [--root DIR] [--details] [--limit N] [--pairs [DIR ...]]

For every listing with MORE below 3 (the parameter table lists only some rows) and for every cycle with a
table, the cycle is told by its place: `last` (the last cycle of a run that ends with the final structure
factor calculation), `first`, `middle` (the others) and `terminated` (the last cycle of a run that SHELXL stops:
REFINEMENT UNSTABLE, BAD AFIX ...; it did not know that the cycle was the last).  The rule of a row that
is not always listed (not OSF, FVAR, BASF, EXTI, SWAT) is "listed when |shift/esd| is above T".  What the
listing alone tells about T, per MORE and place:

- the listed rows give an upper bound: T is below the smallest |shift/esd| of a listed row;
- the line `Maximum = X for P` gives a lower bound where P is not in the table (P is not listed, so |X| <= T);
  `Maximum` is the largest |shift/esd| of all the parameters, which the tables of MORE 3 show (the same
  count `maximum check` below).

The tool prints, per class: the tables, the lower bound (the largest |X| of a hidden P), the upper bound (the
smallest listed |shift/esd|), the tables that no single T explains (a listed row below a hidden maximum in the
same table, which cannot be), and for T in 1/3, 0.5, 1, 3 the number of tables the rule T agrees with.  The same
reading counts the correlation tables: per MORE and place the tables, the most elements, how many tables
have that many, the smallest |r|, and the `No correlation matrix elements larger than` message.  The cut of the
MORE 3 tables follows `-c` (the command line of the listing).

`--pairs` adds the bounds that come from two listings of one input run with different MORE (the same .ins but
for MORE and L.S.; the MORE 3 listing gives the shift/esd of every row), which pin T down to a few hundredths;
the directories after it are searched too (the runs of this step).  The non-integer MORE values are listed on
their own, with the same bounds.
"""
from collections import Counter, defaultdict
from pathlib import Path
import hashlib
import re
import sys

MAIN = Path(str(Path.home()) + '/claude/takanawa')

ALWAYS = ('OSF', 'FVAR', 'BASF', 'EXTI', 'SWAT')
NUMBER = r'-?\d+\.\d+'
ROW = re.compile(r'^ *(\d+) +(' + NUMBER + r') +(' + NUMBER + r') +(' + NUMBER + r') +(\S.*?) *$')
MAXIMUM = re.compile(r'Maximum = +(' + NUMBER + r') for +(.*?) *$')
ENTRY = re.compile(r'(' + NUMBER + r') (.+?) / (.+?)(?=\s{3,}' + NUMBER + r' |\s*$)')
CYCLE = re.compile(r'^ Least-squares cycle +(\d+)', re.M)
MORE_LINE = re.compile(r'^ MORE\s+(\S+)', re.M)
MEAN = re.compile(r'Mean shift/esd = +(-?\d+\.\d+)')
COMMAND = re.compile(r'^ Command line parameters: .*-c(\d+)', re.M)
PLACES = ('first', 'middle', 'terminated', 'last')
THRESHOLDS = (1.0 / 3.0, 0.5, 1.0, 3.0)


def squeeze(name):
    return ' '.join(name.split())


def is_always(name):
    return name.split()[0] in ALWAYS or name.startswith('FVAR')


def shelxl_listings(root):
    """(path, text) of each saved SHELXL listing of the root, one per content."""
    seen = set()
    for lst in sorted(Path(root).rglob('*.lst')):
        try:
            text = lst.read_text(encoding='latin-1')
        except OSError:
            continue
        if 'shift/esd  parameter' not in text or 'SHELXL' not in text[:2500] or 'takanawa' in text[:800]:
            continue
        key = hashlib.md5(text.split('\n', 6)[-1].encode('latin-1')).hexdigest()
        if key in seen:
            continue
        seen.add(key)
        yield lst, text


def read_cycles(text):
    """[(cycle, parameter rows or None, (X, P) of the Maximum line or None, correlation block)] of a listing.
    The correlation block is ('none', limit) for `No correlation matrix elements larger than limit`,
    ('table', [r ...]) or None."""
    parts = CYCLE.split(text)
    if len(parts) == 1:
        parts = [None, '1', text]        # MORE 0: SHELXL writes no cycle headers, one table at the end
    cycles = []
    for number, chunk in zip(parts[1::2], parts[2::2]):
        lines = chunk.split('\n')
        rows, maximum, corr = None, None, None
        after_table = 0                    # the Maximum line of the cycle is the first after its table
        for k, line in enumerate(lines):
            if 'shift/esd  parameter' in line:
                rows = []
                j = k + 1
                while j < len(lines):
                    m = ROW.match(lines[j])
                    if m:
                        rows.append((int(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4)),
                                     squeeze(m.group(5))))
                    elif lines[j].strip():
                        break
                    j += 1
                after_table = j
                break
        for k, line in enumerate(lines):
            m = MAXIMUM.search(line) if k >= after_table else None
            if m and maximum is None:
                maximum = (float(m.group(1)), squeeze(m.group(2)))
            if line.startswith(' Largest correlation matrix elements'):
                values = []
                j = k + 2
                while j < len(lines) and lines[j].strip():
                    values += [float(e.group(1)) for e in ENTRY.finditer(lines[j])]
                    j += 1
                corr = ('table', values)
            elif line.startswith(' No correlation matrix elements larger than'):
                corr = ('none', line.split()[-1])
            if line.startswith(' ATOM ') or line.startswith(' Final Structure'):
                break
        cycles.append((int(number), rows, maximum, corr))
    return cycles


def more_of(text):
    head = re.split(r'^ Least-squares cycle|^ +N +value +esd', text, maxsplit=1, flags=re.M)[0]
    values = MORE_LINE.findall(head)
    return values[-1] if values else 'default'


def more_class(more):
    if more == 'default':
        return '1'
    try:
        value = float(more)
    except ValueError:
        return 'bad:' + more
    return str(int(value)) if value == int(value) else more


class Bounds:
    """What the tables of one class say about the threshold T of the listed rows."""

    def __init__(self):
        self.tables = 0
        self.with_maximum = 0
        self.hidden = []                 # |X| of the tables whose P is not listed
        self.shown = []                  # the |shift/esd| of the listed rows that are not always listed
        self.contradict = []             # (file, cycle): a listed row below the hidden maximum
        self.agree = Counter()           # T -> tables the rule T agrees with
        self.no_row_shown = 0

    def add(self, where, rows, maximum):
        self.tables += 1
        conditional = [abs(r[3]) for r in rows if not is_always(r[4])]
        names = {r[4] for r in rows}
        hidden = None
        if maximum is not None:
            self.with_maximum += 1
            if maximum[1] not in names:
                hidden = abs(maximum[0])
                self.hidden.append(hidden)
        self.shown += conditional
        if not conditional:
            self.no_row_shown += 1
        if hidden is not None and conditional and min(conditional) < hidden - 0.0006:
            self.contradict.append((where, hidden, min(conditional)))
        for t in THRESHOLDS:
            if conditional and min(conditional) <= t:
                continue
            if hidden is not None and hidden > t + 0.0006:
                continue
            self.agree[t] += 1

    def lines(self, label):
        lower = max(self.hidden) if self.hidden else None
        upper = min(self.shown) if self.shown else None
        out = ['%-22s tables %5d  with Maximum %5d  hidden-P %5d  shown rows %6d  no conditional row %5d'
               % (label, self.tables, self.with_maximum, len(self.hidden), len(self.shown), self.no_row_shown),
               '%-22s T above %s and below %s;  no single T in %d tables;  agree with T = %s'
               % ('', '%.3f' % lower if lower is not None else '-', '%.3f' % upper if upper is not None else '-',
                  len(self.contradict),
                  ', '.join('%.3f: %d' % (t, self.agree[t]) for t in THRESHOLDS))]
        return out


class Correlations:
    def __init__(self):
        self.tables = 0
        self.sizes = Counter()
        self.smallest = None
        self.none = Counter()
        self.limit_values = Counter()

    def add(self, corr):
        if corr is None:
            return
        kind, value = corr
        if kind == 'none':
            self.none[value] += 1
            return
        self.tables += 1
        self.sizes[len(value)] += 1
        if value:
            low = min(abs(v) for v in value)
            self.smallest = low if self.smallest is None else min(self.smallest, low)

    def line(self, label):
        biggest = max(self.sizes) if self.sizes else 0
        return ('%-22s tables %5d  most elements %4d in %5d tables  smallest |r| %s  none-message %s'
                % (label, self.tables, biggest, self.sizes[biggest] if biggest else 0,
                   '%.3f' % self.smallest if self.smallest is not None else '-', dict(self.none) or '-'))


def n_cycles(text):
    return len(re.findall(r'^ Mean shift/esd', text, re.M))


def pair_bounds(root, extra=()):
    """The bounds of T from listings of one input run with different MORE: the same .ins (the lines MORE, L.S.
    and CGLS left out) and a MORE 3 listing, whose table has every row.  A cycle of another MORE is the same
    cycle when its `Maximum` line equals that of the MORE 3 cycle; the rows of MORE 3 that the other
    table does not have are hidden, the others shown, which gives the bounds with the shifts themselves.
    `extra` are more directories of listings (the runs of this step: out/l6c/more_pairs)."""
    groups = defaultdict(list)
    for base in (root, *extra):
        for path, text in shelxl_listings(base):
            head = re.split(r'^ (?:MORE|HKLF)', text, maxsplit=1, flags=re.M)[0]      # the echo of the .ins up to MORE (the listing of MORE 0 echoes no more)
            head = '\n'.join(line for line in head.split('\n')[6:] if not re.match(r' (MORE|L\.S\.|CGLS)\b', line))
            first = re.search(r'^ wR2 = .* before cycle +1 .*$', text, re.M)    # the start of the refinement
            groups[(head, first.group(0) if first else None)].append((more_class(more_of(text)), path, text))
    stat = defaultdict(lambda: [0.0, 1e9, 0])
    for items in groups.values():
        by_cycles = {}
        for more, path, text in items:
            if more == '3' and ' Final Structure Factor' in text:
                by_cycles.setdefault(n_cycles(text), read_cycles(text))
        for more, path, text in items:
            cycles_full = by_cycles.get(n_cycles(text))
            if more == '3' or cycles_full is None:
                continue
            complete = ' Final Structure Factor' in text
            cycles = read_cycles(text)
            for k, (number, rows, maximum, corr) in enumerate(cycles):
                if rows is None:
                    continue
                if len(cycles) == 1 and len(cycles_full) > 1:
                    k = len(cycles_full) - 1             # MORE 0: the table of the last cycle
                if k >= len(cycles_full) or cycles_full[k][2] != maximum:
                    continue
                last = k == len(cycles_full) - 1 and complete
                place = 'last' if last else ('first' if k == 0 else 'middle')
                shifts = {x[4]: abs(x[3]) for x in cycles_full[k][1] if not is_always(x[4])}
                shown = {x[4] for x in rows}
                hidden = [v for n, v in shifts.items() if n not in shown]
                listed = [v for n, v in shifts.items() if n in shown]
                entry = stat[(more, place)]
                if hidden:
                    entry[0] = max(entry[0], max(hidden))
                if listed:
                    entry[1] = min(entry[1], min(listed))
                entry[2] += 1
    return stat


def main(argv):
    root = MAIN / 'out'
    details = '--details' in argv
    limit = None
    if '--root' in argv:
        root = Path(argv[argv.index('--root') + 1])
    if '--limit' in argv:
        limit = int(argv[argv.index('--limit') + 1])
    bounds = defaultdict(Bounds)
    corr = defaultdict(Correlations)
    cut = defaultdict(Counter)           # -c of the command line -> sizes of MORE 3 tables
    maximum_check = Counter()
    mean_check = Counter()
    files = Counter()
    for count, (path, text) in enumerate(shelxl_listings(root)):
        if limit is not None and count >= limit:
            break
        more = more_class(more_of(text))
        c = COMMAND.search(text)
        cycles = read_cycles(text)
        means = [float(x) for x in MEAN.findall(text)]
        files[more] += 1
        complete = ' Final Structure Factor' in text
        files['complete' if complete else 'terminated'] += 1
        for k, (number, rows, maximum, correlation) in enumerate(cycles):
            # a run that ends early (REFINEMENT UNSTABLE, BAD AFIX ...) has no last cycle: SHELXL did not know it
            if k == len(cycles) - 1:
                place = 'last' if complete else 'terminated'
            else:
                place = 'first' if k == 0 else 'middle'
            if rows is not None:
                if maximum is not None and rows and more in ('3', '4', '5'):
                    best = max(rows, key=lambda r: abs(r[3]))
                    same = abs(abs(best[3]) - abs(maximum[0])) < 0.0015
                    maximum_check['maximum is the largest |shift/esd| of the table'
                                  if same else 'it is not'] += 1
                if rows and more in ('3', '4', '5') and len(means) == len(cycles):
                    mean = sum(abs(x[3]) for x in rows) / len(rows)
                    mean_check['mean is the mean |shift/esd| over the rows of the table (OSF and every FVAR in)'
                               if abs(mean - means[k]) < 0.0006 else 'it is not'] += 1
                if more not in ('3', '4', '5') and rows:
                    bounds[(more, place)].add('%s:%d' % (path, number), rows, maximum)
            corr[(more, place)].add(correlation)
            if more in ('3', '4', '5') and correlation and correlation[0] == 'table' and c:
                cut[c.group(1)][len(correlation[1])] += 1
    print('listings by MORE:', dict(sorted(files.items())))
    if '--pairs' in argv:
        print()
        print('== T from the shifts of the MORE 3 listing of the same input (pairs of listings) ==')
        extra = [Path(a) for a in argv[argv.index('--pairs') + 1:] if not a.startswith('--')]
        for key, (low, high, n) in sorted(pair_bounds(root, extra).items(), key=lambda kv: (kv[0][0], PLACES.index(kv[0][1]))):
            print('MORE %-3s %-8s tables %3d   T above %.3f and below %s' % (key + (n, low, '%.3f' % high if high < 1e8 else '-')))
        print()
    print('maximum check (MORE 3 and more):', dict(maximum_check))
    print('mean check (MORE 3 and more):', dict(mean_check))
    print()
    print('== the rows of the parameter tables (MORE below 3 and the bounds of the threshold T) ==')
    for key in sorted(bounds, key=lambda k: (k[0], PLACES.index(k[1]))):
        for line in bounds[key].lines('MORE %s %s' % key):
            print(line)
        if details:
            for item in bounds[key].contradict[:10]:
                print('      no single T:', item)
    print()
    print('== the correlation tables ==')
    for key in sorted(corr, key=lambda k: (k[0], PLACES.index(k[1]))):
        print(corr[key].line('MORE %s %s' % key))
    print()
    print('== the size of the correlation tables of MORE 3 and more, by the -c of the command line ==')
    for c in sorted(cut):
        sizes = cut[c]
        biggest = max(sizes)
        print('-c%s: tables %d, most elements %d in %d tables' % (c, sum(sizes.values()), biggest, sizes[biggest]))


if __name__ == '__main__':
    main(sys.argv[1:])
