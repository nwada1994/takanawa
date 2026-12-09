"""Inputs for the shelxl runs of step L-6b (the reflection sections of name.lst) and a reader of the
reflection sections of a SHELXL listing (a development tool; nothing here analyses the shelxl binary).

usage: probe_listing_reflections.py make NAME MORE     write out/l6b/runs/NAME/t.ins and t.hkl
       probe_listing_reflections.py shelxl NAME        run shelxl in that directory (lock, -t1, 2g; counted in
                                                       out/l6b/runs/shelxl_runs.log)
       probe_listing_reflections.py predict NAME       what takanawa's reflection code makes of that input
       probe_listing_reflections.py compare LABEL      the values of the reflection sections in out/LABEL/<case>/takanawa
                                                       against the saved SHELXL listings of the 40 inputs
       probe_listing_reflections.py offline CASE...    the same for inputs takanawa refuses, from the reflections alone

The synthetic input (docs/findings/listing-reflections.md, section 7): the saved COD 1573263 input of
the listing survey (out/listing-survey/more3 of the main checkout), its reflections in a random order,
SHEL 8 0.8 and OMIT -2 40 together, 88 absent measurements added to the 61 of the data, and equivalents
added to single measurements so that their esd of the mean is 4.6 ... 5.4 times their sigma (n = 2 and 3).
"""
from pathlib import Path
import re
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')
BASE = MAIN / 'out/listing-survey/more3/shelxl'
RUNS = ROOT / 'out/l6b/runs'


def make(name, more):
    """out/l6b/runs/NAME: the saved input 1573263 with the reflections of `synthetic_hkl`, MORE `more`,
    SHEL 8 0.8 and OMIT -2 40 (L.S. 0)."""
    from takanawa.dev import listing_reflections_check as check
    out = RUNS / name
    out.mkdir(parents=True, exist_ok=True)
    (out / 't.hkl').write_text(check.synthetic_hkl((BASE / 't.hkl').read_text(encoding='latin-1')),
                               encoding='latin-1')
    ins = (BASE / 't.ins').read_text(encoding='latin-1')
    ins = re.sub(r'^L\.S\. .*$', 'L.S. 0', ins, flags=re.M)
    ins = re.sub(r'^MORE .*$', 'MORE %s' % more, ins, flags=re.M)
    ins = ins.replace('MORE %s' % more, 'MORE %s\nSHEL 8 0.8\nOMIT -2 40' % more, 1)
    (out / 't.ins').write_text(ins, encoding='latin-1')
    print(out)


def shelxl(name):
    from takanawa.dev import shelxl as sx
    out = RUNS / name
    for suffix in ('lst', 'res', 'fcf', 'cif'):
        (out / ('t.' + suffix)).unlink(missing_ok=True)
    started = time.time()
    p = sx.run(str(out), 't', flags=('-t1',), mem='2g', timeout=3600)
    (out / 'stdout.txt').write_text(p.stdout)
    with open(RUNS / 'shelxl_runs.log', 'a') as log:
        log.write('%s %s rc=%s %.0fs\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), name, p.returncode,
                                           time.time() - started))
    print(name, 'rc', p.returncode)


def predict(name):
    sys.path.insert(0, str(ROOT / 'src'))
    from takanawa import reflections
    from takanawa.shelx import build, insfile
    d = RUNS / name
    p = insfile.read((d / 't.ins').read_text(encoding='latin-1'))
    raw = reflections.read_hklf4((d / 't.hkl').read_text(encoding='latin-1'), build.crystal_symmetry(p))
    options = reflections.Options(merg=p.merg, omit_s=p.omit_s, omit_two_theta=p.omit_two_theta,
                                  omit_hkl=list(p.omit_hkl), shel=p.shel)
    fo, report = reflections.prepare(raw, p.wavelength, options)
    print('read', raw.size(), 'rejected', report.n_rejected, 'shel', report.n_outside_shel,
          'omit-limit', report.n_outside_omit_limit, 'absent', report.n_systematic_absences)
    print('violations', report.n_absence_violations, 'inconsistent', report.n_inconsistent)
    for row in report.inconsistent:
        print('  ', row)


VALUE_ROWS = re.compile(r'^\s*(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(\S.*)$')


def values(text):
    """The values of the reflection sections of a listing, by name (None where a section is not there)."""
    out = {}
    lines = text.splitlines()
    m = re.search(r'^\s*(\d+)\s+Reflections read, of which\s+(\d+)\s+rejected', text, re.M)
    if not m:
        return None
    out['read'], out['rejected'] = int(m[1]), int(m[2])
    m = re.search(r'^(.* =< h =<.*Max\. 2-theta =\s*[\d.]+)', text, re.M)
    out['range and 2-theta'] = m[1].strip() if m else None
    m = re.search(r'^\s*(\d+)\s+Systematic absence violations', text, re.M)
    out['violations'] = int(m[1]) if m else None
    m = re.search(r'^\s*(\d+)\s+Inconsistent equivalents\s*$', text, re.M)
    out['inconsistent'] = int(m[1]) if m else None
    out['counts'] = re.findall(r'^\s*(\d+)  (Reflections outside[^\n]*|Systematically absent reflections rejected)\s*$', text, re.M)
    rows = []
    for k, line in enumerate(lines):
        if 'Why rejected (first' in line:
            j = k + 1
            while j < len(lines) and (VALUE_ROWS.match(lines[j]) or not lines[j].strip() or '** etc. **' in lines[j]):
                rows.append(lines[j].rstrip())
                j += 1
    out['why rows'] = [r for r in rows if r]
    out['inconsistent rows'] = []
    for k, line in enumerate(lines):
        if 'Inconsistent equivalents (first' in line:
            j = k + 2
            while j < len(lines) and lines[j].strip():
                out['inconsistent rows'].append(lines[j].rstrip())
                j += 1
    m = re.search(r'^\s*(\d+)\s+Unique reflections, of which', text, re.M)
    out['unique'] = int(m[1]) if m else None
    m = re.search(r'^ Reflection statistics for .*?\n(?: .*\n){2,8}', text, re.M)
    out['statistics'] = [l.rstrip() for l in m[0].splitlines()] if m else None
    return out


def compare(label):
    """For every input both programs ran through: which values of the reflection sections agree."""
    shelxl_dirs = (MAIN / 'out/l6survey', MAIN / 'out/listing-survey')
    rows = []
    for case_dir in sorted((ROOT / 'out' / label).iterdir()):
        case = case_dir.name
        t = case_dir / 'takanawa' / 't.lst'
        s = next((base / case / 'shelxl' / 't.lst' for base in shelxl_dirs
                  if (base / case / 'shelxl' / 't.lst').exists()), None)
        if s is None or not t.exists():
            continue
        a, b = values(s.read_text(encoding='latin-1')), values(t.read_text(encoding='latin-1'))
        if a is None or b is None:
            continue
        different = [k for k in a if a[k] != b.get(k)]
        rows.append((case, different))
    print('%d inputs; every value equal in %d' % (len(rows), sum(1 for _, d in rows if not d)))
    for case, different in rows:
        print('  %-18s %s' % (case, 'equal' if not different else 'DIFFERENT: ' + ', '.join(different)))


def offline(case):
    """The reflection sections of an input takanawa does not run through (it refuses the input) as the
    code of the step writes them from the reflections alone, against the saved SHELXL listing: the
    differences (empty when they agree) or an error text."""
    sys.path.insert(0, str(ROOT / 'src'))
    from takanawa import listing, listing_values, reflections
    from takanawa.dev import listing_reflections_check as check
    from takanawa.shelx import build, insfile
    d = next(base / case / 'shelxl' for base in (MAIN / 'out/l6survey', MAIN / 'out/listing-survey')
             if (base / case / 'shelxl' / 't.lst').exists())
    ins = insfile.read((d / 't.ins').read_text(encoding='latin-1'))
    raw = reflections.read_hklf4((d / 't.hkl').read_text(encoding='latin-1'), build.crystal_symmetry(ins))
    options = reflections.Options(merg=ins.merg, omit_s=min(ins.omit_s, 0.0), omit_two_theta=ins.omit_two_theta,
                                  omit_hkl=list(ins.omit_hkl), shel=ins.shel, hklf_scale=ins.hklf_scale,
                                  hklf_sigma_scale=ins.hklf_sigma_scale,
                                  twin_composite=reflections.twin_composite_of(ins))
    fo, report = reflections.prepare(raw, ins.wavelength, options)
    more = listing_values.more_level(ins)
    lines = []
    floating = listing_values.floating_origin_of(ins, build.crystal_symmetry(ins).space_group())
    for gap, line in listing_values.reflection_lines(report, more, floating):
        lines.extend([''] * gap + [line])
    lines += ['', listing.unique_reflections(report.n_merged, 0), '',
              listing.friedel_merging(report.r_int, report.r_sigma, report.anomalous_flag), '',
              listing.data_memory(1, 0), '', '']
    statistics, heading, _ = listing_values.reflection_statistics_of(fo, ins)
    lines += listing.reflection_statistics(statistics, heading)
    text = (d / 't.lst').read_text(encoding='latin-1')
    return check.differences(text, '\n'.join(lines) + '\n')


def compare_offline(cases):
    for case in cases:
        try:
            diff = offline(case)
            print('  %-12s %s' % (case, 'equal' if not diff else 'DIFFERENT (%d lines): %s' % (len(diff), diff[:6])))
        except Exception as e:      # noqa: BLE001 - a line of the table
            print('  %-12s %r' % (case, e))


if __name__ == '__main__':
    command = sys.argv[1]
    if command == 'make':
        make(sys.argv[2], sys.argv[3])
    elif command == 'shelxl':
        shelxl(sys.argv[2])
    elif command == 'predict':
        predict(sys.argv[2])
    elif command == 'compare':
        compare(sys.argv[2])
    elif command == 'offline':
        compare_offline(sys.argv[2:])
