"""A survey of the reflection sections of the SHELXL listings that earlier work left under out/ (a
development tool; shelxl is not run, nothing here analyses the shelxl binary).  Step L-6b
(docs/findings/listing-reflections.md, sections 0, 5.3 and 8) used it to check the rules of
`Reflections read`, `Why rejected`, `Inconsistent equivalents` and `Reflection statistics` against about
seventeen hundred inputs; step L-6s (the definition of R(sigma)) reads its result.

usage: survey_listing_reflections.py collect OUT_ROOT COLLECTION.json
           Every OUT_ROOT/**/t.lst that has a t.ins and a t.hkl beside it, was written by SHELXL and has
           the reflection block ("Reflections read, of which" ... the end of "Reflection statistics"):
           one block for each (md5 of the .hkl, text of the block); the first in the order of the paths
           stands for the others.  Writes the blocks (directory, copies, SHELXL version) and the counts.
       survey_listing_reflections.py compare COLLECTION.json RESULT.json [--csv RESULT.csv] [--limit N]
           For each block, takanawa's reflection code (reflections.prepare, the lines of
           listing_values.reflection_lines and listing.reflection_statistics) against the values in the
           SHELXL listing.  RESULT.json has, for each block, `shelxl` and `takanawa` values (read,
           rejected, unique, R(int), R(sigma), the number of inconsistent equivalents, the absence
           violations, ...) and `checks` (True, False, None where a check does not apply); RESULT.csv has
           the same in one row for each block, the columns `shelxl_rint`, `takanawa_rint`,
           `shelxl_rsigma`, `takanawa_rsigma`, `rsigma_diff` ... (the numbers as printed, four decimals).
       survey_listing_reflections.py table RESULT.json [--show N]
           The table of findings section 5.3: matches / inputs for each check, the two kinds of
           `Reflection statistics` (without and with TWIN), the four groups of the difference of R(sigma),
           and the new warnings against the statistics; --show N lists the first N directories of every
           check that has a difference.
       survey_listing_reflections.py breakdown COLLECTION.json [--source LABEL=GLOB ...]
           The counts of findings section 0: the inputs and blocks, the SHELXL versions, the directories
           below OUT_ROOT, the distinct .hkl files (by bytes, by sorted content) and distinct cells with
           their symmetry, and where each .hkl comes from: --source LABEL=GLOB (the reflections of the
           .hkl files), LABEL=res:GLOB (the cell of .res files), LABEL=cif:GLOB (the reflections and the
           cell of the deposits in CIFs; the glob may have **).  An .hkl is labelled by its reflections
           (the terminating line left out) when they are in a given file, else by its cell, else "other".

Run with PYTHONPATH=src: env/bin/python scripts/dev/survey_listing_reflections.py ...
"""
from __future__ import annotations

import argparse
import csv
import glob
import hashlib
import json
import os
import re
import sys
import time
from collections import Counter
from pathlib import Path

START_LINE = re.compile(r'^ +\d+  (Reflections outside|Systematically absent reflections rejected)')
COUNT_LINE = re.compile(r'^ +\d+  Inconsistent equivalents\s*$')
STATISTICS_END = (' Unique reflections possible (Laue group)', ' Unique Friedel pairs possible')
VERSION = re.compile(r'Version\s+(\d{4}/\d+)')
SHELXL_HEADER = re.compile(r'SHELXL -\s+CRYSTAL STRUCTURE REFINEMENT')


# ---- the blocks of a SHELXL listing ----------------------------------------------------------------

def block_bounds(lines):
    """(first line, last line) of the reflection block of a listing: from `Why rejected`, or the counts of
    the rejected reflections, or `Reflections read` to the end of `Reflection statistics`; None without."""
    start = None
    for i, line in enumerate(lines):
        if 'Why rejected (first' in line or START_LINE.match(line) or 'Reflections read, of which' in line:
            start = i
            break
    if start is None:
        return None
    for j in range(len(lines) - 1, start, -1):
        if lines[j].startswith(STATISTICS_END):
            return start, j
    return None


def listing_header(text):
    """(is a SHELXL listing, the version) from the first lines."""
    head = text[:700]
    m = VERSION.search(head)
    return bool(SHELXL_HEADER.search(head)), (m[1] if m else None)


def find_inputs(out_root):
    """(the number of t.lst, the directories that have a t.ins and a t.hkl besides it), in path order."""
    n_lst = 0
    found = []
    for root, dirs, files in os.walk(out_root):
        dirs.sort()
        if 't.lst' not in files:
            continue
        n_lst += 1
        if 't.ins' in files and 't.hkl' in files:
            found.append(root)
    return n_lst, sorted(found)


def collect(out_root, target):
    out_root = Path(out_root)
    n_lst, directories = find_inputs(out_root)
    blocks = {}
    versions = Counter()
    programs = Counter()
    n_blocks_any = 0
    for d in directories:
        try:
            text = (Path(d) / 't.lst').read_text(encoding='latin-1')
        except OSError:
            continue
        is_shelxl, version = listing_header(text)
        programs['SHELXL' if is_shelxl else 'other'] += 1
        if not is_shelxl:
            continue
        lines = text.splitlines()
        bounds = block_bounds(lines)
        if bounds is None or not any('Reflections read, of which' in line for line in lines):
            continue
        n_blocks_any += 1
        versions[version] += 1
        key = (hashlib.md5((Path(d) / 't.hkl').read_bytes()).hexdigest(),
               '\n'.join(line.rstrip() for line in lines[bounds[0]:bounds[1] + 1]))
        if key in blocks:
            blocks[key]['copies'] += 1
            continue
        blocks[key] = {'dir': d, 'rel': str(Path(d).relative_to(out_root)),
                       'top': Path(d).relative_to(out_root).parts[0], 'hkl_md5': key[0],
                       'version': version, 'copies': 1}
    result = {'out_root': str(out_root), 'n_lst': n_lst, 'n_with_ins_and_hkl': len(directories),
              'programs': dict(programs), 'n_shelxl_with_block': n_blocks_any,
              'versions_of_all_with_block': dict(versions), 'blocks': list(blocks.values())}
    Path(target).write_text(json.dumps(result, indent=1))
    print('%d t.lst, %d with t.ins and t.hkl, %d SHELXL listings with the block, %d blocks (%d .hkl)'
          % (n_lst, len(directories), n_blocks_any, len(blocks), len({b['hkl_md5'] for b in blocks.values()})))


# ---- the values of a SHELXL listing ----------------------------------------------------------------

def shelxl_values(text):
    """The reflection values of a SHELXL listing, None without the block."""
    lines = text.splitlines()
    m = re.search(r'^\s*(\d+)\s+Reflections read, of which\s+(\d+)\s+rejected', text, re.M)
    if not m:
        return None
    r = {'read': int(m[1]), 'rejected': int(m[2])}
    m = re.search(r'^\s*(-?\d+) =< h =<\s*(-?\d+),\s*(-?\d+) =< k =<\s*(-?\d+),\s*(-?\d+) =< l =<\s*(-?\d+),'
                  r'\s*Max\. 2-theta =\s*([\d.]+)', text, re.M)
    r['range'] = [int(x) for x in m.groups()[:6]] if m else None
    r['two_theta'] = m[7] if m else None
    m = re.search(r'^\s*(\d+)\s+Systematic absence violations', text, re.M)
    r['violations'] = int(m[1]) if m else None
    m = re.search(r'^\s*(\d+)\s+Inconsistent equivalents\s*$', text, re.M)
    r['inconsistent'] = int(m[1]) if m else None
    m = re.search(r'^\s*(\d+)\s+Unique reflections, of which\s+(\d+)\s+suppressed', text, re.M)
    r['unique'], r['suppressed'] = (int(m[1]), int(m[2])) if m else (None, None)
    m = re.search(r'R\(int\) = ([\d.]+)\s+R\(sigma\) = ([\d.]+)\s+Friedel opposites (merged|not merged)', text)
    r['rint'], r['rsigma'], r['friedel'] = (m[1], m[2], m[3]) if m else (None, None, None)
    m = re.search(r'^ Reflection statistics for (.*)$', text, re.M)
    r['statistics_heading'] = m[1].strip() if m else None
    r['statistics'] = None
    if m:
        start = lines.index(m[0])
        stop = start
        while stop < len(lines) and lines[stop].strip():
            stop += 1
        r['statistics'] = [line.rstrip() for line in lines[start:stop]]
    bounds = block_bounds(lines)
    r['block'] = None
    r['block_blank_lines'] = None
    if bounds:
        stop = next((i for i in range(bounds[0], len(lines)) if COUNT_LINE.match(lines[i])), None)
        if stop is not None:
            r['block'] = [line.rstrip() for line in lines[bounds[0]:stop + 1]]
            k, n = bounds[0], 0
            while k > 0 and not lines[k - 1].strip():
                n, k = n + 1, k - 1
            r['block_blank_lines'] = n
            r['floating_origin'] = 'Floating origin restraints generated' in text
    return r


def fixed(value):
    """A number as the listing prints it (four decimals); None is 0.0000 as the listing writes it."""
    return '%.4f' % (value if value is not None else 0.0)


# ---- the comparison --------------------------------------------------------------------------------

def takanawa_values(d, shelxl):
    """takanawa's reflection values of the input in directory `d`, the extras (twin, ACTA), and the
    checks against `shelxl`.  Raises when takanawa does not read the input."""
    from takanawa import listing, listing_values, reflections
    from takanawa.shelx import build, insfile
    d = Path(d)
    ins_text = (d / 't.ins').read_text(encoding='latin-1')
    ins = insfile.read(ins_text)
    cs = build.crystal_symmetry(ins)
    raw = reflections.read_hklf4((d / 't.hkl').read_text(encoding='latin-1'), cs)
    options = reflections.Options(
        merg=ins.merg, omit_s=ins.omit_s, omit_two_theta=ins.omit_two_theta, omit_hkl=list(ins.omit_hkl),
        shel=ins.shel, hklf_scale=ins.hklf_scale, hklf_sigma_scale=ins.hklf_sigma_scale,
        twin_composite=reflections.twin_composite_of(ins))
    fo, report = reflections.prepare(raw, ins.wavelength, options)
    more = listing_values.more_level(ins)
    expected = []
    floating = listing_values.floating_origin_of(ins, cs.space_group())
    for gap, line in listing_values.reflection_lines(report, more, floating):
        expected.extend([''] * gap + [line])
    lead = 0
    while lead < len(expected) and not expected[lead]:
        lead += 1
    acta = bool(ins.by_keyword('ACTA'))
    twin = bool(ins.by_keyword('TWIN'))
    t = {'read': raw.size(), 'rejected': report.n_rejected, 'unique': report.n_merged,
         'rint': fixed(report.r_int), 'rsigma': fixed(report.r_sigma),
         'rint_exact': report.r_int, 'rsigma_exact': report.r_sigma,
         'inconsistent': report.n_inconsistent, 'violations': report.n_absence_violations,
         'range': list(report.index_range) if report.index_range else None,
         'two_theta': '%.2f' % report.max_two_theta if report.max_two_theta is not None else None,
         'n_systematic_absences': report.n_systematic_absences, 'anomalous': bool(report.anomalous_flag),
         'merg': ins.merg, 'more': more, 'omit_s': ins.omit_s, 'twin': twin, 'acta': acta,
         'cell': cell_key(ins_text), 'space_group': str(cs.space_group_info()),
         'twin_composite': options.twin_composite,
         'block': expected[lead:], 'block_blank_lines': lead}
    statistics = None
    if not acta:
        S, heading, unverified = listing_values.reflection_statistics_of(fo, ins)
        statistics = listing.reflection_statistics(S, heading)
        t.update(statistics_heading=heading, band_possible=list(S.band_possible),
                 n_at_cif_limit=S.n_at_cif_limit, d_min=S.d_min)
    t['statistics'] = statistics
    return t


STATISTICS_ROW = re.compile(r'^ Unique (reflections|Friedel pairs) (found|possible)(?: \((point|Laue) group\))?'
                            r'\s+(\d+)\s+(\d+)\s*$')


def statistics_numbers(lines):
    """{(what, found or possible, group): (all data, d > 0.833)} and the line of the d limits."""
    numbers, limits = {}, None
    for line in lines or ():
        m = STATISTICS_ROW.match(line)
        if m:
            numbers[(m[1], m[2], m[3])] = (int(m[4]), int(m[5]))
        elif line.startswith(' Number of data for d >'):
            limits = line
    return numbers, limits


def checks_of(s, t):
    c = {}
    c['read'] = t['read'] == s['read']
    c['range'] = t['range'] == s['range']
    c['two_theta'] = t['two_theta'] == s['two_theta']
    c['rejected'] = t['rejected'] == s['rejected']
    c['violations'] = t['violations'] == s['violations']
    c['inconsistent'] = t['inconsistent'] == s['inconsistent']
    c['unique'] = t['unique'] == s['unique']
    c['rint'] = t['rint'] == s['rint']
    c['rsigma'] = t['rsigma'] == s['rsigma']
    s_block = s['block'] or []
    t_block = t['block']
    s_rows = [line for line in s_block if 'systematically absent but' in line]
    c['absent_rows'] = ([line for line in t_block if 'systematically absent but' in line] == s_rows
                        if s_rows else None)
    rows = []
    for block in (s_block, t_block):
        k = next((i for i, line in enumerate(block) if 'Inconsistent equivalents (first' in line), None)
        rows.append(None if k is None else [line for line in block[k + 2:] if line.strip()])
    c['inconsistent_rows'] = rows[0] == rows[1] if rows[0] is not None else None
    c['block'] = t_block == s_block
    c['block_blank_lines'] = t['block_blank_lines'] == s['block_blank_lines']
    if t['statistics'] is not None and s['statistics'] is not None:
        c['statistics'] = t['statistics'] == s['statistics']
        a, a_limits = statistics_numbers(s['statistics'])
        b, b_limits = statistics_numbers(t['statistics'])
        c['d_heading'] = a_limits == b_limits
        for name, kind, column in (('found_first', 'found', 0), ('found_second', 'found', 1),
                                   ('possible_first', 'possible', 0), ('possible_second', 'possible', 1)):
            keys = {k for k in a if k[1] == kind} | {k for k in b if k[1] == kind}
            c[name] = all(a.get(k, (None, None))[column] == b.get(k, (None, None))[column] for k in keys)
    else:
        for name in ('statistics', 'd_heading', 'found_first', 'found_second', 'possible_first', 'possible_second'):
            c[name] = None
    return c


def compare(collection, target, csv_target=None, limit=None):
    info = json.loads(Path(collection).read_text())
    results = []
    started = time.time()
    blocks = info['blocks'][:limit] if limit else info['blocks']
    for number, block in enumerate(blocks):
        d = Path(block['dir'])
        record = {'dir': block['dir'], 'rel': block['rel'], 'top': block['top'], 'copies': block['copies'],
                  'hkl_md5': block['hkl_md5'], 'version': block['version'], 'error': None}
        try:
            s = shelxl_values((d / 't.lst').read_text(encoding='latin-1'))
            record['shelxl'] = {k: v for k, v in s.items() if k not in ('block',)}
        except Exception as e:      # noqa: BLE001 - a row of the result
            record['error'] = 'shelxl listing: %r' % (e,)
            results.append(record)
            continue
        try:
            t = takanawa_values(d, s)
        except Exception as e:      # noqa: BLE001 - takanawa does not read the input
            record['error'] = '%s: %s' % (type(e).__name__, str(e)[:100])
            results.append(record)
            continue
        record['takanawa'] = {k: v for k, v in t.items() if k not in ('block',)}
        record['checks'] = checks_of(s, t)
        if t['statistics'] is not None and record['checks']['statistics'] is False:
            record['statistics_differences'] = [
                line for line in _difference(s['statistics'], t['statistics'])]
        if (number + 1) % 200 == 0:
            print('%d / %d blocks, %.0f s' % (number + 1, len(blocks), time.time() - started), file=sys.stderr)
        results.append(record)
    Path(target).write_text(json.dumps({'out_root': info['out_root'], 'results': results}, indent=1))
    print('%d blocks, %d read by takanawa, %d not (%s)' % (
        len(results), sum(1 for r in results if not r['error']), sum(1 for r in results if r['error']),
        '; '.join('%s x%d' % kv for kv in Counter(r['error'].split(':')[0] for r in results if r['error']).most_common(6))))
    if csv_target:
        write_csv(results, csv_target)


def _difference(shelxl, takanawa):
    import difflib
    return [line for line in difflib.unified_diff(shelxl, takanawa, 'shelxl', 'takanawa', lineterm='', n=0)
            if not line.startswith(('---', '+++', '@@'))]


CHECKS = ('read', 'range', 'two_theta', 'rejected', 'violations', 'inconsistent', 'absent_rows',
          'inconsistent_rows', 'unique', 'rint', 'rsigma', 'block', 'block_blank_lines', 'statistics',
          'd_heading', 'found_first', 'found_second', 'possible_first', 'possible_second')
VALUES = ('read', 'rejected', 'unique', 'rint', 'rsigma', 'inconsistent', 'violations')
EXACT = ('rint_exact', 'rsigma_exact')


def rsigma_difference(record):
    """takanawa's R(sigma) (not rounded) less SHELXL's as printed (four decimals), None without both."""
    s, t = record.get('shelxl'), record.get('takanawa')
    if not s or not t or s.get('rsigma') is None:
        return None
    exact = t.get('rsigma_exact')
    return (exact if exact is not None else 0.0) - float(s['rsigma'])


def write_csv(results, target):
    columns = (['dir', 'top', 'copies', 'version', 'error', 'more', 'merg', 'omit_s', 'twin', 'acta',
                'twin_composite', 'friedel']
               + ['%s_%s' % (who, v) for v in VALUES for who in ('shelxl', 'takanawa')]
               + ['takanawa_' + v for v in EXACT] + ['rsigma_diff']
               + ['check_' + c for c in CHECKS])
    with open(target, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        for r in results:
            s, t, c = r.get('shelxl') or {}, r.get('takanawa') or {}, r.get('checks') or {}
            row = [r['dir'], r['top'], r['copies'], r['version'], r['error'] or '', t.get('more', ''),
                   t.get('merg', ''), t.get('omit_s', ''), t.get('twin', ''), t.get('acta', ''),
                   t.get('twin_composite', ''), s.get('friedel') or '']
            for v in VALUES:
                row += [s.get(v, ''), t.get(v, '')]
            row += ['' if t.get(v) is None else repr(t[v]) for v in EXACT]
            diff = rsigma_difference(r)
            row.append('' if diff is None else '%.6f' % diff)
            row += ['' if c.get(name) is None else int(c[name]) for name in CHECKS]
            writer.writerow(row)
    print(target)


# ---- the tables ------------------------------------------------------------------------------------

def table(result, show=0):
    data = json.loads(Path(result).read_text())
    results = data['results']
    read = [r for r in results if not r['error']]
    print('%d blocks; takanawa reads %d; not read: %d' % (len(results), len(read), len(results) - len(read)))
    for kind, n in Counter(r['error'].split(':')[0] + ': ' + r['error'].split(':', 1)[1].strip()[:60]
                           for r in results if r['error']).most_common(8):
        print('    %3d  %s' % (n, kind))
    names = {'read': '`Reflections read` (number)', 'range': 'range (h k l)', 'two_theta': 'Max. 2-theta',
             'rejected': '`rejected`', 'violations': 'Systematic absence violations',
             'inconsistent': '`Inconsistent equivalents` (number)',
             'inconsistent_rows': '`Inconsistent equivalents` (rows)',
             'absent_rows': '`Why rejected` (the absent reflections)', 'unique': '`Unique reflections`',
             'rint': 'R(int) (four decimals)', 'rsigma': 'R(sigma) (four decimals)',
             'block': 'the first block (Why rejected .. Inconsistent equivalents), blank lines in it',
             'block_blank_lines': 'the blank lines before it (one more after `Floating origin restraints generated`)'}
    print()
    for name in ('read', 'range', 'two_theta', 'rejected', 'violations', 'inconsistent', 'inconsistent_rows',
                 'absent_rows', 'rint', 'unique', 'rsigma', 'block', 'block_blank_lines'):
        applicable = [r for r in read if r['checks'].get(name) is not None]
        ok = [r for r in applicable if r['checks'][name]]
        print('%-78s %5d / %d' % (names[name], len(ok), len(applicable)))
        if show and len(ok) != len(applicable):
            for r in [r for r in applicable if not r['checks'][name]][:show]:
                print('        ' + r['rel'])
    print()
    with_statistics = [r for r in read if r['checks'].get('statistics') is not None]
    for label, twin in (('Reflection statistics, without TWIN', False), ('Reflection statistics, with TWIN', True)):
        group = [r for r in with_statistics if r['takanawa']['twin'] == twin]
        ok = [r for r in group if r['checks']['statistics']]
        print('%-78s %5d / %d' % (label, len(ok), len(group)))
        if show:
            for r in [r for r in group if not r['checks']['statistics']][:show]:
                print('        ' + r['rel'] + '\t' + ' | '.join(r['statistics_differences'][:4]))
    print('(without ACTA: %d inputs have ACTA)' % sum(1 for r in read if r['takanawa']['acta']))
    for name, label in (('d_heading', 'the line `Number of data for d > ...`'), ('found_first', 'found, all data'),
                        ('found_second', 'found, d > 0.833'), ('possible_first', 'possible, all data'),
                        ('possible_second', 'possible, d > 0.833')):
        group = [r for r in with_statistics if r['checks'].get(name) is not None]
        ok = [r for r in group if r['checks'][name]]
        print('    %-74s %5d / %d' % (label, len(ok), len(group)))
        if show and len(ok) != len(group):
            for r in [r for r in group if not r['checks'][name]][:show]:
                print('        ' + r['rel'])
    # the distinct cases of the possible reflections of the data: the data's d(min), the cell, the number
    cases = {}
    for r in with_statistics:
        t = r['takanawa']
        possible = statistics_numbers(r['shelxl']['statistics'])[0].get(('reflections', 'possible', 'point'))
        key = (round(t['d_min'], 9), t['cell'], t['space_group'], possible[0] if possible else None)
        cases.setdefault(key, []).append(r['checks']['possible_first'])
    print('    distinct cases of d(min), cell, symmetry and SHELXL possible: %d; possible for all '
          'data equal in %d' % (len(cases), sum(1 for v in cases.values() if all(v))))
    print()
    groups = Counter()
    for r in read:
        diff = rsigma_difference(r)
        if diff is None:
            groups['no R(sigma)'] += 1
        elif abs(diff) <= 0.00005 + 1e-12:
            groups['<= 0.00005 (the same four decimals)'] += 1
        elif abs(diff) <= 0.0001 + 1e-12:
            groups['<= 0.0001'] += 1
        elif abs(diff) <= 0.001 + 1e-12:
            groups['<= 0.001'] += 1
        else:
            groups['> 0.001'] += 1
    print('R(sigma), takanawa less SHELXL:')
    for label in ('<= 0.00005 (the same four decimals)', '<= 0.0001', '<= 0.001', '> 0.001', 'no R(sigma)'):
        print('    %-40s %5d' % (label, groups[label]))
    larger = sum(1 for r in read if (rsigma_difference(r) or 0) > 0.001 + 1e-12)
    print('    of the differences above 0.001, takanawa larger in %d' % larger)
    print()
    print('the warnings of the statistics, against the column they are about:')
    for label, key in (('band below d(min)', 'band'), ('d = 5/6 A', 'limit')):
        crosstab = Counter()
        for r in with_statistics:
            t, c = r['takanawa'], r['checks']
            warned = any(t['band_possible']) if key == 'band' else t['n_at_cif_limit'] > 0
            same = c['possible_first'] if key == 'band' else (c['found_second'] and c['possible_second'])
            crosstab[(warned, same)] += 1
        print('    %-20s the column %s: warned and differs %d, warned and equal %d, not warned and differs %d, '
              'not warned and equal %d' % (label, 'possible, all data' if key == 'band'
                                           else 'found and possible, d > 0.833',
                                           crosstab[(True, False)], crosstab[(True, True)],
                                           crosstab[(False, False)], crosstab[(False, True)]))
        if show:
            for r in [r for r in with_statistics
                      if not (r['checks']['possible_first'] if key == 'band'
                              else (r['checks']['found_second'] and r['checks']['possible_second']))
                      and not (any(r['takanawa']['band_possible']) if key == 'band'
                               else r['takanawa']['n_at_cif_limit'] > 0)][:show]:
                print('        not warned, differs: ' + r['rel'])


# ---- the counts of section 0 -----------------------------------------------------------------------

def content_key(text):
    """The reflections of an .hkl as lines (blank lines and the terminating 0 0 0 line left out)."""
    lines = [line.rstrip() for line in text.splitlines() if line.strip()]
    lines = [line for line in lines if line.split()[:3] != ['0', '0', '0']]
    return hashlib.md5('\n'.join(lines).encode('latin-1')).hexdigest()


def cell_key(ins_text):
    """The cell of a CELL line (six numbers to three decimals), None without."""
    m = re.search(r'^CELL\s+(.*)$', ins_text, re.M | re.I)
    words = m[1].split()[1:7] if m else []
    try:
        return ' '.join('%.3f' % float(x) for x in words) if len(words) == 6 else None
    except ValueError:
        return None


def hkl_sources(specs):
    """(by reflections, by cell): {content key of an .hkl: label} and {cell: label} from specs `LABEL=GLOB`
    (the .hkl files), `LABEL=res:GLOB` (the cell of the .res files) and `LABEL=cif:GLOB` (the deposits in
    the CIFs: their .hkl and the cell of their .res).  The first label of a file or cell stays."""
    by_content, by_cell = {}, {}
    for spec in specs:
        label, pattern = spec.split('=', 1)
        kind, _, pattern = pattern.partition(':') if pattern[:4] in ('cif:', 'res:') else ('hkl', '', pattern)
        for path in sorted(glob.glob(pattern, recursive=True)):
            if kind == 'cif':
                from takanawa.dev import cifref
                try:
                    deposits = cifref.read_deposits(path)
                except Exception:       # noqa: BLE001 - not a SHELXL deposit
                    continue
                for deposit in deposits:
                    if deposit.hkl_text is not None:
                        by_content.setdefault(content_key(deposit.hkl_text), label)
                    cell = cell_key(deposit.res_text or '')
                    if cell:
                        by_cell.setdefault(cell, label)
            elif kind == 'res':
                cell = cell_key(Path(path).read_text(encoding='latin-1'))
                if cell:
                    by_cell.setdefault(cell, label)
            else:
                by_content.setdefault(content_key(Path(path).read_text(encoding='latin-1')), label)
    return by_content, by_cell


def breakdown(collection, specs):
    info = json.loads(Path(collection).read_text())
    blocks = info['blocks']
    print('t.lst under %s: %d; with t.ins and t.hkl: %d; SHELXL listings with the reflection block: %d; '
          'blocks (distinct .hkl and block text): %d' % (info['out_root'], info['n_lst'], info['n_with_ins_and_hkl'],
                                                         info['n_shelxl_with_block'], len(blocks)))
    print('program of the listing (with t.ins and t.hkl):', info['programs'])
    print('SHELXL version of the listings with the block:', info['versions_of_all_with_block'])
    print('SHELXL version of the blocks:', dict(Counter(b['version'] for b in blocks)))
    md5s = {b['hkl_md5'] for b in blocks}
    sorted_content = {}
    cells = {}
    cell_of = {}
    content_of = {}
    for b in blocks:
        d = Path(b['dir'])
        hkl_text = (d / 't.hkl').read_text(encoding='latin-1')
        if b['hkl_md5'] not in sorted_content:
            lines = sorted(line.rstrip() for line in hkl_text.splitlines() if line.strip())
            sorted_content[b['hkl_md5']] = hashlib.md5('\n'.join(lines).encode('latin-1')).hexdigest()
        ins = (d / 't.ins').read_text(encoding='latin-1')
        symm = sorted(' '.join(m.upper().split()) for m in re.findall(r'^SYMM\s+(.*)$', ins, re.M | re.I))
        latt = re.search(r'^LATT\s+(\S+)', ins, re.M | re.I)
        cell = cell_key(ins)
        cell_of[b['hkl_md5']] = cell
        content_of[b['hkl_md5']] = content_key(hkl_text)
        cells.setdefault(b['hkl_md5'], set()).add((cell, latt[1] if latt else None, tuple(symm)))
    print('distinct .hkl by bytes: %d; by sorted lines (the same data in another order): %d'
          % (len(md5s), len(set(sorted_content.values()))))
    structures = set()
    for key in cells.values():
        structures |= key
    print('distinct cells with LATT and SYMM (derived .hkl keep the cell of their source): %d' % len(structures))
    print('distinct cells (three decimals): %d' % len({c for c in cell_of.values() if c}))
    if specs:
        by_content, by_cell = hkl_sources(specs)

        def label(md5):
            if content_of[md5] in by_content:
                return by_content[content_of[md5]] + ' (the same reflections)'
            if cell_of[md5] in by_cell:
                return by_cell[cell_of[md5]] + ' (the same cell, other reflections)'
            return 'other (synthetic, or a source that was not given)'
        labels = {md5: label(md5) for md5 in md5s}
        print('.hkl by source (distinct .hkl):', dict(Counter(labels.values())))
        print('blocks by source:', dict(Counter(labels[b['hkl_md5']] for b in blocks)))
        cells_by_label = {}
        for md5, lab in labels.items():
            cells_by_label.setdefault(lab, set()).add(cell_of[md5])
        print('distinct cells by source:', {lab: len(c) for lab, c in cells_by_label.items()})
        given = set().union(*(c for lab, c in cells_by_label.items() if not lab.startswith('other')))
        print('distinct cells that belong to a given source: %d; of no given source: %d'
              % (len(given), len(set(cell_of.values()) - given)))
    print('\ndirectories below the root (blocks):')
    for top, n in sorted(Counter(b['top'] for b in blocks).items(), key=lambda kv: (-kv[1], kv[0])):
        print('    %4d  %s' % (n, top))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('collect')
    p.add_argument('out_root')
    p.add_argument('collection')
    p = sub.add_parser('compare')
    p.add_argument('collection')
    p.add_argument('result')
    p.add_argument('--csv')
    p.add_argument('--limit', type=int)
    p = sub.add_parser('table')
    p.add_argument('result')
    p.add_argument('--show', type=int, default=0)
    p = sub.add_parser('breakdown')
    p.add_argument('collection')
    p.add_argument('--source', action='append', default=[])
    args = parser.parse_args(argv)
    if args.command == 'collect':
        collect(args.out_root, args.collection)
    elif args.command == 'compare':
        compare(args.collection, args.result, args.csv, args.limit)
    elif args.command == 'table':
        table(args.result, args.show)
    else:
        breakdown(args.collection, args.source)


if __name__ == '__main__':
    main()
