"""Run takanawa on inputs of past shelxl runs (a .ins, .hkl and .lst of shelxl in one directory under the main
checkout's out/) and compare the tables of the atoms and of the cycles with shelxl's (step L-6c).

usage: probe_listing_atoms_past.py collect OUT.json [--max-hkl-kb N]   find the runs (shelxl 2025/1 listings
                                                                    with a table of the atoms)
       probe_listing_atoms_past.py run LABEL OUT.json [--limit N] [--every K]   run takanawa (4 at a time) into
                                                                    out/LABEL/<n>/ (every K-th run)
       probe_listing_atoms_past.py compare LABEL OUT.json [--details]  the tables against shelxl's
shelxl is not run.  The criteria are those of docs/spec.md section 2 (takanawa/dev/listing_atoms_check.py);
the runs are of any state of convergence, so the values of the atoms are compared only where both programs ran
the same number of cycles to the end.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess
import sys
import time

from takanawa.dev import listing_atoms_check as lac

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')


def collect(out_json, max_hkl_kb=1500):
    found, seen = [], set()
    for lst in sorted((MAIN / 'out').rglob('*.lst')):
        if 'shelxl' not in lst.parts[-3:-1] and 'shelxl' not in str(lst.parent):
            continue
        ins, hkl = lst.with_suffix('.ins'), lst.with_suffix('.hkl')
        if not ins.exists() or not hkl.exists() or hkl.stat().st_size > max_hkl_kb * 1024:
            continue
        try:
            text = lst.read_text(encoding='latin-1')
        except OSError:
            continue
        if ' ATOM ' not in text or 'SHELXL' not in text[:2500] or 'takanawa' in text[:800]:
            continue
        key = hashlib.md5((ins.read_bytes() + hkl.read_bytes())).hexdigest()
        if key in seen:
            continue
        seen.add(key)
        found.append({'lst': str(lst), 'ins': str(ins), 'hkl': str(hkl), 'name': lst.stem,
                      'id': len(found), 'path': str(lst.parent.relative_to(MAIN / 'out'))})
    Path(out_json).write_text(json.dumps(found, indent=1))
    print(len(found), 'runs')


def run_one(args):
    label, item = args
    dest = ROOT / 'out' / label / ('%04d' % item['id'])
    dest.mkdir(parents=True, exist_ok=True)
    name = 't'
    (dest / 't.ins').write_bytes(Path(item['ins']).read_bytes())
    (dest / 't.hkl').write_bytes(Path(item['hkl']).read_bytes())
    for suffix in ('lst', 'res', 'fcf'):
        (dest / ('t.' + suffix)).unlink(missing_ok=True)
    code = ('import io\nfrom takanawa import job\ns = io.StringIO()\n'
            'job.run("t", threads=1, stream=s, flags={"t": 1})\n')
    started = time.time()
    env = dict(os.environ, PYTHONPATH=str(ROOT / 'src'))
    try:
        p = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, cwd=str(dest),
                           env=env, timeout=900)
        rc = p.returncode
    except subprocess.TimeoutExpired:
        rc = 'timeout'
    return item['id'], rc, time.time() - started


def run(label, out_json, limit=None, every=1):
    items = json.loads(Path(out_json).read_text())[::every][:limit]
    with ProcessPoolExecutor(4) as pool:
        for i, rc, seconds in pool.map(run_one, [(label, item) for item in items]):
            print('%04d rc=%s %.0fs' % (i, rc, seconds), flush=True)


def compare(label, out_json, details=False):
    items = json.loads(Path(out_json).read_text())
    totals = {}
    classes = {}
    for item in items:
        t = ROOT / 'out' / label / ('%04d' % item['id']) / 't.lst'
        if not t.exists():
            continue
        s_text = Path(item['lst']).read_text(encoding='latin-1')
        t_text = t.read_text(encoding='latin-1')
        if ' Final Structure Factor' not in t_text:
            classes['takanawa did not finish'] = classes.get('takanawa did not finish', 0) + 1
            continue
        sa, ta = lac.read_atom_table(s_text), lac.read_atom_table(t_text)
        if ta is None:
            more0 = bool(re.search(r'^ MORE\s+0', s_text, re.M))
            classes['no table of atoms'] = classes.get('no table of atoms', 0) + 1
            continue
        da, ca = lac.atom_differences(sa, ta)
        sp, tp = lac.read_parameter_tables(s_text), lac.read_parameter_tables(t_text)
        dp, cp = lac.parameter_differences(sp, tp)
        sc, tc = lac.read_correlations(s_text), lac.read_correlations(t_text)
        dc, cc = lac.correlation_differences(sc, tc)
        form_a = [d for d in da if d[0] in ('names', 'row form', 'esd row form', 'esd row', 'title line', 'table')]
        form_p = [d for d in dp if d[0] in ('number of tables', 'rows of the last table')]
        form_c = [d for d in dc if d[0] in ('number of tables', 'none')]
        key = ('forms ok' if not (form_a or form_p or form_c) else 'form differs')
        classes[key] = classes.get(key, 0) + 1
        for name, c in (('atoms', ca), ('params', cp), ('corr', cc)):
            for k, v in c.items():
                if isinstance(v, (int, float)):
                    totals[name + '.' + k] = totals.get(name + '.' + k, 0) + v
        if details and (form_a or form_p or form_c):
            print(item['id'], item['path'], [d[:3] for d in (form_a + form_p + form_c)[:3]])
    print(classes)
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in sorted(totals.items())})


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'collect':
        collect(sys.argv[2])
    elif mode == 'run':
        limit = int(sys.argv[sys.argv.index('--limit') + 1]) if '--limit' in sys.argv else None
        every = int(sys.argv[sys.argv.index('--every') + 1]) if '--every' in sys.argv else 1
        run(sys.argv[2], sys.argv[3], limit, every)
    elif mode == 'compare':
        compare(sys.argv[2], sys.argv[3], '--details' in sys.argv)
