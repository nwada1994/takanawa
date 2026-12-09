"""Re-run takanawa on the saved L-0 listing-survey inputs and lay the .lst
sections of SHELXL and takanawa side by side (step L-6-0).

SHELXL is never re-run for the saved inputs: its saved .lst is read from
out/listing-survey/<case>/shelxl/.  Added inputs (EXTRA below) are run once in
SHELXL through takanawa.dev.shelxl.run (lock, -t1, 2g).
"""
from pathlib import Path
import io
import json
import re
import sys

from takanawa import job
from takanawa.dev import cifref, shelxl

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')
OLD = MAIN / 'out/listing-survey'
OUT = ROOT / 'out/l6survey'


def run_takanawa(dest):
    stream = io.StringIO()
    for suffix in ('lst', 'res', 'fcf', 'cif'):
        (dest / ('t.' + suffix)).unlink(missing_ok=True)
    try:
        status = job.run(str(dest / 't'), threads=1, stream=stream)
    except SystemExit as e:           # the CLI style refusal
        status = e.code
    except Exception as e:            # keep going; record
        status = 'exception: %r' % (e,)
    (dest / 'stdout.txt').write_text(stream.getvalue())
    return status


def saved_cases():
    return sorted(p.name for p in OLD.iterdir() if (p / 'shelxl' / 't.lst').exists())


def rerun_saved(only):
    for case in saved_cases():
        if only and case not in only:
            continue
        src = OLD / case / 'shelxl'
        dest = OUT / case / 'takanawa'
        dest.mkdir(parents=True, exist_ok=True)
        (dest / 't.ins').write_bytes((src / 't.ins').read_bytes())
        (dest / 't.hkl').write_bytes((src / 't.hkl').read_bytes())
        status = run_takanawa(dest)
        print(case, 'takanawa', status, flush=True)


def cod_input(source, cycles, add, drop=('ACTA', 'BOND', 'CONF', 'HTAB', 'MORE', 'LIST', 'FMAP', 'PLAN', 'MERG', 'EXTI')):
    path = ROOT / 'tests/data' / (('cod/' if source != '2333601' else '') + source + '.cif')
    dep = cifref.read_deposit(path)
    ins = shelxl.edited(dep.res_text, drop=drop, ls_cycles=cycles, add=add)
    return ins, dep.hkl_text


def extra_cases():
    """name -> (ins, hkl); each is run once in SHELXL (and in takanawa)."""
    cases = {}
    # a two-component twin (TWIN, BASF) from the synthetic generator of step 28
    import probe_twin_synth
    ins, hkl = probe_twin_synth.case(79, .3, cycles=2)
    cases['twin2'] = (ins, hkl)
    # SWAT on a real structure
    cases['swat'] = cod_input('1573263', 2, ['SWAT 0.2 3'])
    # OMIT h k l and s, SHEL on a real structure
    cases['omit_shel'] = cod_input('1573263', 2, ['OMIT 3 50', 'OMIT 1 0 0', 'OMIT -2 3 5', 'SHEL 8 0.8'])
    cases['ls4'] = cod_input('1573263', 4, [])
    cases['wght6'] = cod_input('1573263', 2, ['WGHT 0.05 0.2 0.1 0.15 0.2 0.4'])
    cases['fmap3'] = cod_input('1573263', 2, ['FMAP 3', 'PLAN 5'])
    cases['nc_conf_htab'] = cod_input('2244206', 2, ['BOND $H', 'CONF', 'HTAB'])
    cases['nc_ls0_tables'] = cod_input('2244206', 0, ['BOND $H', 'CONF', 'HTAB'])
    cases['nowght'] = cod_input('1573263', 2, [], drop=('ACTA', 'BOND', 'CONF', 'HTAB', 'MORE', 'LIST', 'FMAP', 'PLAN', 'MERG', 'EXTI', 'WGHT'))
    # EADP, EXYZ, PART from the synthetic generator of step 21
    import compare_eadp_exyz
    for name, key in (('disorder_eadp', 't_disorder_eadp'), ('exyz_site', 't_exyz_same_site')):
        ins, hkl = compare_eadp_exyz.CASES[key][1]()
        cases[name] = (shelxl.edited(ins, ls_cycles=2), hkl)
    ins, hkl = cases['disorder_eadp']
    cases['disorder_more3'] = (shelxl.edited(ins, add=['MORE 3']), hkl)
    return cases


def run_extra(only, run_shelxl=True):
    for name, (ins, hkl) in extra_cases().items():
        if only and name not in only:
            continue
        for program in ('shelxl', 'takanawa'):
            dest = OUT / name / program
            dest.mkdir(parents=True, exist_ok=True)
            (dest / 't.ins').write_text(ins, encoding='latin-1')
            (dest / 't.hkl').write_text(hkl, encoding='latin-1')
            if program == 'shelxl':
                if not run_shelxl:
                    continue
                for suffix in ('lst', 'res', 'fcf'):
                    (dest / ('t.' + suffix)).unlink(missing_ok=True)
                p = shelxl.run(dest, 't', flags=('-t1',), mem='2g', timeout=300)
                (dest / 'stdout.txt').write_text(p.stdout + p.stderr)
                print(name, 'shelxl', p.returncode, flush=True)
            else:
                status = run_takanawa(dest)
                print(name, 'takanawa', status, flush=True)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'saved'
    only = sys.argv[2:]
    OUT.mkdir(parents=True, exist_ok=True)
    if mode == 'saved':
        rerun_saved(only)
    elif mode == 'extra':
        run_extra(only)
    elif mode == 'extra-takanawa':
        run_extra(only, run_shelxl=False)
