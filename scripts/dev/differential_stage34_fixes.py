"""The inputs of the three fixes that followed the differential tests of stages 3 and 4 (step 29,
docs/findings/differential-stage34-fixes.md): a general-twin R1 that was nan, a DFIX of a negative PART
atom near a mirror or an inversion centre, and the EXYZ partner in the connectivity table.

Run from the repository root with PYTHONPATH=src:scripts/dev and the main checkout's Python.  The cases
are built from the generator of scripts/dev/differential_stage34.py (the cases below are not in its PLAN of
96 seeds) and are named in CASES; every case is registered in the findings before its first SHELXL run.

    differential_stage34_fixes.py --list
    differential_stage34_fixes.py --check [names]       what takanawa does with the input (no SHELXL)
    differential_stage34_fixes.py --run names           SHELXL and takanawa, compared (counted)
    differential_stage34_fixes.py --rerun               the earlier inputs of seeds 8, 49 (DFIX), 74
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))

import differential_stage34 as d34                       # noqa: E402
import probe_dfix_final as final                         # noqa: E402
import probe_restraints_survey as survey                 # noqa: E402
from takanawa import job                                 # noqa: E402
from takanawa.dev import shelxl                          # noqa: E402
from takanawa.shelx import policy                        # noqa: E402

OUT = ROOT / 'out/fix29k'
RUN_LOG = OUT / 'shelxl_runs.txt'
# the outputs of the 96 registered inputs (read only: the main checkout's out/)
SAVED = Path(str(Path.home()) + '/claude/takanawa/out/diff29')

# ---------------------------------------------------------------------------------------------
# chains (A, orthogonal frame) of the negative-PART atom near a symmetry element; the near atom is the
# second one.  CHAIN_NEARM of the generator has the mirror plane y = 0; this one has z = 0, and the
# inversion chain the near atom 0.072 A from the origin.

CHAIN_NEARM_Z = d34.CHAIN_NEARM[:, [0, 2, 1]]
CHAIN_NEAR_INV = d34.CHAIN_NEAR - np.array((0, 2.85, 0))


def f_np2(ctx, element='mirror', name='C2', element_symbol=None, iso_partners=False, rotate=True):
    """The negative-PART atom of F7 near a mirror ('mirror', plane y = 0, or 'mirror_z') or an inversion
    centre ('inversion'): the near atom is C2 (isotropic, PART -1), C3 starts PART 0 again.  The start
    keeps the near atom where it is along the directions that fix its distance from the element."""
    chains = dict(mirror=d34.CHAIN_NEARM, mirror_z=CHAIN_NEARM_Z, inversion=CHAIN_NEAR_INV)
    d34.special_molecule(ctx, 'near_' + element, chain=chains[element], special=(), rotate=rotate)
    a = ctx.atom(name)
    a['u'] = ['0.040']
    a['pre'] += ['PART -1']
    a['free_site'] = dict(mirror=[True, False, True], mirror_z=[True, True, False],
                          inversion=[False, False, False])[element]
    ctx.atom('C3')['pre'] += ['PART 0']
    a['keep_site'] = True
    if iso_partners:
        for other in ctx.atoms:
            if other is not a:
                other['u'] = ['0.035']
    if element_symbol:                  # the near atom is an oxygen: O2
        a['name'] = element_symbol
        a['sfac'] = 2
    ctx.natoms = 6


def f_gtwin_u(ctx, form='A4', exti=None):
    """A general twin (the form of d34.f_gtwin) refined against data that have no twin component, so
    that the BASF go to values near 0 and some of them below it."""
    spec = d34.GTWIN[form]
    ctx.disp = dict(d34.ANOMALOUS)
    ctx.refine_lines.append(spec['line'])
    start = [round(v * 0.8, 3) for v in spec['basf']]
    ctx.refine_lines.append('BASF ' + ' '.join('%g' % v for v in start))
    ctx.data = dict(kind='gtwin', form=form, basf=[0.0] * len(spec['basf']), dmin=1.1)
    ctx.short = 1
    ctx.twin_kind = 'general %s (no twin in the data)' % form
    ctx.start_jitter = 0.03
    if exti is not None:
        ctx.refine_lines.append('EXTI %g' % (exti * 2 / 3))
        ctx.data['exti'] = exti


d34.FEATURES.update(np2=f_np2, gtwin_u=f_gtwin_u)
d34.BUILDERS = d34.BUILDERS + ('np2',)

# ---------------------------------------------------------------------------------------------
# the cases.  `seed` seeds the generator (the molecule's orientation, the start, the noise of the data),
# `spec` is a plan entry of the generator; `cycles` the L.S. values run.  kind: A, B or C.

S = d34.S
CASES = {
    # --- A: the R1 of a general twin whose BASF go below 0 (no SHELXL run for the design: the saved
    #        output of seed 74 decides; the two cases below are the check after the fix) ---
    'a1': dict(kind='A', seed=201, cycles=(100,), spec=S('P-1h', [('gtwin_u', dict(form='B3', exti=.03))],
                                                           natoms=6)),
    'a2': dict(kind='A', seed=202, cycles=(100,), spec=S('P212121t', [('gtwin_u', dict(form='A4'))],
                                                           natoms=6)),
    # --- B: the DFIX on C2 and C3 of the negative-PART atom C2 near a mirror or an inversion centre ---
    'b1': dict(kind='B', seed=49, cycles=(0, 100), spec=S('Pm', [('np', dict(element='near_mirror'))],
                                                            ['DFIX 1.5 .02 C2 C3'], natoms=6)),
    'b2': dict(kind='B', seed=203, cycles=(100,), spec=S('P2/m', [('np2', dict(element='mirror'))],
                                                           ['DFIX 1.46 .02 C2 C3'], natoms=6)),
    'b3': dict(kind='B', seed=204, cycles=(0, 100), spec=S('P-1', [('np2', dict(element='inversion'))],
                                                             ['DFIX 1.46 .02 C2 C3'], natoms=6)),
    'bu1': dict(kind='B', seed=205, cycles=(100,), spec=S('P4/m', [('np2', dict(element='mirror_z',
                element_symbol='O2', iso_partners=True, rotate=False))], ['DFIX 1.43 .02 O2 C3'],
                natoms=6)),
    'bu2': dict(kind='B', seed=206, cycles=(100,), spec=S('P21/c', [('np2', dict(element='inversion'))],
                                                            ['DFIX 1.45 .02 C2 C3'], natoms=6)),
    # --- C: the EXYZ partner in the connectivity table ---
    'cu1': dict(kind='C', seed=207, cycles=(100,), spec=S('P222', [('exyz', dict(occ='fix'))],
                                                            ['ISOR .02 .04 O6', 'RIGU .004 .008 C3 C5'])),
    'cu2': dict(kind='C', seed=208, cycles=(100,), spec=S('P41212', [('exyz', dict(occ='fv'))],
                                                            ['SIMU .01 .02 2 C3 C4 C5 O6'])),
}
# the cases that are the "outside the tuning" inputs of the registration (one SHELXL comparison, after
# the fixes; neither the fix nor the case is changed after seeing the result)
OUTSIDE = ('a1', 'a2', 'bu1', 'bu2', 'cu1', 'cu2')


@contextmanager
def planned(seed, spec):
    """d34.PLAN[seed] = spec for the length of the block (the generator reads the plan by seed)."""
    saved = d34.PLAN.get(seed)
    d34.PLAN[seed] = spec
    try:
        yield
    finally:
        if saved is None:
            del d34.PLAN[seed]
        else:
            d34.PLAN[seed] = saved


def inputs_dir(name):
    return OUT / 'inputs' / name


def write_inputs(name):
    """start-<cycles>.ins, t.hkl and true.ins of a case in out/fix29k/inputs/<name>.  The case that
    is seed 49 with a DFIX takes the reflections of the registered seed 49."""
    case = CASES[name]
    directory = inputs_dir(name)
    directory.mkdir(parents=True, exist_ok=True)
    if case['seed'] in d34.PLAN and case['seed'] < 96:
        saved = SAVED / 'inputs' / ('%03d' % case['seed'])
        for filename in ('t.hkl', 'true.ins'):
            if not (directory / filename).exists():
                shutil.copy(saved / filename, directory / filename)
    with planned(case['seed'], case['spec']):
        ctx = d34.build_ctx(case['seed'])
        true = ctx.true_text()
        hkl_path, true_path = directory / 't.hkl', directory / 'true.ins'
        if hkl_path.exists() and true_path.exists() and true_path.read_text(encoding='latin-1') == true:
            hkl = hkl_path.read_text(encoding='latin-1')
        else:
            hkl = d34.make_hkl(ctx)
            hkl_path.write_text(hkl, encoding='latin-1')
            true_path.write_text(true, encoding='latin-1')
        for cycles in set(case['cycles']) | {100}:
            (directory / ('start-%d.ins' % cycles)).write_text(ctx.start_text(cycles), encoding='latin-1')
    return ctx, hkl


def count_shelxl_runs():
    original = shelxl.run
    if getattr(original, 'counted', False):
        return

    def counted(directory, name, *args, **kwargs):
        if 'PYTEST_CURRENT_TEST' not in os.environ:          # the runs of the tests are not counted
            RUN_LOG.parent.mkdir(parents=True, exist_ok=True)
            with open(RUN_LOG, 'a') as f:
                f.write('%s\n' % (Path(directory).parent.name + '/' + Path(directory).name))
        return original(directory, name, *args, **kwargs)
    counted.counted = True
    shelxl.run = counted


def run(name, cycles, output=OUT / 'runs', reuse=False):
    """SHELXL and takanawa on a case, compared as in the differential tests (spec section 2)."""
    ctx, hkl = write_inputs(name)
    text = (inputs_dir(name) / ('start-%d.ins' % cycles)).read_text(encoding='latin-1')
    count_shelxl_runs()
    label = '%s-%d' % (name, cycles)
    result = final.run_case(output, label, text, hkl, reuse=reuse, statistics_only=cycles <= 1)
    return result


def refine_takanawa(name, cycles):
    ctx, hkl = write_inputs(name)
    text = (inputs_dir(name) / ('start-%d.ins' % cycles)).read_text(encoding='latin-1')
    directory = OUT / 'check' / ('%s-%d' % (name, cycles))
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 't.ins').write_text(text, encoding='latin-1')
    (directory / 't.hkl').write_text(hkl, encoding='latin-1')
    try:
        return job.refine_files(directory / 't.ins', strict=True)
    except policy.Refused as exc:
        return 'refused: %s' % str(exc)[:300]


def negative_fc_squares(tk):
    """How many reflections have a negative Fc^2 (on the scale of the data) after the last cycle."""
    ls = tk.refinement.ls
    fc = np.asarray(ls.fc_sq.data().as_numpy_array(), dtype=float) * ls.scale_factor()
    return int((fc < 0).sum()), len(fc)


def check(name, cycles):
    out = dict(name=name, cycles=cycles, system=d34.System(CASES[name]['spec']['sys']).label())
    ctx, _ = write_inputs(name)
    out['geometry'] = d34.geometry(ctx)
    tk = refine_takanawa(name, cycles)
    if isinstance(tk, str):
        out['takanawa'] = tk
        return out
    out['takanawa'] = 'refined, %d cycles%s' % (
        len(tk.cycles), ', last shift/su %.3g' % tk.cycles[-1].max_shift_over_su if tk.cycles else '')
    out['restraints'] = tk.refinement.n_restraints
    out['R1'] = (tk.final.r1_gt, tk.final.r1_all)
    if CASES[name]['kind'] == 'A':
        out['negative_fc2'] = negative_fc_squares(tk)
        res = (OUT / 'check' / ('%s-%d' % (name, cycles)) / 't.res').read_text(encoding='latin-1')
        out['BASF'] = next((line.split()[1:] for line in res.splitlines() if line.startswith('BASF')), None)
    return out


# ---------------------------------------------------------------------------------------------
# C: the connectivity table of a pair of atoms on one site.  The three forms are made from the input of
# seed 8 (P21/c; EXYZ C5 O6 and EADP C5 O6, ISOR .02 .04 C5; C5 and O6 on one site, 21 and -21).

C_FORMS = ('i', 'ii', 'iii')


def c_form_text(form):
    """(i) seed 8 as it is (L.S. 100); (ii) without EXYZ and EADP, L.S. 0; (iii) as (ii) with PART 1
    (C5) and PART 2 (O6), PART 0 again from C7."""
    saved = SAVED / 'inputs/008'
    text = (saved / 'start-100.ins').read_text(encoding='latin-1')
    hkl = (saved / 't.hkl').read_text(encoding='latin-1')
    if form == 'i':
        return text, hkl
    text = text.replace('L.S. 100', 'L.S. 0')
    for line in ('EXYZ C5 O6\n', 'EADP C5 O6\n'):
        assert line in text
        text = text.replace(line, '')
    if form == 'iii':
        for old, new in (('C5 1 ', 'PART 1\nC5 1 '), ('O6 2 ', 'PART 2\nO6 2 '), ('C7 1 ', 'PART 0\nC7 1 ')):
            assert old in text
            text = text.replace(old, new, 1)
    return text, hkl


def lst_connectivity(lst):
    """The lines of the connectivity table of a .lst (`C5 - C3`), as a list."""
    lines = lst.splitlines()
    start = next(i for i, line in enumerate(lines) if 'Covalent radii and connectivity table' in line)
    table = []
    for line in lines[start + 1:]:
        if re.match(r'^\s*\S+ - ', line):
            table.append(' '.join(line.split()))
        elif table and not line.strip():
            break
    return table


SUMMARY_COLUMNS = ('ANTIBUMP', 'DFIX', 'DANG', 'SAME/SADI', 'CHIV/Z', 'CHIV/NZ', 'FLAT', 'DELU', 'RIGU',
                   'SIMU', 'ISOR', 'SUMP')


def lst_rms_sigma(lst, column='ISOR'):
    """The rms sigma of one column of the first summary of restraints of a .lst (None if there is none)."""
    lines = lst.splitlines()
    for i, line in enumerate(lines):
        if 'Summary of restraints applied' in line:
            for row in lines[i:i + 10]:
                if row.strip().startswith('rms sigma'):
                    return float(row.split()[2:][SUMMARY_COLUMNS.index(column)])
    return None


def lst_isor_sigma(lst):
    return lst_rms_sigma(lst, 'ISOR')


def takanawa_lst(directory):
    """Run takanawa (the command line) on <directory>/t.ins and return its .lst (or the error)."""
    env = dict(os.environ, PYTHONPATH=str(ROOT / 'src'))
    done = subprocess.run([sys.executable, '-m', 'takanawa', 't'], cwd=directory, env=env,
                          stdin=subprocess.DEVNULL, capture_output=True, text=True)
    path = Path(directory) / 't.lst'
    if done.returncode or not path.exists():
        return 'ERROR: ' + (done.stderr.strip().splitlines() or ['?'])[-1]
    return path.read_text(encoding='latin-1')


def c_form(form):
    """SHELXL (counted) and takanawa on one form: the connectivity table and the ISOR sigma of both."""
    text, hkl = c_form_text(form)
    name = 'c_%s' % form
    out = dict(form=form)
    if form == 'i':
        shelxl_dir = SAVED / 'runs/shelxl/008-100'
        out['shelxl_run'] = 'saved seed 8 (L.S. 100)'
    else:
        count_shelxl_runs()
        survey.run_one(OUT / 'cform' / 'shelxl', name, text, hkl)
        shelxl_dir = OUT / 'cform' / 'shelxl' / name
    lst = (shelxl_dir / 't.lst').read_text(encoding='latin-1')
    out['shelxl'] = lst_connectivity(lst)
    out['shelxl_isor_sigma'] = lst_isor_sigma(lst)
    tk_dir = OUT / 'cform' / 'takanawa' / name
    tk_dir.mkdir(parents=True, exist_ok=True)
    (tk_dir / 't.ins').write_text(text, encoding='latin-1')
    (tk_dir / 't.hkl').write_text(hkl, encoding='latin-1')
    tk = takanawa_lst(tk_dir)
    if tk.startswith('ERROR'):
        out['takanawa'] = tk
    else:
        out['takanawa'] = lst_connectivity(tk)
        out['takanawa_isor_sigma'] = lst_isor_sigma(tk)
        out['same_table'] = out['takanawa'] == out['shelxl']
    return out


# the earlier inputs that are run again: (name, the saved shelxl directory or None, the input .ins, the
# reflections).  seed 8 (L.S. 1 and 100) is compared with its saved shelxl output; the first version of
# seed 74 has no usable saved output (its .res was overwritten by takanawa's), so shelxl runs once.
RERUN = {
    's8-1': (SAVED / 'runs/shelxl/008-1', None),
    's8-100': (SAVED / 'runs/shelxl/008-100', None),
    's74-100': (None, (SAVED / 'runs-defect/074-100/t.ins', SAVED / 'runs-defect/074-t.hkl')),
}


def rerun(label, output=OUT / 'rerun'):
    saved, source = RERUN[label]
    if saved is not None:
        directory = output / 'shelxl' / label
        if not directory.exists():
            shutil.copytree(saved, directory)
        text = (directory / 't.ins').read_text(encoding='latin-1')
        hkl = (directory / 't.hkl').read_text(encoding='latin-1')
    else:
        text, hkl = (path.read_text(encoding='latin-1') for path in source)
    count_shelxl_runs()
    # an existing SHELXL output of the same input is reused (probe_restraints_survey.reusable)
    return final.run_case(output, label, text, hkl, reuse=True, statistics_only=label.endswith('-1'))


def control(name, label, drop, cycles=100):
    """The input of a case with whole lines dropped (a control of a difference), SHELXL and takanawa."""
    ctx, hkl = write_inputs(name)
    text = (inputs_dir(name) / ('start-%d.ins' % cycles)).read_text(encoding='latin-1')
    for line in drop:
        assert line + '\n' in text, line
        text = text.replace(line + '\n', '', 1)
    count_shelxl_runs()
    return final.run_case(OUT / 'controls', 'ctl-%s-%s-%d' % (name, label, cycles), text, hkl)


def classify(name, cycles):
    """The class of a finished comparison in out/fix29k/runs (see classify_result)."""
    return classify_result(name, json.loads((OUT / 'runs' / ('%s-%d.json' % (name, cycles))).read_text()))


def classify_result(name, result):
    """'pass' (no failing row), 'I-9' (only the polar origin: the coordinates along the polar axes of
    the group, their su, riding H, one common shift) or 'differs'."""
    failures = result['failures']
    if not failures:
        return 'pass'
    case = CASES[name]
    with planned(case['seed'], case['spec']):
        return 'I-9' if d34.origin_only(case['seed'], failures) else 'differs'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--list', action='store_true')
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--run', action='store_true')
    parser.add_argument('--reuse', action='store_true')
    parser.add_argument('--classify', action='store_true')
    parser.add_argument('--rerun', nargs='*', metavar='LABEL', help='the earlier inputs of RERUN')
    parser.add_argument('--control', nargs=2, metavar=('NAME', 'LABEL'), help='a control (with --drop)')
    parser.add_argument('--drop', nargs='*', default=[], help='whole lines to drop in a control')
    parser.add_argument('--cform', nargs='*', metavar='FORM', help='the forms (i, ii, iii) of the connectivity table')
    parser.add_argument('names', nargs='*')
    parser.add_argument('--cycles', type=int, nargs='*')
    args = parser.parse_args()
    names = args.names or list(CASES)
    if args.list:
        for name, case in CASES.items():
            print(name, case['kind'], 'seed', case['seed'], case['spec']['sys'], case['spec']['feats'],
                  case['spec']['restr'], case['cycles'], 'outside' if name in OUTSIDE else 'tuning')
        return
    OUT.mkdir(parents=True, exist_ok=True)
    if args.control:
        result = control(args.control[0], args.control[1], args.drop)
        (OUT / 'controls').mkdir(parents=True, exist_ok=True)
        (OUT / 'controls' / ('ctl-%s-%s.json' % tuple(args.control))).write_text(
            json.dumps(result, indent=2, default=str) + '\n')
        return
    if args.cform is not None:
        for form in args.cform or C_FORMS:
            result = c_form(form)
            (OUT / 'cform').mkdir(parents=True, exist_ok=True)
            (OUT / 'cform' / ('%s.json' % form)).write_text(json.dumps(result, indent=2, default=str) + '\n')
            print(json.dumps(result, default=str), flush=True)
        return
    if args.rerun is not None:
        for label in args.rerun or list(RERUN):
            result = rerun(label)
            (OUT / 'rerun').mkdir(parents=True, exist_ok=True)
            (OUT / 'rerun' / ('%s.json' % label)).write_text(json.dumps(result, indent=2, default=str) + '\n')
        return
    for name in names:
        for cycles in (args.cycles or CASES[name]['cycles']):
            if args.check:
                try:
                    print(json.dumps(check(name, cycles), default=str), flush=True)
                except Exception as exc:                                    # noqa: BLE001
                    print(json.dumps(dict(name=name, cycles=cycles, error='%s: %s' % (type(exc).__name__, exc))),
                          flush=True)
            elif args.classify:
                print(name, cycles, classify(name, cycles))
            elif args.run:
                result = run(name, cycles, reuse=args.reuse)
                (OUT / 'runs').mkdir(parents=True, exist_ok=True)
                (OUT / 'runs' / ('%s-%d.json' % (name, cycles))).write_text(
                    json.dumps(result, indent=2, default=str) + '\n')


if __name__ == '__main__':
    main()
