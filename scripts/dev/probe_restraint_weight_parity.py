"""Do the six restraints with ordinary sigmas give byte-identical output before and after the sigma_eff rule (step 18-1f)?

The SUMP-free inputs of probe_sump_parity plus COD 2023204 with the six restraints.  A differing input is reported with
its first differing file, not stopped on, so that the rows with |delta| > 100 sigma can be looked up.

Run from the worktree root:
    mkdir -p out/rwrule/main-source && git archive main src | tar -x -C out/rwrule/main-source
    PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_restraint_weight_parity.py
The .res, the .fcf and the restraint tables of the .lst must be byte-identical.
"""
import re
from pathlib import Path
from restraint_table_parity_runner import run
import probe_dfix_weights as p
from takanawa.dev import cifref

root = Path.cwd()
baseline = root / 'out/rwrule/main-source/src'
out = root / 'out/rwrule/parity'
base = p.micro()
hkl = p.data(base, dmin=1.1)
cases = {'none': [], 'dfix': ['MORE 3', 'DFIX 1.6 .02 C1 C2'],
         'dang': ['MORE 3', 'DANG 2.6 .07 C1 C3'],
         'sadi': ['MORE 3', 'SADI .02 C1 C2 C3 C4'],
         'chiv': ['MORE 3', 'CHIV .05 .1 C3'],
         'flat': ['MORE 3', 'FLAT .1 C1 C2 C3 C4'],
         'delu': ['MORE 3', 'DELU C1 C2 C3'],
         'free_variables': ['MORE 3', 'DFIX 1.6 .02 C1 C2'],
         # the target-only free variable that _undetermined_scalars looks at: fv2 is used by no atom
         'free_target_dfix': ['MORE 3', 'DFIX 21.5 .02 C1 C2'],
         'free_target_chiv': ['MORE 3', 'CHIV 21.5 .1 C3']}
inputs = []
for case, commands in cases.items():
    text = p.shelxl.edited(base, ls_cycles=5, add=commands)
    if case == 'free_variables':
        # free variables used by occupancies but no SUMP
        text = text.replace('FVAR .8', 'FVAR .8 .6 .3')
        text = text.replace('11 0.025000', '21 0.025000', 1)
        text = text.replace('11 0.028000', '31 0.028000', 1)
    if case.startswith('free_target'):
        text = text.replace('FVAR .8', 'FVAR .8 .7')
    inputs.append((case, text, hkl))
import probe_restraint_weight_rule as rule
cod_text, cod_hkl = rule.cod_template('2023204')
cod_labels, cod_p, cod_heavy, _ = rule.cod_geometry(cod_text)
cod_bond = [(i, j) for a, i in enumerate(cod_heavy) for j in cod_heavy[a+1:]
            if ((cod_p[i]-cod_p[j])**2).sum() ** .5 < 1.65]
cod_centre = next(i for i in cod_heavy if sum(((cod_p[i]-cod_p[j])**2).sum() ** .5 < 1.75 for j in cod_heavy if j != i) == 3)
lab = lambda *ix: ' '.join(cod_labels[i] for i in ix)
inputs.append(('cod2023204_six', p.shelxl.edited(cod_text, ls_cycles=5, add=[
    'MORE 3', 'DFIX 1.4 .02 %s' % lab(*cod_bond[0]), 'DANG 2.4 .04 %s' % lab(cod_bond[0][0], cod_bond[1][1]),
    'SADI .02 %s %s' % (lab(*cod_bond[0]), lab(*cod_bond[1])), 'CHIV 0 .1 %s' % lab(cod_centre),
    'FLAT .1 %s' % lab(*cod_bond[0], *cod_bond[1]), 'DELU .01 .01 %s' % lab(*cod_bond[0])]), cod_hkl))
for number in ('2333601', '2506278'):
    deposit = cifref.read_deposit(root/'tests/data'/(number+'.cif'))
    inputs.append((number, p.shelxl.edited(deposit.res_text, ls_cycles=1,
                    drop={'ACTA', 'SAME', 'FLAT', 'DELU'}), deposit.hkl_text))
pattern = re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)?'
                     r' Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n', re.S)
for name, text, hkl_text in inputs:
    for version, src in [('main', baseline), ('sump', root/'src')]:
        directory = out/name/version
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(text, encoding='latin-1')
        (directory/'t.hkl').write_text(hkl_text, encoding='latin-1')
        for ext in ('res', 'fcf', 'lst'):
            (directory/('t.'+ext)).unlink(missing_ok=True)
        run(src, directory)
    a, b = out/name/'main', out/name/'sump'
    differing = [ext for ext in ('res', 'fcf') if (a/('t.'+ext)).read_bytes() != (b/('t.'+ext)).read_bytes()]
    for ext in ('res', 'fcf'):
        assert (a/('t.'+ext)).stat().st_size > 0
    if differing:
        print(name, 'DIFFERS', differing, flush=True)
        continue
    la, lb = ((d/'t.lst').read_text(encoding='latin-1') for d in (a, b))
    blocks_a, blocks_b = pattern.findall(la), pattern.findall(lb)
    if blocks_a != blocks_b:
        print(name, 'TABLE DIFFERS', flush=True)
        continue
    if name in ('dfix', 'dang', 'sadi', 'chiv', 'flat', 'free_target_dfix', 'free_target_chiv'):
        assert blocks_a, (name, 'missing tables')
    if name in ('2333601', '2506278', 'delu'):
        assert not blocks_a and 'restraint tables omitted' in la and 'restraint tables omitted' in lb
    print(name, 'res/fcf identical, tables identical', len(blocks_a), flush=True)
