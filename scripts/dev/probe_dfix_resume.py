"""Additional final comparisons; retain earlier runs without overwriting them.

The long suite changes only L.S. 40 to L.S. 200 in the saved held-out inputs.
No new normalization or shift hypothesis is fitted to these structures.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
from contextlib import contextmanager
import json
import re
from pathlib import Path

import probe_dfix_final as final
import probe_dfix_weights as probe


def extra_inputs():
    for name, commands in (
        ('lower_exit', ['DFIX -1.48 .02 C1 C2', 'DFIX 1.7 .002 C1 C2']),
        ('lower_enter', ['DFIX -1.43 .02 C1 C2', 'DFIX 1.2 .002 C1 C2']),
        ('lower_inactive', ['DFIX -1.3 .02 C1 C2']),
        ('lower_active', ['DFIX -1.6 .02 C1 C2']),
        ('negative_dang', ['DANG -1.6 .02 C1 C2']),
        ('defs_dang', ['DEFS .03 .2 .005 .06', 'DANG 1.6 C1 C2']),
        ('negative_fv_dang', ['DANG -21.5 .02 C1 C2']),
        ('oblique', ['DFIX 1.6 .002 C1 C2', 'DANG 2.6 .07 C1 C3']),
    ):
        text = probe.micro()
        if name == 'oblique':
            text = text.replace('14 15 16 90 90 90', '14 15 16 83 97 106')
        if name == 'negative_fv_dang':
            text = text.replace('FVAR .8', 'FVAR .8 .7')
        hkl = probe.data(text, dmin=1.1)
        _, eq = probe.state(text, hkl)
        text = probe.base.scenarios.with_osf(text, eq['k']**.5)
        yield name, probe.shelxl.edited(text, ls_cycles=40, add=commands+['MORE 3']), hkl


def long_inputs():
    for name in ('2023082', '2333601'):
        directory = Path('out/dfix/heldout_final/shelxl')/name
        text = (directory/'t.ins').read_text(encoding='latin-1')
        yield name, probe.shelxl.edited(text, ls_cycles=200), (directory/'t.hkl').read_text(encoding='latin-1')


def special_inputs():
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    for name in ('C1', 'C2', 'C3', 'C4'):
        text = re.sub(r'^(%s 1 \S+) \S+ (\S+ \S+ \S+ \S+ =\n \S+) \S+ (\S+) \S+' % name,
                      r'\1 0 \2 0 \3 0', text, flags=re.M)
    hkl = probe.data(text, dmin=1.1, seed=151)
    model, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, eq['k']**.5)
    commands = []
    for kind, a, b, offset, sigma in (
            ('DFIX', 'C1', 'C2', .03, .02),
            ('DFIX', 'C3', 'C4', -.03, .02),
            ('DANG', 'C1', 'C3', .04, .04),
            ('DANG', 'C2', 'C4', -.04, .04)):
        distance = probe.bond(model, (a, b))[0]
        commands.append('%s %.6f %.3f %s %s' % (kind, distance+offset, sigma, a, b))
    yield 'mirror_four', probe.shelxl.edited(text, ls_cycles=40, add=commands+['MORE 3']), hkl


def compare_interrupted_shelxl():
    """Compare preserved outputs without claiming the launcher completed successfully."""
    from takanawa import job
    from takanawa.dev import compare
    from takanawa.shelx import insfile

    name, text, hkl = list(long_inputs())[1]
    sd = Path('out/dfix/resume_long/shelxl')/name
    td = Path('out/dfix/resume_long/takanawa')/name
    if (td/'comparison.json').exists():
        raise RuntimeError('Existing comparison requires inspection, not replacement')
    if ((sd/'t.ins').read_bytes() != text.encode('latin-1') or
            (sd/'t.hkl').read_bytes() != hkl.encode('latin-1')):
        raise RuntimeError('Preserved input does not match')
    lst_text = (sd/'t.lst').read_text(encoding='latin-1')
    res_text = (sd/'t.res').read_text(encoding='latin-1')
    if not re.search(r'finished at[^\n]+Total elapsed time:', lst_text) or not res_text.strip():
        raise RuntimeError('Preserved output has no finished listing and result')
    td.mkdir(parents=True, exist_ok=True)
    (td/'t.ins').write_text(text, encoding='latin-1')
    (td/'t.hkl').write_text(hkl, encoding='latin-1')
    result = compare.Comparison(name)
    listing = probe.shelxl.read_listing(lst_text)
    tk = job.refine_files(td/'t.ins', strict=True)
    compare._statistics(result, listing, tk)
    compare._parameters(result, listing, insfile.read(res_text),
                        insfile.read((td/'t.res').read_text(encoding='latin-1')), tk)
    (td/'comparison.md').write_text(compare.format_comparison(result, all_rows=True))
    payload = dict(name=name, note='SHELXL launcher stdout and exit status unavailable',
                   rows=[asdict(row) for row in result.rows],
                   failures=[asdict(row) for row in result.failures],
                   n_restraints=tk.refinement.n_restraints,
                   restrained_goof=tk.refinement.restrained_goof(tk.final),
                   last_shift=tk.cycles[-1].max_shift_over_su if tk.cycles else None)
    (td/'comparison.json').write_text(json.dumps(payload, indent=2)+'\n')
    print(name, 'failures', len(result.failures), 'shift', payload['last_shift'], flush=True)


def run_saved_or_new(output, name, text, hkl):
    """Never rerun an existing observation, including a failed SHELXL run."""
    sd, td = output/'shelxl'/name, output/'takanawa'/name
    saved = td/'comparison.json'
    if saved.exists():
        if ((td/'t.ins').read_bytes() != text.encode('latin-1') or
                (td/'t.hkl').read_bytes() != hkl.encode('latin-1') or
                not probe.survey.reusable(sd, text, hkl, ())):
            raise RuntimeError('Saved comparison does not match input: '+name)
        print(name, 'saved comparison', flush=True)
        return json.loads(saved.read_text())
    if (sd/'t.lst').exists() and not probe.survey.reusable(sd, text, hkl, ()):
        raise RuntimeError('Existing SHELXL observation needs inspection, not a rerun: '+str(sd))
    return final.run_case(output, name, text, hkl, reuse=True)


@contextmanager
def extended_shelxl_timeout(enabled):
    if not enabled:
        yield
        return
    original = probe.shelxl.run

    def run(*args, **kwargs):
        kwargs['timeout'] = 1800
        return original(*args, **kwargs)

    probe.shelxl.run = run
    try:
        yield
    finally:
        probe.shelxl.run = original


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('suite', choices=['extra', 'long', 'legacy', 'special', 'interrupted'])
    args = parser.parse_args()
    if args.suite == 'interrupted':
        compare_interrupted_shelxl()
        return
    output = Path('out/dfix')/('resume_'+args.suite)
    output.mkdir(parents=True, exist_ok=True)
    results = []
    if args.suite == 'legacy':
        import probe_dfix_baseline as baseline
        for name, text, hkl in baseline.inputs(True):
            text = probe.shelxl.edited(text, ls_cycles=10)
            directory = output/name
            if (directory/'t.lst').exists() and not probe.survey.reusable(directory, text, hkl, ()):
                raise RuntimeError('Existing observation needs inspection: '+str(directory))
            summary = probe.survey.run_one(output, name, text, hkl, reuse=True)
            listing = probe.shelxl.read_listing((directory/'t.lst').read_text(encoding='latin-1'))
            results.append(dict(name=name, summary=summary,
                                statistics={key: getattr(listing, key) for key in (
                                    'r1_gt', 'r1_all', 'wr2', 'goof', 'restrained_goof',
                                    'n_restraints', 'n_parameters', 'max_shift_over_su')}))
            (output/'results.json').write_text(json.dumps(results, indent=2)+'\n')
            print(name, results[-1]['statistics'], flush=True)
        return
    with extended_shelxl_timeout(args.suite == 'long'):
        inputs = {'extra': extra_inputs, 'long': long_inputs, 'special': special_inputs}
        for name, text, hkl in inputs[args.suite]():
            results.append(run_saved_or_new(output, name, text, hkl))
            (output/'results.json').write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    main()
