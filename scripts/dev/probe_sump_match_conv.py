"""After the sigma_eff rule: converged comparisons of SUMP rows against shelxl (spec section 2).

Groups
  (a data-against-restraint form with |delta| > 100 sigma' left at convergence did not converge in
   either program on this micro: SUMP 2 .005/.02 and 1.6 .01 against data that want fv2 + fv3 = .6 or
   .8, last shift/su 3.7 to 8.3 on both sides, FVARs within 2% of each other; so 'two_targets' is used)
  micro  the tuning micro (out/sump/observe/base, out/sump/extra/outside_only): rows whose deviation
         is 1 or more (outside_only, negative_only), a small sigma with a deviation, a restraint that
         the data pull against (|delta| stays above 100 sigma), the C02 and C03 forms;
  split  the synthetic two-position splits of probe_sump_split.py (structures that the tuning did not
         use): SUMP 1 .0001 and SUMP 1 .001 from a start with a deviation of .1;
  forms  h1 and h3 of probe_sump_forms.py run to convergence (L.S. 60: h1 on the unsplit data does not
         converge in either program in 60 or in 200 cycles, see the findings) (a free variable written with 10 added).
A case passes when both programs converged, the comparison has rows, nothing failed, and the
restraint counts agree.  A forms case may instead end in the D-72 error of takanawa (recorded as such,
not a pass).  The script exits non-zero if a case in micro or split does not pass.

PYTHONPATH=src:scripts/dev SHELXL_MEM=2g <main env>/bin/python scripts/dev/probe_sump_match_conv.py \
    [--group micro split forms] [--structures 1566848 2244206 2022851]
Output: out/sump/match/conv/<group>/..., one json line per case in out/sump/match/conv/summary.jsonl
"""
import argparse
import json
from pathlib import Path
import re
import sys

import probe_sump_checks  # noqa: F401  (audited comparison of the parameters)
from takanawa.dev import compare
with compare.using_parameters(probe_sump_checks.checked_parameters):
    import probe_dfix_final as final
    import probe_dfix_weights as p
    import probe_sump_observe as base
    from takanawa.refine import NegativeOccupancyError
    from takanawa.shelx import insfile

    OUT = Path('out/sump/match/conv')
    CYCLES = 60

    # (name, FVAR line at the start, SUMP lines, FVAR line of the model that makes the data or None)
    # None: the tuning data (the unsplit micro, so the data want fv2 + fv3 = 2; fv4 is named by SUMP only).
    # Otherwise the data come from the micro with 21/31 occupancies written as the last field.
    MICRO = [
        ('outside_only', '.8 .6 .3 .2', ['SUMP 2 .01 1 4'], None),
        ('negative_only', '.8 .6 .3 .2', ['SUMP -1 .01 1 4'], None),
        ('small_sigma_dev', '.8 .6 .3', ['SUMP 1 .0001 1 2 1 3'], '.8 .5 .5'),
        ('conflict', '.8 .6 .3', ['SUMP 2 .001 1 2 1 3'], '.8 .65 .65'),
        ('conflict_t11', '.8 .6 .3', ['SUMP 1.5 .001 1 2 1 3'], '.8 .6 .5'),
        ('two_targets', '.8 .6 .3 .2', ['SUMP 1 .001 1 4', 'SUMP 2 .001 1 4'], None),
        ('two_targets_sigmas', '.8 .6 .3 .2', ['SUMP 1 .01 1 4', 'SUMP 2 .001 1 4'], None),
        ('c02', '.8 .6 .3 .9', ['SUMP .2 .005 1 4'], None),
        ('c03', '.8 .6 .3 .9', ['SUMP .4 .01 2 4'], None),
    ]
    # (name, FVAR line at the start, SUMP lines, FVAR line of the model that makes the data or None = the
    # unsplit micro of probe_sump_forms.py, whose data want fv2 + fv3 = 2)
    FORMS = [
        ('h1_fixed_atom', '.8 10.6 .3', ['SUMP 1 .01 1 2 1 3'], None),   # INFORMATIONAL, see UNCONVERGED
        ('h1_fixed_atom_data_sum_1', '.8 10.6 .3', ['SUMP 1 .01 1 2 1 3'], '.8 .6 .4'),
        ('h3_fixed_only', '.8 .6 .3 10.2', ['SUMP .7 .01 1 2 1 4'], None),
    ]
    # Cases that neither program converges (the data want fv2 + fv3 = 2 against the row's 1; the last shift/su
    # stays at 11.8 in 60 and in 200 cycles).  They are recorded and not counted as passed, and they do not
    # fail the run provided that both programs are unconverged and the FVARs agree within 2%.
    UNCONVERGED = ('h1_fixed_atom',)
    STRUCTURES = ['1566848', '2244206', '2022851', '2023294', '1572657', '2022833']
    SPLIT_SIGMAS = ('.0001', '.001')
    SPLIT_START = ('.5', '.4')     # fv2 and fv3 of the first position: the deviation of 1 - .9 = .1


    def final_fvars(directory):
        text = (directory / 't.res').read_text(encoding='latin-1') if (directory / 't.res').exists() else ''
        m = re.search(r'^FVAR\s+(.*?)(?=^\S+\s+\d+\s|\Z)', text, re.M | re.S)
        return [float(t) for t in m.group(1).replace('=', ' ').split()] if m else None


    def sump_state(sump_line, fvars):
        """(delta, sigma_eff) of a SUMP line for the FVAR values `fvars` (the first is the scale)."""
        tok = sump_line.split()[1:]
        c, sigma = float(tok[0]), max(float(tok[1]), .0001)
        value = sum(float(tok[i]) * fvars[int(tok[i + 1]) - 1] for i in range(2, len(tok), 2))
        delta = c - value
        return delta, max(sigma, abs(delta) / 100)


    def attempt(group, name, text, hkl, sump_lines, allow_d72=False):
        directory = OUT / group
        try:
            result = final.run_case(directory, name, text, hkl)
        except Exception as exc:
            reason = '%s: %s' % (type(exc).__name__, str(exc)[:300])
            d72 = isinstance(exc, NegativeOccupancyError)
            return dict(group=group, name=name, status='error', reason=reason,
                        passed=False, d72=d72, accepted=allow_d72 and d72)
        td = directory / 'takanawa' / name
        sd = directory / 'shelxl' / name
        row = dict(group=group, name=name, status='compared', converged=result['converged'],
                   failures=len(result['failures']), failed_items=[f['item'] for f in result['failures']][:12],
                   n_rows=len(result['rows']), n_restraints=result['n_restraints'],
                   shelxl_n_restraints=result['shelxl']['n_restraints'],
                   restrained_goof=result['restrained_goof'], shelxl_restrained_goof=result['shelxl']['restrained_goof'],
                   last_shift=result['last_shift'], shelxl_last_shift=result['shelxl_last_shift'])
        for who, d in (('takanawa', td), ('shelxl', sd)):
            fvars = final_fvars(d)
            row[who + '_fvar'] = fvars
            if fvars:
                row[who + '_sump'] = [dict(zip(('delta', 'sigma_eff'), sump_state(line, fvars))) for line in sump_lines]
        row['passed'] = bool(row['converged'] and row['failures'] == 0 and row['n_rows'] > 0
                             and row['n_restraints'] == row['shelxl_n_restraints'] == len(sump_lines))
        return row


    def micro_case(name, fvar, lines, truth):
        if truth is None:
            text = base.BASE.replace('FVAR .8 .6 .3 .2', 'FVAR ' + fvar)
            assert 'FVAR ' + fvar in text, text
            hkl = base.survey.probe.hkl_text(base.survey.micro(), d_min=1.0, seed=14)
        else:
            def micro_text(f):
                t = p.micro().replace('FVAR .8', 'FVAR ' + f)
                return t.replace('11 0.025000', '21 0.025000', 1).replace('11 0.028000', '31 0.028000', 1)
            hkl = p.data(micro_text(truth), dmin=1.1, seed=144)
            text = micro_text(fvar)
        return p.shelxl.edited(text, ls_cycles=CYCLES, add=['MORE 3', *lines]), hkl


    def forms_case(name, fvar, lines, truth):
        import probe_sump_forms as forms
        hkl = p.data(forms.base(truth) if truth else p.micro(), dmin=1.1, seed=143)
        return p.shelxl.edited(forms.base(fvar), ls_cycles=CYCLES, add=['MORE 3', *lines]), hkl


    def split_cases(number):
        import probe_sump_split as split
        control, sump, hkl, record = split.build_inputs(number, 'synthetic')
        sump = re.sub(r'^(FVAR\s+\S+)\s+\S+\s+\S+', r'\1 %s %s' % SPLIT_START, sump, count=1, flags=re.M)
        for sigma in SPLIT_SIGMAS:
            line = 'SUMP 1 %s 1 2 1 3' % sigma
            yield 's' + sigma, p.shelxl.edited(sump, add=[line]), hkl, [line]


    def main():
        global OUT, CYCLES
        parser = argparse.ArgumentParser()
        parser.add_argument('--group', nargs='*', default=['micro', 'split', 'forms'])
        parser.add_argument('--cycles', type=int, default=CYCLES)
        parser.add_argument('--only', nargs='*')
        parser.add_argument('--out', type=Path, default=OUT)
        parser.add_argument('--structures', nargs='*', default=STRUCTURES)
        args = parser.parse_args()
        OUT, CYCLES = args.out, args.cycles
        OUT.mkdir(parents=True, exist_ok=True)
        rows = []

        def record(row):
            rows.append(row)
            print(json.dumps(row), flush=True)
            with (OUT / 'summary.jsonl').open('a') as f:
                f.write(json.dumps(row) + '\n')

        if 'micro' in args.group:
            for name, fvar, lines, truth in MICRO:
                if args.only and name not in args.only:
                    continue
                text, hkl = micro_case(name, fvar, lines, truth)
                record(attempt('micro', name, text, hkl, lines))
        if 'split' in args.group:
            for number in args.structures:
                try:
                    cases = list(split_cases(number))
                except Exception as exc:
                    record(dict(group='split', name=number, status='no input', reason=str(exc), passed=False))
                    continue
                for tag, text, hkl, lines in cases:
                    record(attempt('split', number + '_' + tag, text, hkl, lines))
        if 'forms' in args.group:
            for name, fvar, lines, truth in FORMS:
                if args.only and name not in args.only:
                    continue
                text, hkl = forms_case(name, fvar, lines, truth)
                record(attempt('forms', name, text, hkl, lines, allow_d72=True))
        def both_stuck_alike(r):
            if r['name'] not in UNCONVERGED or r.get('status') != 'compared' or r['converged']:
                return False
            t, sh = r['takanawa_fvar'], r['shelxl_fvar']
            return bool(t and sh and len(t) == len(sh) and all(abs(a - b) <= .02 * max(abs(a), abs(b)) for a, b in zip(t, sh)))
        for r in rows:
            r['unconverged_alike'] = both_stuck_alike(r)
        bad = [r['name'] for r in rows if not r['passed'] and not r.get('accepted') and not r['unconverged_alike']]
        print('not passed:', bad)
        if not rows or bad:
            sys.exit(1)


    if __name__ == '__main__':
        main()
