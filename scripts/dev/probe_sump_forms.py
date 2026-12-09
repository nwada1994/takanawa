"""Forms of SUMP that were not verified: a free variable of 10 or more and the lower limit of sigma.

Three hypotheses, observed with sequential locked SHELXL runs on the tuning micro (L.S. 0 and 3):
 H1  a free variable written with 10 added (FVAR ... 10.6) is held fixed, in the sof of an atom
     and in a SUMP term;
 H2  the effective sigma is max(sigma, 0.0001): sigma .00005 and .0001 give .0001, .0002 gives .0002;
 H3  a SUMP that names a free variable that no atom uses and that is fixed (10 added).
Each case also runs in takanawa; the statistics (restraint count, Restrained GooF) and the FVAR
of the .res are put side by side.  The H1 and H3 L.S. 3 cases have a deviation of 9.9 to 10.1: the
disagreement with shelxl came from the size of the deviation, not from the 10 added (docs/findings/
sump.md, "SUMP with a deviation of 1 or more").  takanawa now weights such a row as shelxl does
(sigma_eff = max(sigma', |deviation|/100)), so it no longer refuses it; `job.run` does not raise,
it writes the error into the .lst, so a refusal or a D-72 stop shows as `takanawa_stopped` (the line of
the .lst) and a missing .res, not as an exception.  The takanawa output from before the sigma_eff rule
(the deviation refusal, and the D-72 stop of h1) is kept in out/sump/forms-before-sigma-eff/; the
findings quote it from there.  The converged comparison of h1 and h3 is probe_sump_match_conv.py.

A free variable of 10 or more is used as a plain number when the deviation is small: the two TEN
cases (FVAR .8 .6 .3 10.2, SUMP 10.9 .01 1 2 1 4, deviation .1) are compared with shelxl by the
audited comparison of the parameters (the section 2 criteria), at L.S. 0 and at L.S. 30; the
result is out/sump/forms/ten_<case>/comparison.json.

PYTHONPATH=src:scripts/dev SHELXL_MEM=2g <main env>/bin/python scripts/dev/probe_sump_forms.py
Output: out/sump/forms/<case>/ and out/sump/forms/summary.json
"""
from pathlib import Path
import json
import re
import probe_dfix_weights as p
from takanawa import job
from takanawa.dev import shelxl

OUT = Path('out/sump/forms')


def base(fvar):
    text = p.micro().replace('FVAR .8', 'FVAR ' + fvar)
    text = text.replace('11 0.025000', '21 0.025000', 1)
    text = text.replace('11 0.028000', '31 0.028000', 1)
    return text


# (name, FVAR line, SUMP line, L.S.)
CASES = [
    ('h1_free_ref', '.8 .6 .3', 'SUMP 1 .01 1 2 1 3', 0),
    ('h1_fixed_atom_ls0', '.8 10.6 .3', 'SUMP 1 .01 1 2 1 3', 0),
    ('h1_fixed_atom_ls3', '.8 10.6 .3', 'SUMP 1 .01 1 2 1 3', 3),
    ('h1_fixed_other_ls3', '.8 .6 10.3', 'SUMP 1 .01 1 2 1 3', 3),
    ('h3_fixed_only_ls0', '.8 .6 .3 10.2', 'SUMP .7 .01 1 2 1 4', 0),
    ('h3_fixed_only_ls3', '.8 .6 .3 10.2', 'SUMP .7 .01 1 2 1 4', 3),
    ('h2_sigma_5e-5', '.8 .6 .3', 'SUMP 1 .00005 1 2 1 3', 0),
    ('h2_sigma_1e-4', '.8 .6 .3', 'SUMP 1 .0001 1 2 1 3', 0),
    ('h2_sigma_2e-4', '.8 .6 .3', 'SUMP 1 .0002 1 2 1 3', 0),
    ('h2_sigma_3e-4', '.8 .6 .3', 'SUMP 1 .0003 1 2 1 3', 0),
]


# (name, FVAR line, SUMP line, L.S.)
TEN_CASES = [
    ('ten_ls0', '.8 .6 .3 10.2', 'SUMP 10.9 .01 1 2 1 4', 0),
    ('ten_ls30', '.8 .6 .3 10.2', 'SUMP 10.9 .01 1 2 1 4', 30),
]


def run_ten_cases():
    """The audited comparison with shelxl of a free variable of 10 or more that a small deviation
    leaves in the SUMP."""
    import probe_dfix_final as final
    import probe_sump_checks
    from takanawa.dev import compare
    original = compare._parameters
    compare._parameters = probe_sump_checks.checked_parameters
    try:
        hkl = p.data(p.micro(), dmin=1.1, seed=144)
        for name, fvar, sump, cycles in TEN_CASES:
            text = shelxl.edited(base(fvar), ls_cycles=cycles, add=['MORE 3', sump])
            result = final.run_case(OUT / name, name, text, hkl, statistics_only=cycles == 0)
            ok = result['n_restraints'] == result['shelxl']['n_restraints'] == 1 and not result['failures']
            if cycles:
                ok = ok and result['converged'] and result['rows'] and any(
                    r['item'] == 'FVAR 4' for r in result['rows'])
            if not ok:
                raise RuntimeError('%s did not pass the comparison (converged, no failure, FVAR 4 row)' % name)
    finally:
        compare._parameters = original


def lst_lines(lst):
    return [line.strip() for line in lst.splitlines()
            if 'SUMP' in line or 'Restrained GooF' in line or 'parameters refined' in line]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    hkl = p.data(p.micro(), dmin=1.1, seed=143)
    rows = []
    for name, fvar, sump, cycles in CASES:
        text = p.shelxl.edited(base(fvar), ls_cycles=cycles, add=['MORE 3', sump])
        row = dict(case=name, fvar=fvar, sump=sump, cycles=cycles)
        for who in ('shelxl', 'takanawa'):
            d = OUT / name / who
            d.mkdir(parents=True, exist_ok=True)
            (d / 't.ins').write_text(text, encoding='latin-1')
            (d / 't.hkl').write_text(hkl, encoding='latin-1')
            for ext in ('res', 'lst', 'fcf'):
                (d / ('t.' + ext)).unlink(missing_ok=True)
            if who == 'shelxl':
                shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=240)
            else:
                job.run(str(d / 't'), threads=1)
            lst = (d / 't.lst').read_text(encoding='latin-1') if (d / 't.lst').exists() else ''
            res = (d / 't.res').read_text(encoding='latin-1') if (d / 't.res').exists() else ''
            parsed = shelxl.read_listing(lst) if lst else None
            if who == 'takanawa':
                row['takanawa_stopped'] = [line.strip('* \n') for line in lst.splitlines()
                                           if 'refinement stopped' in line or 'not verified' in line]
                if not lst or row['takanawa_stopped']:
                    raise RuntimeError('takanawa stopped or wrote no listing for %s' % name)
            row[who] = dict(
                fvar_res=re.findall(r'^FVAR.*$', res, re.M),
                errors=[e.strip('* ') for e in parsed.errors] if parsed else [],
                n_restraints=parsed.n_restraints if parsed else None,
                restrained_goof=parsed.restrained_goof if parsed else None,
                lines=lst_lines(lst)[:12])
        rows.append(row)
        print(json.dumps(row), flush=True)
    (OUT / 'summary.json').write_text(json.dumps(rows, indent=2) + '\n')
    run_ten_cases()


if __name__ == '__main__':
    main()
