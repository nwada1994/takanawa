"""Recheck the synthetic special-position inputs with the current product code.

Reuses the saved SHELXL outputs (reuse=True) and runs only takanawa, so the
recorded numbers come from the product code at HEAD, not from candidate code.
"""
from pathlib import Path
import json
import re
import shutil
import subprocess
import probe_dfix_final as final
import probe_sadi_final  # Install the audited parameter comparator.
from takanawa.dev import compare
with compare.using_parameters(probe_sadi_final.checked_parameters):
    import takanawa

    root = Path('out/special-restraints')
    out = root / 'product-synthetic'
    # The 17 accepted forms of the L.S. 100 synthetic inputs (the list of
    # scripts/dev/probe_special_restraints_all_tables.py). No mirror FLAT input is
    # saved, so no mirror FLAT case is run.
    cases = [('compare', 'isor'), ('symmetries', 'inversion'), ('symmetries', 'mirror'),
             ('symmetries', 'fourfold'), ('part', 'isor'),
             ('compare', 'simu'), ('compare', 'simu_all'), ('part', 'simu'), ('mixed', 'special'),
             ('compare', 'rigu'), ('compare', 'rigu_all'),
             ('delu-comparison', 'axis'), ('delu-comparison', 'inversion'),
             ('compare', 'flat'),
             ('same-compare', 'reference'), ('same-compare', 'target'),
             ('chiv-neighbour', 'special')]


    def head():
        return subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True,
                              check=True).stdout.strip()


    def restraint_lines(path):
        return [line.strip() for line in (path / 't.ins').read_text(encoding='latin-1').splitlines()
                if re.match(r'(ISOR|SIMU|RIGU|DELU|FLAT|SAME|CHIV)\b', line.strip())]


    out.mkdir(parents=True, exist_ok=True)
    results = {}
    inputs = {}
    for group, name in cases:
        src = root / group / 'shelxl' / name
        case = group + '-' + name
        dest = out / 'shelxl' / case
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(src, dest, dirs_exist_ok=True)
        inputs[case] = restraint_lines(dest)
        text = (dest / 't.ins').read_text(encoding='latin-1')
        hkl = (dest / 't.hkl').read_text(encoding='latin-1')
        try:
            r = final.run_case(out, case, text, hkl, reuse=True)
            results[case] = {'converged': r['converged'], 'failures': len(r['failures']),
                             'shelxl_n': r['shelxl']['n_restraints'],
                             'takanawa_n': r['n_restraints'],
                             'shelxl_goof': r['shelxl']['restrained_goof'],
                             'takanawa_goof': r['restrained_goof']}
        except Exception as exc:
            results[case] = {'exception': repr(exc)}
        summary = {'commit': head(), 'takanawa_source': str(Path(takanawa.__file__).resolve().parents[1]),
                   'inputs': inputs, 'results': results}
        (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
        print(case, results[case], flush=True)
