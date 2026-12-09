"""Exercise missing-comparison guards using an existing converged FVAR case."""
from copy import deepcopy
from pathlib import Path
import probe_sadi_final as audit
from takanawa.dev import compare, shelxl
with compare.using_parameters(audit.checked_parameters):
    from takanawa import job
    from takanawa.shelx import insfile

    base = Path('out/chiv/extra')
    sd, td = base/'shelxl/fvar_positive', base/'takanawa/fvar_positive'
    tk = job.refine_files(td/'t.ins', strict=True)
    lst = shelxl.read_listing((sd/'t.lst').read_text(encoding='latin-1'))
    s = insfile.read((sd/'t.res').read_text(encoding='latin-1'))
    t = insfile.read((td/'t.res').read_text(encoding='latin-1'))

    def run(listing):
        result = compare.Comparison('audit')
        compare._statistics(result, listing, tk)
        audit.checked_parameters(result, listing, s, t, tk)
        if result.failures:
            raise RuntimeError('failed rows')
        return result

    run(lst)
    for mutation in ('empty_atoms', 'empty_parameters', 'missing_fvar', 'missing_wr2'):
        bad = deepcopy(lst)
        if mutation == 'empty_atoms':
            bad.atoms.clear()
        elif mutation == 'empty_parameters':
            bad.parameters.clear()
        elif mutation == 'missing_fvar':
            bad.parameters.pop('FVAR 2')
        else:
            bad.wr2 = None
        try:
            run(bad)
        except (RuntimeError, TypeError, ValueError):
            print(mutation, 'detected', flush=True)
        else:
            raise AssertionError(mutation + ' was not detected')
