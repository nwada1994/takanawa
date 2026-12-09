"""Two SUMP observations that the tests do not keep (docs/findings/sump.md).

1. seed 143, `SUMP 1 .05 1 2 1 3` on the tuning micro (21/31 atoms, FVAR .8 .6 .3), 40 cycles:
   takanawa and shelxl both written to out/sump/seed143/ (the xfail case of tests/shelxl/test_sump.py).
2. L.S. 0 with a deviation of 9.9 (990 sigma): FVAR .8 10.6 .3 and `SUMP 1 .01 1 2 1 3`, seed 144.
   The shelxl output goes to out/sump/gooF-jitter/shelxl/, takanawa's to out/sump/gooF-jitter/takanawa/
   (since the sigma_eff rule takanawa accepts the form; at L.S. 0 the statistics keep 1/sigma'^2,
   so its Restrained GooF is the 57.547 that the source of commit 028b7e6 gave before).

PYTHONPATH=src:scripts/dev SHELXL_MEM=2g <main env>/bin/python scripts/dev/probe_sump_jitter.py
"""
import shutil
from pathlib import Path

import probe_sump_checks  # noqa: F401  (audited comparison of the parameters)
from takanawa.dev import compare
with compare.using_parameters(probe_sump_checks.checked_parameters):
    import probe_dfix_final as final
    import probe_dfix_weights as p
    from takanawa import job
    from takanawa.dev import shelxl

    OUT = Path('out/sump')


    def linked_micro(fvar):
        text = p.micro().replace('FVAR .8', 'FVAR ' + fvar)
        return text.replace('11 0.025000', '21 0.025000', 1).replace('11 0.028000', '31 0.028000', 1)


    def seed143():
        base = linked_micro('.8 .6 .3')
        hkl = p.data(base, dmin=1.1, seed=143)
        text = shelxl.edited(base, ls_cycles=40, add=['MORE 3', 'SUMP 1 .05 1 2 1 3'])
        result = final.run_case(OUT / 'seed143', 'seed143', text, hkl)
        print('seed143 takanawa', result['restrained_goof'], 'shelxl', result['shelxl'].get('restrained_goof'),
              'failures', len(result['failures']), 'converged', result['converged'], flush=True)


    def gooF_jitter():
        base = linked_micro('.8 10.6 .3')
        hkl = p.data(base, dmin=1.1, seed=144)
        text = shelxl.edited(base, ls_cycles=0, add=['MORE 3', 'SUMP 1 .01 1 2 1 3'])
        directory = OUT / 'gooF-jitter' / 'shelxl'
        directory.mkdir(parents=True, exist_ok=True)
        (directory / 't.ins').write_text(text, encoding='latin-1')
        (directory / 't.hkl').write_text(hkl, encoding='latin-1')
        for ext in ('res', 'lst', 'fcf'):
            (directory / ('t.' + ext)).unlink(missing_ok=True)
        shelxl.run(directory, 't', flags=('-t1',), mem='2g', timeout=240)
        listing = (directory / 't.lst').read_text(encoding='latin-1')
        print('gooF-jitter shelxl', shelxl.read_listing(listing).restrained_goof, flush=True)
        takanawa = OUT / 'gooF-jitter' / 'takanawa'
        takanawa.mkdir(parents=True, exist_ok=True)
        shutil.copy(directory / 't.ins', takanawa / 't.ins')
        shutil.copy(directory / 't.hkl', takanawa / 't.hkl')
        for name in ('res', 'lst', 'fcf'):
            (takanawa / ('t.' + name)).unlink(missing_ok=True)
        job.run(str(takanawa / 't'), threads=1)       # writes t.lst and t.res (refine_files writes no .lst)
        tk = job.refine_files(takanawa / 't.ins', strict=True)
        print('gooF-jitter takanawa', tk.refinement.restrained_goof(tk.final), 'GooF', tk.final.goof, flush=True)


    if __name__ == '__main__':
        seed143()
        gooF_jitter()
