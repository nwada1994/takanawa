"""Diagnose Fo > 4 sigma ties in converged synthetic comparisons."""
from pathlib import Path
import numpy as np
from takanawa import job
from takanawa.dev import compare

for name in ('groups_m2','groups_m3','groups_m4','groups_different_sigma','groups_defs'):
    result = job.refine_files(Path('out/sadi/micro_dense/takanawa')/name/'t.ins', strict=True)
    ls = result.refinement.ls
    obs = ls.observations.fo_sq
    fo2 = np.asarray(obs.data())
    sigma = np.asarray(obs.sigmas())
    fc = np.sqrt(np.asarray(ls.fc_sq.data()) * ls.scale_factor())
    fo = np.sqrt(np.maximum(fo2,0))
    selected = (fo2-2*sigma) > 1e-9*abs(fo2)
    ties = abs(fo2-2*sigma) <= compare.TIE_TOLERANCE*abs(fo2)
    strict = np.abs(fo-fc)[selected].sum()/fo[selected].sum()
    with_ties = np.abs(fo-fc)[selected | ties].sum()/fo[selected | ties].sum()
    print(name, 'ties', ties.sum(), 'R1 strict', strict, 'with ties', with_ties, flush=True)
