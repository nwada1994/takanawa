"""Does smtbx's HKLF 5 route (cctbx.xray.observations with batch numbers, twin_fraction) give shelxl's numbers?

Reads the input set of `exp_refine5` of probe_t0_hklf5.py (out/t0/exp/refine5/ls15/), builds the model with
takanawa's reader (HKLF 4 text), makes the observations from the HKLF 5 file with
`miller.array.as_xray_observations(scale_indices=..., twin_fractions=...)`, and refines BASF, the
scale and the atoms with smtbx's own normal equations (no takanawa refinement code).  Prints wR2,
R1, GooF, BASF and its su, to compare with the shelxl .lst of the same input (step T-0, issue takanawa_private#9)."""

import math
import sys
from pathlib import Path

from cctbx import miller, xray
from cctbx.array_family import flex
from iotbx.shelx import hklf
from scitbx.lstbx import normal_eqns_solving
from smtbx.refinement import constraints, least_squares

from takanawa.shelx import build

DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "out/t0/exp/refine5/ls15")
NAME = DIR.name
start = float(sys.argv[2]) if len(sys.argv) > 2 else 0.2

ins = (DIR / (NAME + ".ins")).read_text().replace("HKLF 5", "HKLF 4")
model = build.build(ins)
xs = model.xray_structure
xs.scattering_type_registry(table="it1992")
with open(DIR / (NAME + ".hkl")) as f:
    reader = hklf.reader(file_object=f)
cs = xs.crystal_symmetry()
ma = reader.as_miller_arrays(crystal_symmetry=cs, merge_equivalents=False, anomalous=not xs.space_group().is_centric())
fo_sq = ma[0].set_observation_type_xray_intensity()
batch = reader.batch_numbers()
tf = xray.twin_fraction(start, True)
obs = fo_sq.as_xray_observations(scale_indices=batch, twin_fractions=(tf,))
print("measured lines", obs.fo_sq.size(), "of", fo_sq.size(), "lines")
repar = constraints.reparametrisation(xs, model.constraints, model.connectivity_table(), temperature=model.temperature,
                                      twin_fractions=(tf,))
ls = least_squares.crystallographic_ls(obs, repar, weighting_scheme=least_squares.mainstream_shelx_weighting(0.1, 0.0),
                                       may_parallelise=False)
for cycle in range(15):
    ls.build_up()
    if cycle in (0, 14):
        print("cycle %d: wR2 %.4f GooF %.3f BASF %.5f" % (cycle + 1, ls.wR2(), ls.goof(), tf.value))
    ls.solve()
    ls.step_forward()
    ls.reset()
ls.build_up(objective_only=False)
print("final: wR2 %.4f GooF %.3f" % (ls.wR2(), ls.goof()))
r1_4, n4 = ls.r1_factor(cutoff_factor=4)
r1, n = ls.r1_factor()
print("R1 %.4f for %d Fo>4sig, %.4f for %d data" % (r1_4, n4, r1, n))
cov = ls.covariance_matrix_and_annotations()
for name in cov.annotations:
    if "twin" in name.lower() or "fraction" in name.lower():
        print(name, "value %.5f su %.5f" % (tf.value, math.sqrt(cov.variance_of(name))))
print("annotations (first/last):", list(cov.annotations)[:2], list(cov.annotations)[-3:])
