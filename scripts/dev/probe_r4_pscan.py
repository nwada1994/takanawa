"""Step R-4: the exponent p of the weights (r_k = t_k N_kk^p) and the strength f (f r r^T / T) of the origin rows tried on the made-up inputs with a
heavy atom of probe_r4_compare.py, with takanawa itself (SHELXL's outputs come from the cache: no SHELXL runs).  Not a product code: the row of the
product is p = 1, f = 1 (the decision of the owner for step R-4, D-127); this is the data for a later step.

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_pscan.py CASE [CASE ...]

Prints for each (p, f) the number of rows outside the criteria and the su of the Br atoms along the polar directions."""
import sys

import numpy as np
from scitbx.array_family import flex

import probe_r4_compare as P
from takanawa import origin
from takanawa.dev import compare

SETTING = {"p": 1.0, "f": 1.0}


def add_to(self, normal_eqns, jacobian_transpose, params):
    diagonal = np.asarray(normal_eqns.normal_matrix_packed_u().matrix_packed_u_diagonal(), dtype=float)
    for direction in self.directions:
        t = origin.translation(self.structure, jacobian_transpose, direction)
        if not t.any():
            continue
        row = t * diagonal ** SETTING["p"]
        normal_eqns.add_equation(0, flex.double(row.tolist()), SETTING["f"] / float(row @ t))


origin.OriginRows.add_to = add_to


def main(cases):
    for name in cases:
        ins, hkl = P.CASES[name.removeprefix("conv-")]()
        wd = P.OUT / (name + "-pscan")
        if name.startswith("conv-"):
            ins = P.o.converged(ins, hkl, P.OUT / name / "pre")
        print("## %s" % name)
        for p in (1.0, 1.25, 1.5, 2.0, 3.0):
            for f in (1.0, 2.0, 4.0):
                SETTING.update(p=p, f=f)
                result = compare.compare(ins, hkl, wd, name="cmp", mem="2g")
                br = {r.item: (r.shelxl, r.takanawa) for r in result.rows if r.item.startswith("BR") and r.item.endswith(" su")}
                print("p %.2f f %.1f: %2d outside  %s" % (p, f, len(result.failures),
                      "  ".join("%s %.2g/%.2g" % (k[:-3], *v) for k, v in br.items() if k.split()[1] in "xyz")[:150]), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
