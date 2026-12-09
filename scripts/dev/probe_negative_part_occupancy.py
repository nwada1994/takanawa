"""The made-up inputs of step R-1: a negative PART atom near a symmetry element with a fixed occupancy
other than 1 and 0.5, against SHELXL (docs/findings/negative-part.md, "R-1").

Nothing of CCDC's coordinates, cell or reflections is used: the structures come from eadp_synth (a seed
gives the cell, the atoms and the noise), the negative PART atom is put 0.075 or 0.09 A from a twofold
axis, a mirror or an inversion centre (probe_negative_part_compare.case), and the intensities are
made from the model that has the occupancy.  CASES maps a name to (stage, make); make() gives (.ins,
.hkl).  The stage is "tuning" (seed 3) or "held-out" (seed 11: looked at once, no rule was changed
after it).  The occupancy is on the atom line (`10.2`) or on the PART line (`PART -1 10.75`).
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import eadp_synth as synth                                       # noqa: E402
import probe_negative_part_compare as npc                        # noqa: E402
import probe_negative_part_riding as npr                         # noqa: E402
from cctbx import uctbx                                          # noqa: E402
from takanawa.shelx import insfile                               # noqa: E402


def put_occupancy(ins, value, how):
    """The made-up input of npc.case with the occupancy `value` (a number between 0 and 1) written on
    the PART line (`PART -1 10.2`, the atom line keeps 11) or on the atom line of the negative PART
    atom (the first atom, `10.2`)."""
    code = "%g" % (10 + value)
    lines = ins.split("\n")
    i = lines.index("PART -1")
    if how == "part":
        lines[i] = "PART -1 " + code
    else:
        fields = lines[i + 1].split()
        fields[5] = code
        lines[i + 1] = " ".join(fields)
    return "\n".join(lines)


CASES = {}


def define(name, stage, build_case):
    CASES[name] = (stage, build_case)


def add_dfix(ins):
    """A DFIX (default sigma 0.02) from the negative PART atom (the first atom) to its nearest neighbour,
    its target the distance in the input (so the restraint does not pull against the data)."""
    parsed = insfile.read(ins)
    uc = uctbx.unit_cell(parsed.cell)
    first = parsed.atoms[0]
    site = [c.written for c in first.site]
    best = min(parsed.atoms[1:], key=lambda a: uc.distance(site, [c.written for c in a.site]))
    target = round(uc.distance(site, [c.written for c in best.site]), 3)
    return ins.replace("FVAR ", "DFIX %.3f %s %s\nFVAR " % (target, first.label, best.label), 1)


def _syn(kind, seed, distance, value, how, aniso=False, dfix=False):
    def make():
        ins, hkl = npc.case(kind, seed, aniso, distance=distance)
        ins = put_occupancy(ins, value, how)
        if dfix:
            ins = add_dfix(ins)
        # the intensities come from the model with this occupancy (and the same noise seed)
        return ins, synth.hkl(ins, d_min=.95, seed=seed)
    return make


def _riding(hydrogen_near, value, how):
    def make():
        ins, hkl = npr.case(hydrogen_near=hydrogen_near)
        ins = put_occupancy(ins, value, how)
        return ins, synth.hkl(ins, d_min=.95, seed=3)
    return make


# tuning: seed 3; held-out: seed 11 (looked at once, nothing changed after it)
define("t-axis-atom-0.2", "tuning", _syn("axis", 3, .075, .2, "atom"))
define("t-axis-part-0.75", "tuning", _syn("axis", 3, .075, .75, "part"))
define("t-mirror-atom-0.2", "tuning", _syn("mirror", 3, .075, .2, "atom"))
define("t-centre-part-0.75", "tuning", _syn("centre", 3, .075, .75, "part"))
define("t-riding-hydrogen-atom-0.2", "tuning", _riding(True, .2, "atom"))
define("t-riding-parent-part-0.75", "tuning", _riding(False, .75, "part"))
define("t-dfix-atom-0.2", "tuning", _syn("axis", 3, .075, .2, "atom", dfix=True))
define("t-aniso-atom-0.2", "tuning", _syn("axis", 3, .3, .2, "atom", aniso=True))
define("h-axis-part-0.3", "held-out", _syn("axis", 11, .09, .3, "part"))
define("h-mirror-atom-0.65", "held-out", _syn("mirror", 11, .09, .65, "atom"))
define("h-centre-atom-0.2", "held-out", _syn("centre", 11, .09, .2, "atom"))
# the last of the twelve SHELXL runs: the low end of the values (added after the first eleven agreed;
# nothing was changed after it)
define("h-mirror-part-0.1", "held-out", _syn("mirror", 11, .09, .1, "part"))
