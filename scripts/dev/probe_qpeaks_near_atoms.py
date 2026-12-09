"""Which Q peaks near an atom does shelxl leave out? (step 29, docs/findings/qpeaks-near-atoms.md section 2)

Synthetic inputs, one cause at a time.  Each input has pairs of an atom A (in the model) and a ghost P of
carbon (in the data only) at a given distance d from A, with 12 (or 4) filler carbon atoms in both.  The data
are the exact structure factors of A + P + fillers at d_min 0.8 A, so that the difference map has a peak at
each P and little else.  shelxl and takanawa are asked for 60 peaks, and for each P it is noted whether a Q
peak of the list lies within 0.3 A of it and how far from an atom that peak is.

    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_near_atoms.py takanawa E1 [E2 ...]   # takanawa only
    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_near_atoms.py both E1 [E2 ...]       # shelxl once, takanawa once
    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_near_atoms.py show E1 [E2 ...]       # read the saved runs again

The design (what each experiment is for) is in the findings; EXPERIMENTS below is the table of it.  Everything comes from
the seed of the experiment, so the same input can be made again.  The runs are kept under out/qpeaks-2/near-atoms/<name>/.
"""
from __future__ import annotations

import json
import math
import random
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path("out/qpeaks-2/near-atoms")
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

LATT = {"P": 1, "I": 2, "R": 3, "F": 4, "A": 5, "B": 6, "C": 7}
DISTANCES = (0.32, 0.36, 0.40, 0.45, 0.50, 0.55, 0.60, 0.70)
FEW = (0.36, 0.45, 0.55, 0.70)
SEPARATION = 3.0            # A between every two sites that are not a pair (symmetry images included)
D_MIN = 0.8
PEAKS = 60
FOUND = 0.3                 # a Q peak within this of a ghost is that ghost's peak

# weak ghosts 0.4 e/A^3, strong 2.5 (the occupancies are set from takanawa runs alone, calibrate())
GHOST_SOF = {"weak": 0.05, "strong": 0.31}

CELL_MONO = (22.0, 20.0, 22.0, 90.0, 105.0, 90.0)
CELL_HEX = (26.0, 26.0, 24.0, 90.0, 90.0, 120.0)
CELL_ORTH = (17.0, 18.0, 19.0, 90.0, 90.0, 90.0)
CELL_MONO120 = (22.0, 20.0, 22.0, 90.0, 120.0, 90.0)

# name: (space group, cell, element of A, ghost height, directions, distances, fillers, seed)
EXPERIMENTS = {
    "E1": ("C 1 2/c 1", CELL_MONO, "C", "weak", "random", DISTANCES, 12, 2026111401),
    "E2": ("P 1 2/c 1", CELL_MONO, "C", "weak", "random", DISTANCES, 12, 2026111402),
    "E3": ("R -3 :H", CELL_HEX, "C", "weak", "random", DISTANCES, 4, 2026111403),
    "E4": ("P -3", CELL_HEX, "C", "weak", "random", DISTANCES, 12, 2026111404),
    "E5": ("P 21 21 21", CELL_ORTH, "C", "weak", "random", DISTANCES, 12, 2026111405),
    "E6": ("C 1 2/c 1", CELL_MONO, "Au", "weak", "random", DISTANCES, 12, 2026111406),
    "E7": ("C 1 2/c 1", CELL_MONO, "H", "weak", "random", DISTANCES, 12, 2026111407),
    "E8": ("C 1 2/c 1", CELL_MONO, "C", "strong", "random", DISTANCES, 12, 2026111408),
    "E9": ("C 1 2/c 1", CELL_MONO, "C", "weak", "layer", FEW, 12, 2026111409),
    # E10 (chosen after E1-E9, findings 2.8): the hexagonal cell of E3 and E4 without the 3-fold axis
    "E10": ("P -1", CELL_HEX, "C", "weak", "random", DISTANCES, 12, 2026111410),
    # E11 (chosen after E10, findings 2.10): the cell of E1 with beta = 120 degrees instead of 105
    "E11": ("C 1 2/c 1", CELL_MONO120, "C", "weak", "random", DISTANCES, 12, 2026111411),
}


def _sites(name):
    """The sites of experiment `name`: [dict(label, element, frac, sof, role, d, pair)], in the cell and
    the symmetry of the experiment, and the crystal symmetry."""
    from cctbx import crystal, sgtbx
    from takanawa import fourier, grids
    symbol, cell, element, height, directions, distances, fillers, seed = EXPERIMENTS[name]
    rng = random.Random(seed)
    cs = crystal.symmetry(unit_cell=cell, space_group_symbol=symbol)
    sg, uc = cs.space_group(), cs.unit_cell()
    sites = []

    def far_enough(frac, others, limit):
        if not others:
            return True
        return float(fourier.image_distances(frac, [o["frac"] for o in others], sg, uc).min()) >= limit

    def general(frac):
        return sgtbx.site_symmetry(uc, sg, frac, SEPARATION).multiplicity() == sg.order_z()

    if directions == "layer":
        grid = grids.automatic_grid(sg, uc, D_MIN)
        axis = grid.axis                  # layers perpendicular to this axis of the cell
        normal = np.asarray(uc.fractionalization_matrix()).reshape(3, 3)[axis]   # gradient of the fractional coordinate
        normal = normal / np.linalg.norm(normal)
    for k, d in enumerate(distances):
        for kind in (("random",) if directions == "random" else ("along", "across")):
            for _ in range(5000):
                a = tuple(rng.random() for _ in range(3))
                if not general(a) or not far_enough(a, sites, SEPARATION):
                    continue
                if kind == "random":
                    v = np.array([rng.gauss(0, 1) for _ in range(3)])
                elif kind == "along":
                    v = normal.copy()
                else:
                    v = np.array([rng.gauss(0, 1) for _ in range(3)])
                    v = v - normal * float(v @ normal)
                v = v / np.linalg.norm(v) * d
                p = tuple(a[i] + x for i, x in enumerate(uc.fractionalize(tuple(float(t) for t in v))))
                if not far_enough(p, sites, SEPARATION):
                    continue
                sites.append(dict(frac=a, element=element, sof=1.0, role="A", d=d, kind=kind, pair=len(sites) // 2))
                sites.append(dict(frac=p, element="C", sof=GHOST_SOF[height], role="P", d=d, kind=kind,
                                  pair=len(sites) // 2))
                break
            else:
                raise RuntimeError("no room for the pair of %.2f A" % d)
    for _ in range(fillers):
        for _ in range(5000):
            a = tuple(rng.random() for _ in range(3))
            if general(a) and far_enough(a, sites, SEPARATION):
                sites.append(dict(frac=a, element="C", sof=1.0, role="F", d=None, kind=None, pair=None))
                break
        else:
            raise RuntimeError("no room for a filler")
    return cs, sites


def _ins(name, cs, sites, with_ghosts, ls=0, fvar=1.0):
    symbol, cell, element, *_ = EXPERIMENTS[name]
    sg = cs.space_group()
    latt = LATT[sg.conventional_centring_type_symbol()]
    if not sg.is_centric():
        latt = -latt
    lines = ["TITL near", "CELL 0.71073 %s" % " ".join("%g" % c for c in cell), "ZERR 1 0 0 0 0 0 0", "LATT %d" % latt]
    for op in sg.smx():
        xyz = op.as_xyz().upper().replace(" ", "")
        if xyz != "X,Y,Z":
            lines.append("SYMM " + xyz)
    elements = sorted({s["element"] for s in sites if with_ghosts or s["role"] != "P"})
    lines.append("SFAC " + " ".join(elements))
    for e in elements:
        lines.append("DISP $%s 0 0 0" % e)
    lines.append("UNIT " + " ".join("4" for _ in elements))
    lines += ["L.S. %d" % ls, "LIST 6", "FMAP 2", "PLAN %d" % PEAKS, "FVAR %.6f" % fvar]
    counter = {}
    for s in sites:
        if s["role"] == "P" and not with_ghosts:
            continue
        counter[s["element"]] = counter.get(s["element"], 0) + 1
        u = {"H": 0.05, "Au": 0.02}.get(s["element"], 0.03)
        occ = 11.0 if s["sof"] == 1.0 else 10.0 + s["sof"]
        label = "%s%d" % (s["element"].upper(), counter[s["element"]])
        s.setdefault("label", label) if with_ghosts else None
        lines.append("%-6s %d %.5f %.5f %.5f %.5f %.3f" % (label, elements.index(s["element"]) + 1, *s["frac"], occ, u))
    lines += ["HKLF 4", "END", ""]
    return "\n".join(lines)


def _hkl(complete_ins, scale_to=60000.0):
    """(.hkl text, osf): the exact intensities |Fc|^2 of the complete structure times k, with
    sigma = 0.03 I + 2, k = 1 unless the strongest would not fit the format; osf = sqrt(k)."""
    from takanawa.shelx import build
    xs = build.build(complete_ins).xray_structure
    intensity = xs.structure_factors(d_min=D_MIN, algorithm="direct").f_calc().as_intensity_array()
    top = float(max(intensity.data()))
    k = 1.0 if top <= scale_to else scale_to / top
    out = []
    for h, v in zip(intensity.indices(), intensity.data()):
        value = v * k
        out.append("%4d%4d%4d%8.2f%8.2f%4d" % (h[0], h[1], h[2], value, 0.03 * value + 2.0, 1))
    out.append("   0   0   0    0.00    0.00   0")
    return "\n".join(out) + "\n", math.sqrt(k)


def build_input(name):
    """(.ins text of the model without the ghosts, .hkl text, sites, crystal symmetry)."""
    cs, sites = _sites(name)
    complete = _ins(name, cs, sites, True)
    hkl, osf = _hkl(complete)
    model = _ins(name, cs, sites, False, fvar=osf)
    return model, hkl, sites, cs


def _peak_near(peaks, frac, xs):
    """The Q peak of the list nearest to `frac` (a symmetry image counts) and its distance; (None, None) if
    none is within FOUND."""
    from takanawa import fourier
    best = None
    for q in peaks:
        d = float(fourier.image_distances(q.frac, [frac], xs.space_group(), xs.unit_cell())[0])
        if d <= FOUND and (best is None or d < best[1]):
            best = (q, d)
    return best if best else (None, None)


def _atom_distance(frac, xs):
    from takanawa import fourier
    d, label = fourier.nearest_atom(frac, xs)[:2]
    return d, label


def table(name, sites, wd):
    """One row per ghost: the planted distance, whether each program has a peak there and how far
    from an atom it is (the nearest atom of the model, symmetry images included)."""
    from takanawa import fourier
    from takanawa.dev import fourier_check as fc
    from takanawa.shelx import build
    rows = []
    res = {}
    for program in ("shelxl", "takanawa"):
        path = wd / program / "t.res"
        if path.exists():
            res[program] = path.read_text(encoding="latin-1")
    if not res:
        return rows
    xs = fourier.output_structure(build.build(next(iter(res.values()))))
    atoms = [s for s in sites if s["role"] != "P"]
    for s in sites:
        if s["role"] != "P":
            continue
        row = dict(d=s["d"], kind=s["kind"], pair=s["pair"])
        for program, text in res.items():
            q, dist = _peak_near(fc.q_lines(text), s["frac"], xs)
            row[program] = None if q is None else dict(rank=int(q.name[1:]), height=q.height,
                                                       to_atom=round(_atom_distance(q.frac, xs)[0], 3))
        rows.append(row)
    return rows


def show(name, rows):
    print("%s %s" % (name, EXPERIMENTS[name][:5]))
    print("  %-6s %-7s | %-28s | %-28s" % ("d", "dir", "shelxl (rank, height, to atom)", "takanawa"))
    fmt = lambda r: "listed Q%-2d %.2f  %.3f A" % (r["rank"], r["height"], r["to_atom"]) if r else "not listed"
    for r in rows:
        print("  %.2f   %-7s | %-28s | %-28s" % (r["d"], r["kind"], fmt(r.get("shelxl")), fmt(r.get("takanawa"))))


def run(name, mode):
    from takanawa.dev import fourier_check as fc, shelxl
    model, hkl, sites, cs = build_input(name)
    wd = (ROOT / name).resolve()
    if mode == "takanawa":
        fc.run_takanawa(model, hkl, wd / "takanawa", "t")
    elif mode == "both":
        fc.run(model, hkl, wd, "t")
    (wd / "sites.json").write_text(json.dumps(sites, indent=1))
    rows = table(name, sites, wd)
    (wd / "rows.json").write_text(json.dumps(rows, indent=1))
    show(name, rows)
    return rows


def calibrate(name):
    """takanawa alone: the heights of the ghosts' peaks (to set GHOST_SOF)."""
    rows = run(name, "takanawa")
    print("  heights:", [r["takanawa"]["height"] if r.get("takanawa") else None for r in rows])


def main(args):
    mode, names = args[0], args[1:]
    ROOT.mkdir(parents=True, exist_ok=True)
    for name in names:
        if mode == "show":
            wd = (ROOT / name).resolve()
            sites = json.loads((wd / "sites.json").read_text())
            rows = table(name, sites, wd)
            show(name, rows)
        else:
            run(name, mode)


if __name__ == "__main__":
    main(sys.argv[1:])
