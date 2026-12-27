"""Inputs for the combinations that crystal-sponge refinements use (TWIN and BASF, EXTI, ABIN with restraints, riding groups and
free occupancies): a COD structure (tests/data/cod, CC0) with restraints that its own bonds make.

The restraints are made from the connectivity of the structure (the atoms of PART 0 that are not hydrogen atoms), and their
targets are the present distances moved by a little, so that every restraint pulls.  Nothing here depends on one structure.
"""

import os
from pathlib import Path

from takanawa.dev import cifref
from takanawa.shelx import build, connectivity, insfile

COD = Path(__file__).parent.parent / "data" / "cod"


def cod_path(cod):
    """tests/data/cod/<cod>.cif, or in one of its sub-folders."""
    for path in (COD / (cod + ".cif"), *COD.glob("*/" + cod + ".cif")):
        if path.exists():
            return path
    raise FileNotFoundError(cod)


def cod_deposit(cod):
    return cifref.read_deposit(cod_path(cod))


class Frame:
    """The atoms of a .res that restraints can name: the bonded pairs and triples of the non-hydrogen atoms in PART 0."""

    def __init__(self, res_text):
        model = build.build(res_text)
        self.ins = model.ins
        self.structure = model.xray_structure
        graph = connectivity.build(self.ins, self.structure)
        atoms = self.ins.atoms
        ok = [i for i, a in enumerate(atoms) if a.part == 0 and not insfile._is_hydrogen(a)]
        self.graph = graph
        self.names = {i: insfile.display_name(atoms[i]) for i in range(len(atoms))}
        self.elements = {i: atoms[i].element.upper() for i in range(len(atoms))}
        self.pairs = [(a.index, b.index) for a, b in graph.pairs(1, selected=ok, identity_only=True)]
        self.triples = [(a.index, b.index) for a, b in graph.pairs(2, selected=ok, identity_only=True)]
        self.chain = self._chain()
        self.anisotropic = [i for i in ok if not atoms[i].is_isotropic]

    def distance(self, i, j):
        scatterers = self.structure.scatterers()
        return self.structure.unit_cell().distance(scatterers[i].site, scatterers[j].site)

    def _chain(self):
        """Atoms along bonds, as far as five, from the first bonded pair that has two more atoms after it."""
        neighbours = {}
        for i, j in self.pairs:
            neighbours.setdefault(i, []).append(j)
            neighbours.setdefault(j, []).append(i)
        for start in sorted(neighbours):
            path = [start]
            while len(path) < 5:
                following = [n for n in neighbours[path[-1]] if n not in path and self.elements[n] != "ZN"]
                if not following:
                    break
                path.append(min(following))
            if len(path) >= 4:
                return path
        return []

    def named(self, indices):
        return " ".join(self.names[i] for i in indices)


def restraint_lines(res_text, kinds, count=3):
    """Lines for the restraints in `kinds` (DFIX, DANG, SADI, SIMU, DELU, RIGU, ISOR, FLAT, CHIV, EADP), each on bonds of the
    structure in `res_text`; for the atoms that are anisotropic where the kind needs it."""
    frame = Frame(res_text)
    lines = []
    carbon_pairs = [(i, j) for i, j in frame.pairs if frame.elements[i] == frame.elements[j] == "C"] or frame.pairs
    for kind in kinds:
        if kind == "DFIX":
            for i, j in frame.pairs[:count]:
                lines.append("DFIX %.3f 0.02 %s" % (frame.distance(i, j) + 0.02, frame.named((i, j))))
        elif kind == "DANG":
            for i, j in frame.triples[:count]:
                lines.append("DANG %.3f 0.04 %s" % (frame.distance(i, j) - 0.03, frame.named((i, j))))
        elif kind == "SADI":
            if len(carbon_pairs) >= 2:
                (a, b), (c, d) = carbon_pairs[0], carbon_pairs[1]
                lines.append("SADI 0.02 %s" % frame.named((a, b, c, d)))
        elif kind in ("SIMU", "DELU", "RIGU", "ISOR"):
            # (light atoms only: RIGU between atoms that differ by 8 or more in atomic number is another rule)
            light = [i for i in frame.anisotropic if frame.elements[i] in ("C", "N", "O", "F")]
            group = light[:10] or [i for i, _ in frame.pairs[:6]]
            sigma = {"SIMU": "0.04", "DELU": "0.01", "RIGU": "0.002", "ISOR": "0.1"}[kind]
            lines.append("%s %s %s" % (kind, sigma, frame.named(group)))
        elif kind == "FLAT":
            if frame.chain:
                lines.append("FLAT 0.1 %s" % frame.named(frame.chain[:5]))
        elif kind == "CHIV":
            degree = {}
            for i, j in frame.pairs:
                degree[i] = degree.get(i, 0) + 1
                degree[j] = degree.get(j, 0) + 1
            centres = [i for i in sorted(degree) if degree[i] == 3 and frame.elements[i] in ("C", "N")]
            if centres:
                lines.append("CHIV 0 0.1 %s" % frame.names[centres[0]])
        elif kind == "EADP":
            if carbon_pairs:
                i, j = carbon_pairs[-1]
                lines.append("EADP %s" % frame.named((i, j)))
        else:
            raise ValueError(kind)
    return lines


def twinned_hkl(ins_text, fraction, d_min=0.9, seed=1, scale=3000.0, relative=0.03, floor=2.0):
    """Fo^2 = k ((1 - x) |F(h)|^2 + x |F(-h)|^2) of the model of `ins_text` (with the anomalous scattering it has) at every
    index of its set, with noise of sigma = relative Fo^2 + floor: the data of an inversion twin of the fraction x."""
    import random
    from cctbx import miller
    from cctbx.array_family import flex
    xs = build.build(ins_text).xray_structure
    indices = xs.build_miller_set(anomalous_flag=True, d_min=d_min).indices()
    both = flex.miller_index(list(indices) + [tuple(-v for v in h) for h in indices])
    fc = miller.set(xs.crystal_symmetry(), both, anomalous_flag=True).structure_factors_from_scatterers(
        xs, algorithm="direct").f_calc().norm().data()
    n = len(indices)
    mixed = [(1 - fraction) * fc[i] + fraction * fc[n + i] for i in range(n)]
    k = scale / max(mixed)
    rng = random.Random(seed)
    lines = []
    for h, value in zip(indices, mixed):
        value *= k
        sigma = relative * abs(value) + floor
        lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append("   0   0   0    0.00    0.00")
    return "\n".join(lines) + "\n"


# ---- the comparison of a converged structure ------------------------------------------------------------------------------

def converged(ins_text, hkl_text, directory, cycles=40, fab_text=None, mem="2g"):
    """SHELXL's own converged structure (its .res, `cycles` cycles) of the input, to start both programs from: the two programs
    then take the same steps from the first cycle, and the comparison is of the minimum and not of the way to it (the owner's
    tests of the deposited structures start there too).  The DISP shelxl would use is learned and written for both."""
    import re
    from takanawa.dev import compare, shelxl
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    parsed = insfile.read(ins_text)
    if any(el.upper() not in {k.upper() for k in parsed.disp} for el in parsed.sfac):
        ins_text = shelxl.with_disp(ins_text, compare.learn_disp(ins_text, hkl_text, directory / "disp", "pre", mem=mem,
                                                                   fab_text=fab_text))
    ins_text = shelxl.edited(ins_text, ls_cycles=cycles)
    pre = directory / "pre"
    pre.mkdir(exist_ok=True)
    (pre / "pre.ins").write_text(ins_text, encoding="latin-1")
    (pre / "pre.hkl").write_text(hkl_text, encoding="latin-1")
    (pre / "pre.fab").unlink(missing_ok=True)
    if fab_text is not None:
        (pre / "pre.fab").write_text(fab_text, encoding="latin-1")
    # (a starting point only, up to 40 cycles of a large structure: with one thread it held up the slow suite for half an hour)
    threads = min(4, os.cpu_count() or 1)
    shelxl.run_finished(pre, "pre", flags=("-t%d" % threads,), mem=mem)
    return (pre / "pre.res").read_text(encoding="latin-1")


def compare_converged(ins_text, hkl_text, directory, cycles=10, cycles_before=40, basf_start=None, fab_text=None, mem="2g"):
    """compare.compare from SHELXL's converged structure of the input; `basf_start` replaces the BASF of that .res (a refined
    BASF of data that have no twin may be outside 0 to 1, where the check of the starting value stops the run)."""
    import re
    from takanawa.dev import compare, shelxl
    res = converged(ins_text, hkl_text, directory, cycles_before, fab_text, mem)
    if basf_start is not None:
        res = re.sub(r"^BASF.*$", "BASF " + basf_start, res, flags=re.M)
    start = shelxl.edited(res, drop={"ACTA"}, ls_cycles=cycles)
    return compare.compare(start, hkl_text, Path(directory) / "compare", name="cmp", mem=mem, fab_text=fab_text)


def failing_items(result):
    """The items outside the criteria of a comparison (the names of its rows), or ['<name>'] of a program that stopped."""
    return [row.item for row in result.failures]


def split_atom_input(cod, monkeypatch):
    """(.ins, .hkl) of the COD structure `cod` with its most anisotropic light atom split in two refined positions (PART 1 and 2, the
    occupancies FVAR 2 and 3, a guest of a sponge in small), no hydrogen atoms; the anomalous scattering of the deposit is kept
    (scripts/dev/probe_sump_split.py builds it for the SUMP comparisons with zero DISP, which a twin cannot have)."""
    import probe_sump_split as ps
    from takanawa.dev import shelxl
    root = Path(__file__).resolve().parents[2]
    with monkeypatch.context() as patched:
        patched.chdir(root)
        patched.setattr(shelxl, "with_disp", lambda text, disp: text)
        _, sump, hkl, _ = ps.build_inputs(cod, "axis")
    return sump, hkl


# ---- ABIN: a part of the structure in name.fab -----------------------------------------------------------------------------

def hkl_indices(hkl_text):
    """The distinct indices (h, k, l) of the lines of an HKLF 4 file, in file order, up to the line 0 0 0."""
    seen, out = set(), []
    for line in hkl_text.splitlines():
        if len(line) < 12:
            continue
        h = (int(line[0:4]), int(line[4:8]), int(line[8:12]))
        if h == (0, 0, 0):
            break
        if h not in seen:
            seen.add(h)
            out.append(h)
    return out


def fab_text(indices, factors, layout="3I5-2F10.2"):
    """name.fab: a line h k l A B for each index, and the line of zeros that ends the reading."""
    out = []
    for h, f in zip(indices, factors):
        if layout == "3I5-2F10.2":
            out.append("%5d%5d%5d%10.2f%10.2f" % (*h, f.real, f.imag))
        elif layout == "free":
            out.append("%d %d %d %.4f %.4f" % (*h, f.real, f.imag))
        else:
            raise ValueError(layout)
    out.append("    0    0    0      0.00      0.00")
    return "\n".join(out) + "\n"


def abin_input(res_text, hkl_text, omit="hydrogen", layout="3I5-2F10.2"):
    """(.ins with ABIN and without the atoms that are put in name.fab, name.fab text) for a structure: the atoms that `omit` selects
    (the hydrogen atoms, or a function of the atom of insfile) are taken out of the model, with the AFIX and HFIX that made them
    when they are the hydrogen atoms, and their structure factor A + iB (the scattering of the atoms as they are in the input, no
    anomalous scattering: what SQUEEZE writes is a density) is written for every index of the data.  The data stay as they are,
    so what the model has left and the .fab together are what the data were refined with."""
    import numpy as np
    from cctbx.array_family import flex
    from takanawa import fourier_data
    from takanawa.dev import shelxl
    from takanawa.shelx import lexer
    model = build.build(res_text)
    ins = model.ins
    if omit == "hydrogen":
        selected = [insfile._is_hydrogen(a) for a in ins.atoms]
    else:
        selected = [bool(omit(a)) for a in ins.atoms]
    xs = model.xray_structure.select(flex.bool(selected))
    for scatterer in xs.scatterers():
        scatterer.fp = 0.0
        scatterer.fdp = 0.0
    indices = hkl_indices(hkl_text)
    factors, _ = fourier_data.structure_factors(indices, xs.crystal_symmetry(), xs)
    names = {a.record.keyword for a, flag in zip(ins.atoms, selected) if flag}
    lines = []
    for r in lexer.lex(res_text):
        if r.kind in (lexer.ATOM, lexer.Q_PEAK) and r.keyword in names:
            continue
        if r.kind == lexer.INSTRUCTION and r.keyword in ("AFIX", "HFIX") and omit == "hydrogen":
            continue
        lines.extend(r.lines)
    # (HTAB of the deposit names hydrogen atoms that are no longer there: the CIF that shelxl writes then has an empty loop, which the
    # reading of the DISP it uses cannot take)
    text = shelxl.edited("\n".join(lines) + "\n", drop={"ACTA", "HTAB"}, add=["ABIN"])
    return text, fab_text(indices, np.asarray(factors), layout)


def abin_input_named(res_text, hkl_text, names, layout="3I5-2F10.2"):
    """(.ins with ABIN and without the atoms of these names, name.fab text): `abin_input` for atoms that are named, the AFIX and HFIX of
    the others stay (a riding group whose parent stays; the hydrogen atoms that HFIX makes are not in the atom list)."""
    import numpy as np
    from cctbx.array_family import flex
    from takanawa import fourier_data
    from takanawa.dev import shelxl
    from takanawa.shelx import lexer
    wanted = {name.upper() for name in names}
    model = build.build(res_text)
    selected = [scatterer.label.upper() in wanted for scatterer in model.xray_structure.scatterers()]
    assert sum(selected) == len(wanted), "atoms not found: %s" % sorted(wanted)
    xs = model.xray_structure.select(flex.bool(selected))
    for scatterer in xs.scatterers():
        scatterer.fp = 0.0
        scatterer.fdp = 0.0
    indices = hkl_indices(hkl_text)
    factors, _ = fourier_data.structure_factors(indices, xs.crystal_symmetry(), xs)
    lines = []
    for r in lexer.lex(res_text):
        if r.kind in (lexer.ATOM, lexer.Q_PEAK) and r.keyword.upper() in wanted:
            continue
        lines.extend(r.lines)
    text = shelxl.edited("\n".join(lines) + "\n", drop={"ACTA", "HTAB"}, add=["ABIN"])
    return text, fab_text(indices, np.asarray(factors), layout)


# ---- EXTI: data that have an extinction in them ----------------------------------------------------------------------------

def extinction_x_for(res_text, hkl_text, strongest=0.5):
    """The x of `extinguished_hkl` with which the strongest reflections (the 99.5th percentile of 0.001 Fo^2 lambda^3 / sin 2 theta) have
    the term of the multiplier q - 1 = `strongest` (m of Fo^2 about 0.8, an extinction that a crystal has): the Fo^2 of the deposits and
    of the made-up structures are on other scales, so x itself means little."""
    import numpy as np
    from cctbx import uctbx
    ins = insfile.read(res_text)
    cell = uctbx.unit_cell(ins.cell)
    terms = []
    for line in hkl_text.splitlines():
        if len(line) < 28:
            continue
        h = (int(line[0:4]), int(line[4:8]), int(line[8:12]))
        if h == (0, 0, 0):
            break
        terms.append(0.001 * max(float(line[12:20]), 0.0) * ins.wavelength ** 3 / cell.sin_two_theta(h, ins.wavelength))
    return strongest / float(np.percentile(terms, 99.5))


def extinguished_hkl(res_text, hkl_text, x):
    """The HKLF 4 data with the extinction of SHELXL put in: Fo^2 and sigma are multiplied by m = (1 + 0.001 x Fo^2 lambda^3 /
    sin 2 theta)^(-1/2) of each reflection (Fo^2 as if it were the intensity before the correction), so that EXTI refines to about
    x.  The structures of the deposits have little of it, and an extinction that is not there leaves EXTI at 0, where the weight
    and the derivative of the multiplier cannot differ between the programs."""
    import numpy as np
    from cctbx import uctbx
    ins = insfile.read(res_text)
    cell = uctbx.unit_cell(ins.cell)
    wavelength = ins.wavelength
    out = []
    for line in hkl_text.splitlines():
        if len(line) < 28:
            out.append(line)
            continue
        h = (int(line[0:4]), int(line[4:8]), int(line[8:12]))
        if h == (0, 0, 0):
            out.append(line)
            break
        fo, sigma = float(line[12:20]), float(line[20:28])
        two_theta = cell.sin_two_theta(h, wavelength)
        q = 1.0 + 0.001 * x * max(fo, 0.0) * wavelength ** 3 / two_theta
        m = q ** -0.5
        out.append(line[:12] + "%8.2f%8.2f" % (fo * m, sigma * m) + line[28:])
    return "\n".join(out) + "\n"
