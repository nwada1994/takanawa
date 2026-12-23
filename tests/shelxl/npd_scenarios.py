"""Inputs that make non-positive definite (NPD) and runaway temperature factors on real
structures, and the means to run shelxl and takanawa on them and read what each says about
them (docs/findings/npd.md).  Used by test_npd_cod.py; the structures are the COD ones in
tests/data/cod.

odd_u() puts odd U (negative principal values, U beyond the bounds) on a share of the atoms;
shifts_off() switches the shifts off with DAMP, so that one cycle shows what the programs do to
the U alone, whatever the path of a refinement.  swap_element(), add_atoms(), empty_site() and
split_atom() make the wrong models of a structure under construction: an element wrong, an atom
where there is no electron density, an atom split in two without need.
"""

from __future__ import annotations

import io
import re
from pathlib import Path

import numpy as np
from cctbx import adptbx

from takanawa import job, listing
from takanawa.dev import cifref, shelxl
from takanawa.shelx import build, insfile, write_res

DATA = Path(__file__).parents[1] / "data" / "cod"

# commands that only write output (shelxl and takanawa both ignore them here)
OUTPUT_ONLY = {"ACTA", "BOND", "CONF", "HTAB", "RTAB", "MPLA", "WPDB", "LIST", "FMAP", "PLAN", "SIZE"}


def base(cif_id, ls_cycles=1):
    """(.ins, .hkl) of a COD structure: the output-only commands dropped, L.S. as given, and
    f' = f'' = 0 for every element so that both programs use the same values and no extra run
    of shelxl is needed to learn them."""
    deposit = cifref.read_deposit(DATA / (cif_id + ".cif"))
    ins = shelxl.edited(deposit.res_text, drop=OUTPUT_ONLY, ls_cycles=ls_cycles)
    elements = insfile.read(ins).sfac
    return shelxl.with_disp(ins, {el: (0.0, 0.0) for el in elements}), deposit.hkl_text


def with_cycles(ins, n):
    return shelxl.edited(ins, ls_cycles=n)


def shifts_off(ins, n):
    """L.S. n with the shifts limited to 1e-9 times their standard uncertainty."""
    out = []
    for line in shelxl.edited(ins, drop={"DAMP"}, ls_cycles=n).split("\n"):
        out.append(line)
        if line.upper().startswith("L.S."):
            # shelxl's default damp (the diagonal times 1 + 0.7/1000); the limit stops the
            # shifts.  Much less damping lets a nearly singular direction of takanawa's
            # normal matrix move a U by 1e-5 (docs/findings/damp.md §7).
            out.append("DAMP 0.7 0.000000001")
    return "\n".join(out)


# --- odd U on a share of the atoms (U in the principal axes of a random orientation)

ANISO = {
    "neg1": (0.03, 0.02, -0.01), "neg2": (0.02, -0.02, -0.03), "allneg": (-0.05, -0.04, -0.03),
    "big": (2.7, 0.5, 0.05), "bigneg": (3.0, 0.1, -0.7), "mild": (0.05, 0.03, -0.0004),
    "huge": (3.5, 3.1, 2.4), "ok": None,
}
ISO = {"neg": -0.3, "tiny": -0.0005, "big": 2.5, "mid": 1.2, "ok": None}
# beyond what an .ins can hold: a U of 5 or more is a code for a fixed or a free-variable value,
# and an isotropic U from -5 to -0.5 is one for a riding U
ANISO_EXTREME = {"vneg": (-1.0, -2.0, -3.0), "vneg1": (0.05, 0.03, -2.0), "huge2": (4.5, 4.0, 3.5),
                 "bigsph": (-0.6, -0.6, -0.6), "mix": (4.0, 0.0, -1.5)}
ISO_EXTREME = {"vneg": -0.45, "mid": -0.2, "huge": 4.5}


def odd_u(ins, seed, fraction=0.8, extreme=False):
    """(the .ins with odd U on a share of the atoms that no riding U follows, symmetrised to the
    site; the (atom, kind) list).  The U of an atom that a riding U follows is only made
    non-positive if that leaves its Ueq positive, so that shelxl does not stop."""
    aniso, iso = (ANISO_EXTREME, ISO_EXTREME) if extreme else (ANISO, ISO)
    rng = np.random.default_rng(seed)
    model = build.build(ins)
    xs = model.xray_structure
    unit_cell = xs.unit_cell()
    sites = xs.site_symmetry_table()
    pivots = {c.u_eq_scatterer_idx for c in model.constraints if hasattr(c, "u_eq_scatterer_idx")}
    changed = []
    for i, (scatterer, atom) in enumerate(zip(xs.scatterers(), model.ins.atoms)):
        if atom.element.upper() in ("H", "D") or atom.riding_u_factor is not None:
            continue
        if rng.random() > fraction:
            continue
        if scatterer.flags.use_u_aniso():
            kind = str(rng.choice(list(aniso)))
            values = aniso[kind]
            if values is None or (i in pivots and sum(values) <= 0):
                continue
            q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            m = q @ np.diag(values) @ q.T
            star = adptbx.u_cart_as_u_star(
                unit_cell, (m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[0, 2], m[1, 2]))
            symmetry = sites.get(i)
            if symmetry is not None and not symmetry.is_point_group_1():
                star = symmetry.average_u_star(star)
            scatterer.u_star = star
        else:
            kind = str(rng.choice(list(iso)))
            value = iso[kind]
            if value is None or (i in pivots and value < 0):
                continue
            scatterer.u_iso = value
        changed.append((atom.label, kind))
    return write_res.write(model.ins, xs, list(model.ins.fvar), None, None), changed


# --- wrong models

def swap_element(ins, old, new):
    """The SFAC entry `old` is now the element `new` (f' = f'' = 0)."""
    out = []
    for line in ins.split("\n"):
        words = line.split()
        if words[:1] and words[0].upper() == "SFAC":
            line = " ".join(new if w.upper() == old.upper() else w for w in words)
        elif words[:1] and words[0].upper() == "DISP" and words[1].lstrip("$").upper() == old.upper():
            line = "DISP $%s 0 0 0" % new
        out.append(line)
    return "\n".join(out)


def empty_site(ins, seed=1, tries=4000):
    """(fractional position, its distance in Angstrom from the nearest atom) of a place far from
    all atoms, symmetry equivalents and lattice translations included."""
    xs = build.build(ins).xray_structure
    unit_cell = xs.unit_cell()
    fractional = np.array(list(xs.expand_to_p1().sites_frac())) % 1.0
    shifts = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]
    around = np.array([unit_cell.orthogonalize(tuple(f + np.array(s)))
                       for f in fractional for s in shifts])
    rng = np.random.default_rng(seed)
    best, best_distance = None, 0.0
    for _ in range(tries):
        f = rng.random(3)
        c = np.array(unit_cell.orthogonalize(tuple(f)))
        d = float(np.sqrt(((around - c) ** 2).sum(1)).min())
        if d > best_distance:
            best, best_distance = f, d
    return best, best_distance


def add_atoms(ins, lines):
    """The atom lines before HKLF, after an AFIX 0 and a PART 0."""
    out, done = [], False
    for line in ins.split("\n"):
        if not done and line.upper().startswith("HKLF"):
            out.extend(["AFIX 0", "PART 0"] + lines)
            done = True
        out.append(line)
    return "\n".join(out)


def position(f):
    return "%.6f %.6f %.6f" % tuple(f)


def split_atom(ins, label, shift=0.5, free_variable=0.5):
    """PART 1 and PART 2 copies of the atom `label` (sof 21 and -21 of a new free variable, or both
    10.5 when `free_variable` is None: a fixed 0.5 each, which no cycle can take below 0), the
    second moved by `shift` Angstrom along a.  The atom must carry no riding hydrogen."""
    model = build.build(ins)
    a = model.xray_structure.unit_cell().parameters()[0]
    n = len(model.ins.fvar) + 1
    sof_1, sof_2 = ("%d.0" % (10 * n + 1), "-%d.0" % (10 * n + 1)) if free_variable is not None \
        else ("10.5", "10.5")
    lines = ins.split("\n")
    out, i, done = [], 0, False
    while i < len(lines):
        words = lines[i].split()
        if words and words[0].upper() == label.upper() and not done:
            block = [lines[i]]
            while block[-1].rstrip().endswith("="):
                i += 1
                block.append(lines[i])
            words = block[0].split()
            x = [float(v) for v in words[2:5]]

            def copy(name, sof, site):
                head = "%s %s %.6f %.6f %.6f %s %s" % (name, words[1], *site, sof,
                                                       " ".join(words[6:]))
                return [head] + block[1:]
            out += ["PART 1"] + copy(words[0], sof_1, x)
            out += ["PART 2"] + copy(words[0] + "Q", sof_2, [x[0] + shift / a, x[1], x[2]])
            out += ["PART 0"]
            done = True
        else:
            out.append(lines[i])
        i += 1
    assert done, label
    if free_variable is not None:
        last = max(k for k, line in enumerate(out)
                   if line.split()[:1] and line.split()[0].upper() == "FVAR")
        out[last] += " %.4f" % free_variable
    return "\n".join(out)


def optimal_osf(ins, hkl, directory):
    """The overall scale factor (FVAR 1) of takanawa's least-squares scale for the model of the
    .ins, so that a first cycle does not start from a scale far from it."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "o.ins").write_text(with_cycles(ins, 0), encoding="latin-1")
    (directory / "o.hkl").write_text(hkl, encoding="latin-1")
    refinement = job.refine_files(directory / "o.ins", n_cycles=0).refinement
    return refinement.evaluate().scale ** 0.5


def with_osf(ins, osf):
    out, done = [], False
    for line in ins.split("\n"):
        if not done and line.upper().startswith("FVAR"):
            words = line.split()
            words[1] = "%.6f" % osf
            line, done = " ".join(words), True
        out.append(line)
    return "\n".join(out)


# --- running and reading

def run_both(ins, hkl, directory, name="t", old_fcf=None, shelxl_may_stop=False):
    """{'shelxl': (stdout, lst, res), 'takanawa': (...)} of one run each, shelxl with -t1.
    old_fcf: the text of a name.fcf that is there before the run (it is not there otherwise).
    ShelxlStopped if shelxl does not go through, unless `shelxl_may_stop`."""
    directory = Path(directory)
    result = {}
    for program in ("shelxl", "takanawa"):
        d = directory / program
        d.mkdir(parents=True, exist_ok=True)
        for suffix in (".res", ".lst", ".fcf"):
            (d / (name + suffix)).unlink(missing_ok=True)
        (d / (name + ".ins")).write_text(ins, encoding="latin-1")
        (d / (name + ".hkl")).write_text(hkl, encoding="latin-1")
        if old_fcf is not None:
            (d / (name + ".fcf")).write_text(old_fcf, encoding="latin-1")
        if program == "shelxl":
            process = shelxl.run(d, name, flags=("-t1",), mem="2g")
            stdout = process.stdout
        else:
            stream = io.StringIO()
            job.run(str(d / name), stream=stream)
            stdout = stream.getvalue()
        files = [(d / (name + suffix)) for suffix in (".lst", ".res")]
        lst, res = (f.read_text(encoding="latin-1") if f.exists() else "" for f in files)
        if program == "shelxl" and not shelxl_may_stop:
            shelxl.require_finished(lst, "shelxl on %s" % name, process)
        result[program] = (stdout, lst, res)
    return result


# the table of shelxl ('may be split into ...') and takanawa's own ('elongated, ...')
TABLE_HEADERS = ("Principal mean square atomic displacements U", listing.principal_header().strip())
TABLE_ROW = re.compile(r"^\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(\S+)\s*"
                       r"(\*\* NON POSITIVE DEFINITE \*\*)?\s*(may be split into.*|elongated.*)?$")
SUMMARY = re.compile(r"^.*atoms may be split and.*$", re.M)


def principal_table(lst):
    """{atom: ((three principal values), is NPD)} from the table of principal mean square
    displacements of a .lst."""
    starts = [i for i in (lst.find(header) for header in TABLE_HEADERS) if i >= 0]
    rows = {}
    if not starts:
        return rows
    start = min(starts)
    for line in lst[start:].splitlines()[1:]:
        if "atoms may be split and" in line:
            break
        m = TABLE_ROW.match(line)
        if m:
            assert m.group(4) not in rows, "an atom listed twice: " + m.group(4)
            rows[m.group(4)] = ((float(m.group(1)), float(m.group(2)), float(m.group(3))),
                                bool(m.group(5)))
    return rows


def npd_atoms(lst):
    return sorted(atom for atom, (_, npd) in principal_table(lst).items() if npd)


def summary_line(text):
    lines = SUMMARY.findall(text)
    return lines[-1].strip() if lines else None


def errors(stdout):
    """The ' ** ... ** ' lines of shelxl or takanawa that are errors: not the count of NPD
    atoms, nor the advice about extinction, nor what shelxl says about the absolute structure
    (takanawa does not give the Flack parameter yet)."""
    return [line for line in stdout.splitlines()
            if line.startswith(" **") and not any(
                word in line for word in ("Warning", "Extinction", "Absolute structure",
                                          "inversion twin"))]


def res_u(res):
    """{(atom, part): the written U (U11 U22 U33 U23 U13 U12, or U)} of a .res.  The key has
    the PART (and the residue number is in the name), so that two atoms of one name in
    different parts are two entries, and none is lost.  apply_shared=False reads each atom's own
    line: with the default, a later atom of an EADP group would show the first atom's U and its
    own line would not be compared."""
    atoms = insfile.read(res, apply_shared=False).atoms
    table = {(atom.label, atom.part): [c.written for c in atom.u] for atom in atoms}
    assert len(table) == len(atoms), "two atoms of one name, part and residue"
    return table
