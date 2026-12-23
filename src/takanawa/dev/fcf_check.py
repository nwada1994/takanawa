"""Compare takanawa's .fcf with shelxl's, on the same input (spec §2, §9.4).

Checked, as spec §2 says for the .fcf:
- the reflections: the same indices in the same order (and the same header values
  the header values of spec §9.4: title, list code, cell, F(000), maximum |F|, resolution, symmetry);
- Fc^2 within 0.05 sigma(Fo^2) of shelxl's (for LIST 6, Fc^2 is |F0|^2).  LIST 4
  is judged as it is; LIST 6 prints |F0| to 0.01, so its limit is 0.05 sigma plus
  the printing allowance 2 |F| 0.01 (spec §2, owner's decision);
- the phase within 1 degree (LIST 6), where |Fc| is not tiny (here |Fc| >= 1, a
  choice: spec §2 leaves 'tiny' open).  The phase difference is taken on the
  circle, shelxl's phases being in [0, 360).
- Fo^2 and sigma (LIST 4: Fo^2 and sigma as merged, divided by the scale factor and
  the extinction multiplier; LIST 6: Fo'^2 and sigma), each printed to 0.01: judged like
  Fc^2, 0.05 sigma plus the printed unit (D-35; a review of step 28b found that the
  LIST 4 columns had not been in the verdict).

Development tool: needs shelxl (dev.shelxl.run).  Run on a CIF:
    env/bin/python -m takanawa.dev.fcf_check tests/data/cod/1573263.cif
"""

from __future__ import annotations

import argparse
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from . import cifref, shelxl

TINY = 1.0                    # |Fc| below this: the phase is not compared
FC2_LIMIT = 0.05              # Fc^2 difference, in sigma(Fo^2)
PHASE_LIMIT = 1.0             # degrees
# shelxl and takanawa each print |F0| to 0.01 in LIST 6, so one printed unit of
# |F0| is 2 |F| 0.01 in Fc^2: the LIST 6 limit allows for it (docs/findings/fcf.md)
PRINT_F = 0.01
# LIST 4 and 6 print Fo^2 (Fo'^2) and sigma to 0.01: a difference of one printed unit is
# allowed on top of 0.05 sigma (D-35)
PRINT_LIST6 = 0.01


@dataclass
class Row:
    hkl: tuple
    values: dict              # fc2, fo2, sigma, fc, phase (those the list has)
    status: str = ""          # LIST 4: o (observed) or x (left out of the refinement for R_free)


@dataclass
class Fcf:
    list_code: int
    title: str
    cell: tuple
    f000: float
    f_calc_max: float
    d_high: float
    symmetry: list
    rows: list = field(default_factory=list)


def read(text):
    """A .fcf of LIST 4 or 6 as shelxl writes it (or takanawa)."""
    doc = Fcf(0, "", (), 0.0, 0.0, 0.0, [])
    cell = [None] * 6
    mode = None         # 'loop' after loop_, 'symop', 'tags' and 'rows' of the reflections
    for line in text.split("\n"):
        s = line.strip()
        if line.startswith("_shelx_title"):
            doc.title = line.split("'", 1)[1].rsplit("'", 1)[0][1:]
        elif s.startswith("_shelx_refln_list_code"):
            doc.list_code = int(s.split()[1])
        elif s.startswith("_shelx_F_calc_maximum"):
            doc.f_calc_max = float(s.split()[1])
        elif s.startswith("_exptl_crystal_F_000"):
            doc.f000 = float(s.split()[1])
        elif s.startswith("_reflns_d_resolution_high"):
            doc.d_high = float(s.split()[1])
        for i, tag in enumerate(("_cell_length_a", "_cell_length_b", "_cell_length_c",
                                 "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma")):
            if s.startswith(tag + " "):
                cell[i] = float(s.split()[1])
        if s == "loop_":
            mode = "loop"
            continue
        if mode == "loop" and s.startswith("_space_group_symop"):
            mode = "symop"
            continue
        if mode == "symop":
            if s.startswith("'"):
                doc.symmetry.append(s[1:-1])
                continue
            mode = None
        if mode == "loop" and s.startswith("_refln_"):
            mode = "tags"
            continue
        if mode == "tags":
            if s.startswith("_refln_"):
                continue
            mode = "rows"
        if mode == "rows" and s and not s.startswith("#"):
            if doc.list_code == 4 and len(line) >= 12:
                h = (int(line[0:4]), int(line[4:8]), int(line[8:12]))
                v = line[12:].split()
                doc.rows.append(Row(h, {"fc2": float(v[0]), "fo2": float(v[1]),
                                        "sigma": float(v[2])}, v[3] if len(v) > 3 else ""))
            elif doc.list_code == 6 and len(s.split()) == 7:
                p = s.split()
                h = tuple(int(x) for x in p[:3])
                doc.rows.append(Row(h, {"fo2": float(p[3]), "sigma": float(p[4]),
                                        "fc": float(p[5]), "phase": float(p[6])}))
    doc.cell = tuple(cell)
    return doc


def _circular(a, b):
    d = abs(a - b) % 360.0
    return min(d, 360.0 - d)


@dataclass
class Report:
    name: str
    header: list = field(default_factory=list)      # header values that differ
    same_reflections: bool = False
    n_rows: int = 0
    fc2_max: float = 0.0            # in sigma(Fo^2), as printed
    fc2_beyond_max: float = 0.0     # the same beyond the printing allowance
    fc2_over: int = 0               # rows with |dFc^2| >= 0.05 sigma beyond the allowance
    fo2_beyond_max: float = 0.0     # |dFo^2| / sigma beyond the printed unit (LIST 4 and 6)
    fo2_over: int = 0
    sigma_beyond_max: float = 0.0   # |dsigma| / sigma beyond the printed unit (LIST 4 and 6)
    sigma_over: int = 0
    phase_max: float | None = None
    phase_over: int = 0             # rows with a phase difference >= 1 degree
    phase_tiny: int = 0             # rows not compared (|Fc| < 1)
    fo2_max: float = 0.0            # |dFo^2| / sigma, for information
    status_over: int = 0            # rows whose status flag (LIST 4) is not shelxl's
    worst: list = field(default_factory=list)

    @property
    def ok(self):
        return self.same_reflections and not self.header and self.fc2_over == 0 \
            and self.phase_over == 0 and self.fo2_over == 0 and self.sigma_over == 0 and self.status_over == 0


def tie_sorted(doc):
    """`doc` with each run of consecutive rows that have the same index put in the order of their Fo^2 and sigma (LIST 4).  A general
    twin's measurements whose first component is absent are written under the index of a component, and two of them can have the same
    index in one block of rows; shelxl's order of such rows was not found (docs/findings/twin.md, 0.4.0)."""
    rows, run = [], []
    for row in doc.rows + [None]:
        if row is not None and run and row.hkl == run[0].hkl:
            run.append(row)
            continue
        rows += sorted(run, key=lambda r: (r.values["fo2"], r.values["sigma"]))
        run = [] if row is None else [row]
    doc.rows = rows
    return doc


def compare(shelxl_text, takanawa_text, name="case", ties=False):
    """`ties`: the rows of a run that have the same index may be in any order (`tie_sorted`)."""
    a, b = read(shelxl_text), read(takanawa_text)
    if ties:
        a, b = tie_sorted(a), tie_sorted(b)
    rep = Report(name)
    if a.title != b.title:
        rep.header.append("title %r / %r" % (a.title, b.title))
    if a.list_code != b.list_code:
        rep.header.append("list code %s / %s" % (a.list_code, b.list_code))
    if a.symmetry != b.symmetry:
        rep.header.append("symmetry")
    if a.f000 != b.f000:
        rep.header.append("F(000) %s / %s" % (a.f000, b.f000))
    if abs(a.f_calc_max - b.f_calc_max) > 0.0101:
        rep.header.append("F_calc maximum %s / %s" % (a.f_calc_max, b.f_calc_max))
    if abs(a.d_high - b.d_high) > 0.00005:
        rep.header.append("resolution %s / %s" % (a.d_high, b.d_high))
    if any(x is None or y is None or abs(x - y) > (0.00005 if i < 3 else 0.0005)
           for i, (x, y) in enumerate(zip(a.cell, b.cell))):
        rep.header.append("cell %s / %s" % (a.cell, b.cell))
    rep.same_reflections = [r.hkl for r in a.rows] == [r.hkl for r in b.rows]
    rep.n_rows = len(a.rows)
    if rep.same_reflections:
        # the same indices in the same order: the rows are matched by position (HKLF 5 data have a row for each
        # measurement, so an index may be in the file more than once)
        pairs = list(zip(a.rows, b.rows))
    else:
        other = {r.hkl: r for r in b.rows}
        pairs = [(r, other[r.hkl]) for r in a.rows if r.hkl in other]
    for r, t in pairs:
        sigma = r.values["sigma"]
        if r.status != t.status:
            rep.status_over += 1
        if a.list_code == 4:
            dfc = abs(t.values["fc2"] - r.values["fc2"])
            allowance = 0.0                         # LIST 4: 0.05 sigma as it is
        else:
            fs, ft = abs(r.values["fc"]), abs(t.values["fc"])
            dfc = abs(ft * ft - fs * fs)
            allowance = 2 * max(fs, ft) * PRINT_F   # each |F0| is off by PRINT_F / 2
        ratio = dfc / sigma if sigma > 0 else 0.0
        beyond = max(0.0, dfc - allowance) / sigma if sigma > 0 else 0.0
        rep.fc2_max = max(rep.fc2_max, ratio)
        rep.fc2_beyond_max = max(rep.fc2_beyond_max, beyond)
        if beyond >= FC2_LIMIT:
            rep.fc2_over += 1
            if len(rep.worst) < 3:
                rep.worst.append((r.hkl, round(beyond, 3)))
        rep.fo2_max = max(rep.fo2_max, abs(t.values["fo2"] - r.values["fo2"]) / sigma
                          if sigma > 0 else 0.0)
        if sigma > 0:
            # LIST 4 and 6 give Fo^2 (Fo'^2) and sigma, each printed to 0.01 (D-35): judged
            # like Fc^2, 0.05 sigma plus the printed unit (the difference of two values)
            fo_beyond = max(0.0, abs(t.values["fo2"] - r.values["fo2"]) - PRINT_LIST6) / sigma
            rep.fo2_beyond_max = max(rep.fo2_beyond_max, fo_beyond)
            if fo_beyond >= FC2_LIMIT:
                rep.fo2_over += 1
            sig_beyond = max(0.0, abs(t.values["sigma"] - sigma) - PRINT_LIST6) / sigma
            rep.sigma_beyond_max = max(rep.sigma_beyond_max, sig_beyond)
            if sig_beyond >= FC2_LIMIT:
                rep.sigma_over += 1
        if a.list_code == 6:
            if r.values["fc"] < TINY:
                rep.phase_tiny += 1
            else:
                dp = _circular(t.values["phase"], r.values["phase"])
                rep.phase_max = dp if rep.phase_max is None else max(rep.phase_max, dp)
                if dp >= PHASE_LIMIT:
                    rep.phase_over += 1
    return rep


def format_report(rep):
    lines = ["## %s" % rep.name,
             "- reflections in the same order: %s (%d rows); header differences: %s"
             % (rep.same_reflections, rep.n_rows, rep.header or "none"),
             "- Fc^2 within 0.05 sigma(Fo^2) (LIST 6: plus the printing allowance 2|F|*0.01): "
             "max %.3f sigma, %d rows out (without the allowance: max %.3f sigma)"
             % (rep.fc2_beyond_max, rep.fc2_over, rep.fc2_max),
             "- phase within 1 degree: max %s, %d rows out, %d tiny rows not compared"
             % ("-" if rep.phase_max is None else "%.3f" % rep.phase_max, rep.phase_over,
                rep.phase_tiny),
             "- Fo^2 (before the printed unit is allowed): max %.3f sigma" % rep.fo2_max]
    lines.append("- Fo^2 and sigma beyond the printed unit (LIST 4 and 6): Fo^2 max %.3f sigma, "
                 "%d rows out; sigma max %.3f sigma, %d rows out"
                 % (rep.fo2_beyond_max, rep.fo2_over, rep.sigma_beyond_max, rep.sigma_over))
    if rep.status_over:
        lines.append("- %d rows with a status flag that is not shelxl's" % rep.status_over)
    if rep.worst:
        lines.append("- largest Fc^2 differences: %s" % rep.worst)
    return "\n".join(lines) + "\n"


def main(argv=None):
    from .listing_check import run_both
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cif", type=Path)
    parser.add_argument("--cycles", type=int, default=10)
    args = parser.parse_args(argv)
    d = cifref.read_deposit(args.cif)
    ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=args.cycles)
    with tempfile.TemporaryDirectory(prefix="fcf_") as tmp:
        out = run_both(ins, d.hkl_text, tmp, args.cif.stem)
        rep = compare(out["shelxl_fcf"], out["takanawa_fcf"], args.cif.stem)
    print(format_report(rep))
    return 0 if rep.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
