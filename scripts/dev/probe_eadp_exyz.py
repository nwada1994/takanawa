"""Observe SHELXL on EADP and EXYZ with small made-up inputs (step 21).

Run from the worktree root with PYTHONPATH=src and the main checkout's Python:

    PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_eadp_exyz.py <group> [case ...]

Every run is one shelxl at a time (takanawa.dev.shelxl.run takes a lock file),
-t1 and a 2g VM.  Inputs, outputs and a one-screen summary go to
out/eadp-exyz/obs/<group>/<case>/ (not in git).  Nothing here looks inside the
shelxl binary: only the files it writes are read.
"""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "shelxl"))
sys.path.insert(0, str(ROOT / "scripts" / "dev"))

from takanawa.dev import shelxl            # noqa: E402
import probe_restraints_survey as survey    # noqa: E402

OUT = ROOT / "out" / "eadp-exyz" / "obs"
TINY = "DAMP 0.7 0.000000001"       # the shifts are scaled down to ~0: the start values show


def micro(extra_header=(), fvar=".8", u_lines=None):
    """The six-carbon P-1 input of the earlier probes with distinct Uij, as text."""
    text = survey.micro().replace("FVAR .8", "FVAR " + fvar)
    if extra_header:
        text = text.replace("FVAR " + fvar, "\n".join([*extra_header, "FVAR " + fvar]))
    return text


def with_line(text, line, before="C1 1 "):
    """Insert an instruction line before the first atom line starting with `before`."""
    return text.replace(before, line + "\n" + before, 1)


def atom_blocks(text):
    """(header lines, {name: its atom lines}, trailer lines) of a micro-like input."""
    lines = text.split("\n")
    first = next(i for i, l in enumerate(lines) if re.match(r"C\d+ 1 ", l))
    last = next(i for i, l in enumerate(lines) if l.startswith("HKLF"))
    blocks, body, i = {}, lines[first:last], 0
    while i < len(body):
        name = body[i].split()[0]
        j = i + 1
        while body[j - 1].rstrip().endswith("="):
            j += 1
        blocks[name] = body[i:j]
        i = j
    return lines[:first], blocks, lines[last:]


def reordered(text, names):
    """The atoms in the order `names` (the others keep their place after them)."""
    head, blocks, tail = atom_blocks(text)
    rest = [n for n in blocks if n not in names]
    return "\n".join(head + [l for n in [*names, *rest] for l in blocks[n]] + tail)


def isotropic(text, names=None, base=0.03, step=0.004):
    """The atoms (default all) with an isotropic U, distinct per atom."""
    head, blocks, tail = atom_blocks(text)
    out = []
    for k, (name, block) in enumerate(blocks.items()):
        if names is not None and name not in names:
            out += block
            continue
        words = block[0].split()
        out.append(" ".join(words[:6]) + " %.6f" % (base + step * k))
    return "\n".join(head + out + tail)


def hkl_for(text, d_min=1.0, seed=14):
    return survey.probe.hkl_text(text, d_min=d_min, seed=seed)


def run_case(group, name, ins, hkl, reuse=True):
    directory = OUT / group / name
    directory.mkdir(parents=True, exist_ok=True)
    stamp = directory / "t.ins"
    if (reuse and stamp.exists() and stamp.read_text(encoding="latin-1") == ins
            and (directory / "stdout.txt").exists() and (directory / "t.hkl").exists()
            and (directory / "t.hkl").read_text(encoding="latin-1") == hkl):
        return directory
    stamp.write_text(ins, encoding="latin-1")
    (directory / "t.hkl").write_text(hkl, encoding="latin-1")
    for suffix in ("lst", "res", "fcf"):
        (directory / ("t." + suffix)).unlink(missing_ok=True)
    import signal
    import subprocess
    env = dict(os.environ, SHELXL_MEM="2g")
    with shelxl._lock():
        process = subprocess.Popen([shelxl.find(), "t", "-t1"], cwd=directory.resolve(), env=env,
                                   stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, start_new_session=True)
        try:
            out, _ = process.communicate(timeout=120)
            (directory / "stdout.txt").write_text(out)
        except subprocess.TimeoutExpired:
            # SHELXL does not come back (an endless loop): stop its container with the group
            os.killpg(process.pid, signal.SIGKILL)
            subprocess.run(["pkill", "-f", "container run.*%s" % directory.resolve()])
            process.communicate()
            (directory / "stdout.txt").write_text("TIMEOUT after 120 s\n")
    return directory


def summarize(directory, atoms=True):
    """Short text: errors, parameter count, GooF, .res atoms and the .lst atom table."""
    lst_path, res_path = directory / "t.lst", directory / "t.res"
    lst = lst_path.read_text(encoding="latin-1") if lst_path.exists() else ""
    res = res_path.read_text(encoding="latin-1") if res_path.exists() else ""
    parsed = shelxl.read_listing(lst)
    lines = ["== %s" % directory.name]
    if parsed.errors:
        lines.append("errors: %s" % parsed.errors)
    out = (directory / "stdout.txt").read_text() if (directory / "stdout.txt").exists() else ""
    stars = [l.strip() for l in out.splitlines() if "**" in l]
    if stars:
        lines.append("stdout: %s" % stars[:4])
    count = re.findall(r"(\d+) parameters refined using\s+(\d+) restraints", res)
    lines.append("res: %s  lst params: %s  goof %s rgoof %s wr2 %s r1 %s"
                 % (count, parsed.n_parameters, parsed.goof, parsed.restrained_goof,
                    parsed.wr2, parsed.r1_all))
    if parsed.parameters:
        lines.append("shifts: " + "; ".join("%s=%.5f(%.5f)" % (k, v[0], v[1])
                                          for k, v in parsed.parameters.items()))
    if atoms:
        for entry in parsed.atoms:
            lines.append("  %-6s %s" % (entry.name, " ".join("%8.5f" % v for v in entry.values)))
            if any(s is not None for s in entry.su):
                lines.append("  %-6s %s" % ("su", " ".join(
                    "%8.5f" % s if s is not None else "        " for s in entry.su)))
    return "\n".join(lines)


def main():
    group = sys.argv[1]
    cases = globals()["cases_" + group]()
    names = sys.argv[2:] or list(cases)
    base_hkl = None
    for name in names:
        ins, hkl_source = cases[name]
        hkl = hkl_for(hkl_source if hkl_source else survey.micro(), seed=3 if hkl_source else 14)
        d = run_case(group, name, ins, hkl)
        text = summarize(d)
        (d / "summary.txt").write_text(text + "\n")
        print(text, flush=True)


def cases_order():
    """Which atom's U goes to all: 2 and 3 atoms, command order against file order."""
    base = micro().replace("L.S. 1", "L.S. 1\n" + TINY)
    out = {"none": (base, None)}
    for name, command in {
        "c1c2": "EADP C1 C2", "c2c1": "EADP C2 C1",
        "c1c2c3": "EADP C1 C2 C3", "c3c2c1": "EADP C3 C2 C1",
        "c2c3c1": "EADP C2 C3 C1", "c2c1c3": "EADP C2 C1 C3",
        "c3c1c2": "EADP C3 C1 C2",
        "c4c2": "EADP C4 C2", "c2c4": "EADP C2 C4",
    }.items():
        out[name] = (with_line(base, command), None)
    return out


def cases_order2():
    """File order against name order, isotropic atoms, atoms in other PARTs."""
    base = micro().replace("L.S. 1", "L.S. 1\n" + TINY)
    shuffled = reordered(base, ["C3", "C1", "C2"])
    iso = isotropic(base)
    out = {}
    for name, command in {"s_c1c2c3": "EADP C1 C2 C3", "s_c3c1c2": "EADP C3 C1 C2",
                          "s_c2c3": "EADP C2 C3"}.items():
        out[name] = (with_line(shuffled, command, "C3 1 "), None)
    for name, command in {"i_c1c2": "EADP C1 C2", "i_c2c1": "EADP C2 C1",
                          "i_c1c2c3": "EADP C1 C2 C3", "i_c3c2c1": "EADP C3 C2 C1",
                          "i_c4c2": "EADP C4 C2"}.items():
        out[name] = (with_line(iso, command), None)
    isos = reordered(isotropic(base), ["C3", "C1", "C2"])
    out["is_c1c2c3"] = (with_line(isos, "EADP C1 C2 C3", "C3 1 "), None)
    out["is_c3c1c2"] = (with_line(isos, "EADP C3 C1 C2", "C3 1 "), None)
    return out


def residues(base):
    """C1-C3 in residue 1 and C4-C6 in residue 2, named C1-C3 again (class LIG)."""
    return (base.replace("C1 1 ", "RESI 1 LIG\nC1 1 ").replace("C4 1 ", "RESI 2 LIG\nC1 1 ")
            .replace("C5 1 ", "C2 1 ").replace("C6 1 ", "C3 1 "))


def parts(base):
    """C2 in PART 1 and PART 2 (two sites, the second at another place), C3 in PART 0 again."""
    return (base.replace("C2 1 ", "PART 1\nC2 1 ")
            .replace("C3 1 ", "PART 2\nC2 1 0.25 0.2 0.15 11 0.021 0.022 0.023 0.001 0.0015 -0.001\nPART 0\nC3 1 "))


def cases_names():
    """Name resolution: overlapping lists, duplicates, ranges, residues, PART, positions."""
    base = micro().replace("L.S. 1", "L.S. 1\n" + TINY)
    out = {}
    for name, lines in {
        "two_disjoint": ["EADP C1 C2", "EADP C3 C4"],
        "two_chain": ["EADP C1 C2", "EADP C2 C3"],
        "two_chain_rev": ["EADP C2 C3", "EADP C1 C2"],
        "two_chain_late": ["EADP C3 C4", "EADP C1 C3"],
        "dup_in_list": ["EADP C1 C1"],
        "dup_in_list2": ["EADP C1 C2 C1"],
        "same_twice": ["EADP C1 C2", "EADP C1 C2"],
        "single": ["EADP C1"],
        "range": ["EADP C1 > C3"],
        "range_back": ["EADP C3 < C1"],
        "range_mixed": ["EADP C1 > C3 C5"],
        "empty": ["EADP"],
        "missing": ["EADP C1 ZZ"],
        "lower": ["eadp c1 c2"],
        "suffix": ["EADP_1 C1 C2"],
        "number": ["EADP 0.1 C1 C2"],
    }.items():
        out[name] = (with_line(base, "\n".join(lines)), None)
    # the instruction after the atoms, between them, and after C3 only
    out["after_atoms"] = (base.replace("HKLF", "EADP C1 C2\nHKLF"), None)
    out["between"] = (with_line(base, "EADP C1 C2", "C3 1 "), None)
    out["between_early"] = (with_line(base, "EADP C2 C3", "C3 1 "), None)
    res = residues(base)
    for name, line in {
        "res_num": "EADP_1 C1 C2", "res_num2": "EADP_2 C1 C2", "res_cls": "EADP_LIG C1 C2",
        "res_star": "EADP_* C1 C2", "res_atoms": "EADP C1_1 C1_2", "res_atoms2": "EADP C1_2 C1_1",
        "res_none": "EADP C1 C2", "res_range": "EADP C1_1 > C3_1",
    }.items():
        out[name] = (with_line(res, line), None)
    prt = parts(base)
    for name, line in {
        "part_name": "EADP C1 C2", "part_name_c3": "EADP C2 C3", "part_a": "EADP C1 C2^a",
        "part_b": "EADP C1 C2^b", "part_both": "EADP C1 C2^a C2^b",
    }.items():
        out[name] = (with_line(prt, line), None)
    return out


def cases_parts():
    """EADP over names that occur in more than one PART."""
    base = micro().replace("L.S. 1", "L.S. 1\n" + TINY)
    prt = parts(base).replace("UNIT 12", "UNIT 14")
    out = {"p_base": (prt, None)}
    for name, line in {
        "p_c1c2": "EADP C1 C2", "p_c2c3": "EADP C2 C3", "p_c2a": "EADP C1 C2^a",
        "p_c2b": "EADP C1 C2^b", "p_c2ab": "EADP C1 C2^a C2^b", "p_c3c2": "EADP C3 C2",
        "p_c1c2_only": "EADP C2",
    }.items():
        out[name] = (with_line(prt, line), None)
    return out


def cases_mixed():
    """Isotropic with anisotropic atoms."""
    base = micro().replace("L.S. 1", "L.S. 1\n" + TINY)
    iso2 = isotropic(base, names=["C2"])
    iso1 = isotropic(base, names=["C1"])
    out = {"mix_c1c2": (with_line(iso2, "EADP C1 C2"), None),
           "mix_c2c1": (with_line(iso2, "EADP C2 C1"), None),
           "mix_iso_first": (with_line(iso1, "EADP C1 C2"), None),
           "mix_three": (with_line(isotropic(base, names=["C3"]), "EADP C1 C2 C3"), None),
           "mix_range": (with_line(isotropic(base, names=["C3"]), "EADP C1 > C4"), None)}
    return out


def coded_atom(text, name, u11=None, u22=None, iso=None):
    """Replace U11 (and U22) of the atom `name` by the given codes, or the iso U by `iso`."""
    head, blocks, tail = atom_blocks(text)
    block = blocks[name]
    words = block[0].split()
    if iso is not None:
        block = [" ".join(words[:6]) + " " + iso]
    else:
        if u11 is not None:
            words[6] = u11
        if u22 is not None:
            words[7] = u22
        block = [" ".join(words)] + block[1:]
    blocks[name] = block
    return "\n".join(head + [l for b in blocks.values() for l in b] + tail)


def cases_coded():
    """EADP with U written as a free-variable code or as a partly fixed Uij (step 20-1)."""
    base = micro(fvar=".8 .04 .08").replace("L.S. 1", "L.S. 1\n" + TINY)
    out = {}
    first = coded_atom(base, "C1", u11="21.0")
    second = coded_atom(base, "C2", u11="21.0")
    both = coded_atom(first, "C2", u11="21.0")
    both2 = coded_atom(first, "C2", u11="31.0")
    fixed1 = coded_atom(base, "C1", u11="10.025")
    fixed2 = coded_atom(base, "C2", u11="10.025")
    fixed_both = coded_atom(fixed1, "C2", u11="10.025")
    fixed_diff = coded_atom(fixed1, "C2", u11="10.035")
    mixed = coded_atom(first, "C2", u11="10.025")
    out["c_ref"] = (first, None)                      # no EADP: reference
    out["c_first"] = (with_line(first, "EADP C1 C2"), None)
    out["c_second"] = (with_line(second, "EADP C1 C2"), None)
    out["c_second_rev"] = (with_line(second, "EADP C2 C1"), None)
    out["c_both"] = (with_line(both, "EADP C1 C2"), None)
    out["c_both2"] = (with_line(both2, "EADP C1 C2"), None)
    out["c_fixed_first"] = (with_line(fixed1, "EADP C1 C2"), None)
    out["c_fixed_second"] = (with_line(fixed2, "EADP C1 C2"), None)
    out["c_fixed_both"] = (with_line(fixed_both, "EADP C1 C2"), None)
    out["c_fixed_diff"] = (with_line(fixed_diff, "EADP C1 C2"), None)
    out["c_fv_fixed"] = (with_line(mixed, "EADP C1 C2"), None)
    out["c_fv_fixed_rev"] = (with_line(coded_atom(coded_atom(base, "C2", u11="21.0"), "C1", u11="10.025"),
                                       "EADP C1 C2"), None)
    out["c_three"] = (with_line(coded_atom(base, "C2", u11="21.0"), "EADP C1 C2 C3"), None)
    # isotropic
    iso = isotropic(base)
    out["ci_first"] = (with_line(coded_atom(iso, "C1", iso="21.0"), "EADP C1 C2"), None)
    out["ci_second"] = (with_line(coded_atom(iso, "C2", iso="21.0"), "EADP C1 C2"), None)
    out["ci_both"] = (with_line(coded_atom(coded_atom(iso, "C1", iso="21.0"), "C2", iso="21.0"),
                                "EADP C1 C2"), None)
    out["ci_both2"] = (with_line(coded_atom(coded_atom(iso, "C1", iso="21.0"), "C2", iso="31.0"),
                                 "EADP C1 C2"), None)
    out["ci_fixed"] = (with_line(coded_atom(iso, "C1", iso="10.03"), "EADP C1 C2"), None)
    out["ci_fixed_second"] = (with_line(coded_atom(iso, "C2", iso="10.03"), "EADP C1 C2"), None)
    out["ci_ref"] = (coded_atom(iso, "C1", iso="21.0"), None)
    return out


def cases_exyz():
    """EXYZ: which site goes to all, counts, names; the same rules as EADP?"""
    base = micro().replace("L.S. 1", "L.S. 1\n" + TINY)
    shuffled = reordered(base, ["C3", "C1", "C2"])
    out = {}
    for name, lines in {
        "x_c1c2": ["EXYZ C1 C2"], "x_c2c1": ["EXYZ C2 C1"], "x_c1c2c3": ["EXYZ C1 C2 C3"],
        "x_c3c2c1": ["EXYZ C3 C2 C1"], "x_c4c2": ["EXYZ C4 C2"],
        "x_disjoint": ["EXYZ C1 C2", "EXYZ C3 C4"], "x_chain": ["EXYZ C1 C2", "EXYZ C2 C3"],
        "x_single": ["EXYZ C1"], "x_empty": ["EXYZ"], "x_range": ["EXYZ C1 > C3"],
        "x_missing": ["EXYZ C1 ZZ"], "x_dup": ["EXYZ C1 C2 C1"], "x_number": ["EXYZ 0.1 C1 C2"],
        "x_both": ["EXYZ C1 C2", "EADP C1 C2"],
        "x_both2": ["EXYZ C1 C2", "EADP C2 C3"],
    }.items():
        out[name] = (with_line(base, "\n".join(lines)), None)
    out["x_shuf_c1c2c3"] = (with_line(shuffled, "EXYZ C1 C2 C3", "C3 1 "), None)
    out["x_iso"] = (with_line(isotropic(base), "EXYZ C1 C2"), None)
    out["x_after"] = (base.replace("HKLF", "EXYZ C1 C2\nHKLF"), None)
    res = residues(base)
    for name, line in {"x_res_cls": "EXYZ_LIG C1 C2", "x_res_atoms": "EXYZ C1_1 C1_2"}.items():
        out[name] = (with_line(res, line), None)
    prt = parts(base).replace("UNIT 12", "UNIT 14")
    for name, line in {"x_p_c2": "EXYZ C1 C2", "x_p_c2a": "EXYZ C1 C2^a"}.items():
        out[name] = (with_line(prt, line), None)
    return out


def cases_shifts():
    """One normal cycle (default DAMP), to see how SHELXL names the shared parameters."""
    base = micro().replace("L.S. 1", "L.S. 1")
    out = {"sh_none": (base, None)}
    for name, line in {"sh_eadp": "EADP C1 C2", "sh_eadp_rev": "EADP C2 C1", "sh_exyz": "EXYZ C1 C2",
                       "sh_eadp3": "EADP C1 C2 C3", "sh_exyz3": "EXYZ C3 C2 C1",
                       "sh_both": "EXYZ C1 C2\nEADP C1 C2"}.items():
        out[name] = (with_line(base, line), None)
    iso = isotropic(base)
    out["sh_iso_eadp"] = (with_line(iso, "EADP C2 C3"), None)
    out["sh_iso_none"] = (iso, None)
    return out


def cases_riding():
    """EADP and EXYZ with the methyl of tests/shelxl/probe.py (AFIX 137 on C3) and a water."""
    import probe
    base = probe.ins_text(1).replace("L.S. 1", "L.S. 1\nDAMP .7 .000000001")
    hkl_source = probe.ins_text(1)

    def add(*lines, before="CO1 5 "):
        return (with_line(base, "\n".join(lines), before), hkl_source)

    out = {"r_none": (base, hkl_source)}
    out["r_eadp_parent"] = add("EADP C2 C3")                # parent C3 shares U with C2
    out["r_eadp_parent_rev"] = add("EADP C3 C2")
    out["r_eadp_parent_first"] = add("EADP C3 C1 C2")       # C1 first in the file
    out["r_exyz_parent"] = add("EXYZ C3 N1")                 # parent shares its site
    out["r_exyz_parent2"] = add("EXYZ C3 C2")
    out["r_eadp_h"] = add("EADP C3 H3A")                     # aniso with iso (riding U)
    out["r_eadp_h2"] = add("EADP H3A H3B")                   # riding U, two H
    out["r_eadp_h3"] = add("EADP H3A H3B H3C")
    out["r_exyz_h"] = add("EXYZ C3 H3A")
    out["r_exyz_h2"] = add("EXYZ H3A H3B")
    out["r_exyz_h_other"] = add("EXYZ C2 H3A")
    out["r_eadp_o"] = add("EADP O1 N1")
    out["r_eadp_parts"] = add("EADP O2A O2B")                # the water over two sites, FVAR 2 and -21
    out["r_exyz_parts"] = add("EXYZ O2A O2B")
    out["r_eadp_ch"] = add("EADP C2 C3 C1")
    return out


def cases_ls0():
    """EXYZ with L.S. 0: does SHELXL finish?"""
    base = micro().replace("L.S. 1", "L.S. 0")
    out = {"z_exyz": (with_line(base, "EXYZ C1 C2"), None),
           "z_exyz_tiny": (with_line(base.replace("L.S. 0", "L.S. 1\n" + TINY), "EXYZ C1 C2"), None),
           "z_exyz_fvar": (with_line(base.replace("FVAR .8", "FVAR .93"), "EXYZ C1 C2"), None),
           "z_eadp_fvar": (with_line(base.replace("FVAR .8", "FVAR .93"), "EADP C1 C2"), None)}
    return out


def cases_layout():
    """Where SHELXL writes EADP and EXYZ in the .res, against FVAR and the atoms."""
    base = micro().replace("L.S. 1", "L.S. 1\n" + TINY)
    out = {}
    out["l_after_fvar"] = (with_line(base, "EADP C1 C2"), None)           # FVAR, EADP, atoms
    out["l_before_fvar"] = (base.replace("FVAR .8", "EADP C1 C2\nFVAR .8"), None)
    out["l_dfix_after_fvar"] = (with_line(base, "DFIX 1.5 C1 C2"), None)
    out["l_dfix_before_fvar"] = (base.replace("FVAR .8", "DFIX 1.5 C1 C2\nFVAR .8"), None)
    out["l_exyz_after_fvar"] = (with_line(base, "EXYZ C1 C2"), None)
    out["l_between"] = (with_line(base, "EADP C1 C2", "C3 1 "), None)
    out["l_after_atoms"] = (base.replace("HKLF", "EADP C1 C2\nHKLF"), None)
    out["l_two"] = (with_line(base, "EADP C1 C2\nEXYZ C1 C2\nEADP C3 C4"), None)
    out["l_lower"] = (with_line(base, "eadp c1 c2"), None)
    out["l_long"] = (with_line(base, "EADP C1 C2 C3 C4 C5 C6 C1 C2 C3 C4 C5 C6 C1 C2 C3 C4 C5 C6 C1 C2 C3 C4"), None)
    out["l_cont"] = (with_line(base, "EADP C1 C2 =\n  C3 C4"), None)
    out["l_range"] = (with_line(base, "EADP C1 > C3"), None)
    out["l_dup"] = (with_line(base, "EADP C1 C1 C2"), None)
    out["l_single"] = (with_line(base, "EADP C1"), None)
    out["l_empty"] = (with_line(base, "EADP"), None)
    out["l_same_twice"] = (with_line(base, "EADP C1 C2\nEADP C1 C2"), None)
    out["l_rem"] = (with_line(base, "REM note"), None)
    out["l_size"] = (with_line(base, "SIZE .1 .2 .3"), None)
    out["l_two_fvar"] = (with_line(base, "EADP C1 C2").replace("EADP C1 C2", "FVAR .8 .04\nEADP C1 C2"), None)
    out["l_comment"] = (with_line(base, "EADP C1 C2 ! comment"), None)
    return out


def cases_names2():
    """Selectors the restraint resolver knows: $C, LAST, _$n, H inside a range, an all-fixed leader."""
    import probe
    base = micro().replace("L.S. 1", "L.S. 1\n" + TINY)
    out = {"n2_elem": (with_line(base, "EADP $C"), None),
           "n2_last": (with_line(base, "EADP C1 LAST"), None),
           "n2_eqiv": (with_line(base, "EQIV $1 -X,-Y,-Z\nEADP C1 C2_$1"), None),
           "n2_eqiv_first": (with_line(base, "EQIV $1 -X,-Y,-Z\nEADP C2_$1 C1"), None),
           "n2_exyz_eqiv": (with_line(base, "EQIV $1 -X,-Y,-Z\nEXYZ C1 C2_$1"), None),
           "n2_exyz_elem": (with_line(base, "EXYZ $C"), None)}
    # an all-fixed aniso leader
    fixed_all = base.replace("C1 1 0.142857143 0.133333333 0.125000000 11 0.025000 0.035000 =\n 0.045000 0.002000 0.003000 -0.001000",
                             "C1 1 0.142857143 0.133333333 0.125000000 11 10.025000 10.035000 =\n 10.045000 10.002000 10.003000 9.999000")
    assert fixed_all != base
    out["n2_allfixed"] = (with_line(fixed_all, "EADP C1 C2"), None)
    out["n2_allfixed_ref"] = (fixed_all, None)
    out["n2_allfixed_second"] = (with_line(base.replace(
        "C2 1 0.246428571 0.133333333 0.125000000 11 0.028000 0.037000 =\n 0.043000 0.003000 0.002000 0.000000",
        "C2 1 0.246428571 0.133333333 0.125000000 11 10.028000 10.037000 =\n 10.043000 10.003000 10.002000 10.000000"),
        "EADP C1 C2"), None)
    # H inside a range: methyl H of the probe between two aniso atoms
    ins = probe.ins_text(1).replace("L.S. 1", "L.S. 1\nDAMP .7 .000000001")
    ins = ins.replace("PART 1\n", "C4 1 0.3 0.5 0.7 11.0 0.03 0.03 0.03 0 0 0\nPART 1\n", 1)
    ins = ins.replace("UNIT 12 12 4 8 4", "UNIT 16 12 4 8 4")
    out["n2_range_h"] = (with_line(ins, "EADP C3 > C4"), probe.ins_text(1))
    out["n2_range_h_ref"] = (ins, probe.ins_text(1))
    out["n2_range_h_rev"] = (with_line(ins, "EADP C4 < C3"), probe.ins_text(1))
    return out


if __name__ == "__main__":
    main()
