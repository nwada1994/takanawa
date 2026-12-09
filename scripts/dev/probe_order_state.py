"""Isolate the state carried between DELU/RIGU connectivity groups.

Generated observations stay below out/restraint-order/state. Every SHELXL
run is sequential, locked, single threaded, and checked by run_one.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re

import probe_order_untied as untied
import probe_restraint_order_auto as auto
import probe_restraints_survey as survey

OUT = Path("out/restraint-order/state")


def read(path):
    """Read only printed input/connectivity/restraint observations."""
    ins = (path / "t.ins").read_text()
    lst = (path / "t.lst").read_text(encoding="latin-1")
    order = [int(n) for n in re.findall(r"^C(\d+) 1 ", ins, re.M)]
    section = lst.split("Covalent radii and connectivity table", 1)[1]
    section = section.split("Summary of restraints", 1)[0]
    nb = {a: [] for a in order}
    for a, tail in re.findall(r"^ C(\d+) - ([^\n]+)", section, re.M):
        nb[int(a)] = [int(n) for n in re.findall(r"C(\d+)", tail)]
    def rows(kind, component=""):
        pattern = rf"^\s*[-\d.]+\s+[\d.]+\s+{kind} {component}C(\d+) C(\d+)"
        return [tuple(map(int, pair)) for pair in re.findall(pattern, lst, re.M)]
    selected = set(order)
    line = re.search(r"^DELU\s+\.01\s+\.02([^\n]*)", ins, re.M)
    if line and line.group(1).strip():
        selected = {int(n) for n in re.findall(r"C(\d+)", line.group(1))}
    return dict(name=path.name, order=order, nb=nb, selected=selected,
                delu=rows("DELU"), rigu=rows("RIGU", "zz "))


def add_atoms(base, sites, before=True, selection=None):
    """Keep original Cartesian geometry while enlarging the P1 cell."""
    lines = base.splitlines()
    atom_lines = []
    rest = []
    index = 0
    while index < len(lines):
        line = lines[index]
        if re.match(r"^C\d+ 1 ", line):
            words = line.split()
            words[2:5] = [f"{float(x)*14/40:.10f}" for x in words[2:5]]
            atom_lines += [" ".join(words), lines[index+1]]
            index += 2
        else:
            if line.startswith("CELL "):
                line = "CELL .71073 40 40 40 90 90 90"
            elif line.startswith("UNIT "):
                line = f"UNIT {len(sites)+sum(bool(re.match(r'^C\d+ 1 ', s)) for s in lines)}"
            rest.append(line)
            index += 1
    extra = []
    for atom, site in sites.items():
        xyz = " ".join(f"{x/40:.10f}" for x in site)
        u = .025 + atom*.0031
        extra += [f"C{atom} 1 {xyz} 11 {u:.6f} {u+.011:.6f} =",
                  f" {u+.019:.6f} .002 .003 -.001"]
    at = next(i for i, s in enumerate(rest) if s == "HKLF 4")
    rest[at:at] = extra + atom_lines if before else atom_lines + extra
    if selection is not None:
        names = " ".join(f"C{a}" for a in selection)
        rest = [s + " " + names if s.startswith(("DELU ", "RIGU ")) else s for s in rest]
    return "\n".join(rest) + "\n"


def cases():
    for shape in ("chain", "branch", "hexagon", "fused"):
        base = untied.make(shape, 0, None)
        n = len(auto.shapes[shape])
        yield shape + "_base", add_atoms(base, {})
        for count in (1, 2, 3):
            sites = {n+1+j: (23+4*j, 23, 23) for j in range(count)}
            yield f"{shape}_isolated{count}", add_atoms(base, sites)
        for count in (2, 3, 4, 5):
            sites = {n+1+j: (22+1.37*j, 22+.021*j*j, 22) for j in range(count)}
            yield f"{shape}_prefix_chain{count}", add_atoms(base, sites)
            if count in (2, 5):
                yield f"{shape}_suffix_chain{count}", add_atoms(base, sites, before=False)
                yield f"{shape}_unselected_chain{count}", add_atoms(base, sites, selection=range(1,n+1))
        # The same set of selected atoms in the reverse instruction order.
        yield shape + "_selection_forward", add_atoms(base, {}, selection=range(1,n+1))
        yield shape + "_selection_reverse", add_atoms(base, {}, selection=range(n,0,-1))


def controls():
    for shape in ("chain", "branch", "hexagon", "fused"):
        base = untied.make(shape, 0, None)
        for kind in ("delu_only", "rigu_only", "no_simu", "equal_sigma", "reverse_sigma", "reverse_commands"):
            text = base
            if kind in ("delu_only", "rigu_only", "no_simu"):
                remove = {"delu_only": ("SIMU", "RIGU"),
                          "rigu_only": ("SIMU", "DELU"),
                          "no_simu": ("SIMU",)}[kind]
                text = "\n".join(s for s in text.splitlines() if not s.startswith(remove))+"\n"
            elif kind == "equal_sigma":
                text = text.replace("DELU .01 .02", "DELU .01 .01").replace("RIGU .004 .008", "RIGU .004 .004")
            elif kind == "reverse_sigma":
                text = text.replace("DELU .01 .02", "DELU .02 .01").replace("RIGU .004 .008", "RIGU .008 .004")
            elif kind == "reverse_commands":
                lines = text.splitlines()
                indexes = [i for i,s in enumerate(lines) if s.startswith(("DELU", "RIGU", "SIMU"))]
                values = [lines[i] for i in indexes][::-1]
                for i,s in zip(indexes,values): lines[i] = s
                text = "\n".join(lines)+"\n"
            yield f"{shape}_{kind}", add_atoms(text, {})
    for shape in ("branch", "hexagon"):
        base = untied.make(shape, 0, None)
        n = len(auto.shapes[shape])
        for count in range(1,7):
            sites = {}
            for j in range(count):
                # Separate dimers on a 3D grid, away from the original molecule.
                x,y,z = 21+5*(j%3), 21+5*(j//3), 21
                sites[n+1+2*j] = (x,y,z)
                sites[n+2+2*j] = (x+1.37,y+.019,z+.031)
            yield f"{shape}_prefix_dimers{count}", add_atoms(base,sites)
        triangle = {n+1:(22,22,22), n+2:(23.37,22.01,22), n+3:(22.63,23.19,22.03)}
        yield f"{shape}_prefix_triangle", add_atoms(base,triangle)
        star = {n+1:(22,22,22), n+2:(23.4,22,22), n+3:(21.3,23.22,22.01), n+4:(21.29,20.77,22.02)}
        yield f"{shape}_prefix_star", add_atoms(base,star)


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--analyze", action="store_true")
    parser.add_argument("--filter", default="")
    parser.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    if not args.analyze:
        # The same fixed valid reflection file is sufficient for L.S. 0.
        hkl = survey.probe.hkl_text(untied.make("chain", 0, None), d_min=1.0, seed=14)
        for name, ins in (controls() if args.controls else cases()):
            if args.filter in name:
                survey.run_one(OUT, name, ins, hkl, reuse=True)
    for path in sorted(OUT.iterdir()):
        if not (path / "complete.json").exists():
            continue
        case = read(path)
        local = [(a,b) for a,b in case["delu"] if a <= 5 and b <= 5]
        print(path.name, "order", case["order"], "DELU", case["delu"],
              "local", local, "DELU=RIGU", case["delu"] == case["rigu"])
        data = {**case, "selected": sorted(case["selected"])}
        (path / "observation.json").write_text(json.dumps(data, indent=2)+"\n")


if __name__ == "__main__":
    main()
