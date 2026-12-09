"""Observed SHELXL DELU/RIGU pair order for ordinary atom connectivity.

This is a development-only hypothesis, inferred from output observations.
It neither reads SHELXL code nor implements a restraint table in takanawa.
The pure function needs only atom order, ordered neighbours and selection.

Validate checked observations (nonzero exit on mismatch or incomplete data):
  python scripts/dev/delu_pair_order.py --expect-inputs N ROOT [ROOT ...]
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re


def raw_pairs(order, connectivity, selected=None):
    """Depth-first occurrences, retaining duplicates and higher endpoints."""
    rank = {atom: index for index, atom in enumerate(order)}
    if len(rank) != len(order):
        raise ValueError("atom order contains duplicates")
    selected = set(order) if selected is None else set(selected)
    if not selected <= rank.keys():
        raise ValueError("selected atom is absent from atom order")
    pairs = []
    for i in order:
        if i not in selected:
            continue
        for n in connectivity[i]:
            if n not in selected:
                continue
            if rank[n] > rank[i]:
                pairs.append((i, n))
            for m in connectivity[n]:
                if m in selected and rank[m] > rank[i]:
                    pairs.append((i, m))
    return pairs


def partition_by_first_atom(pairs, order):
    """Gather each first atom by swapping other pairs with the array tail.

    Work on the entire occurrence array; keep the unprocessed tail between
    groups. Only first atoms that actually have occurrences are processed.
    The routine changes equal-key order, even for an initially grouped list.
    """
    result = list(pairs)
    first_atoms = {a for a, b in result}
    start = 0
    for atom in order:
        if atom not in first_atoms:
            continue
        index, right = start, len(result) - 1
        while index <= right:
            if result[index][0] == atom:
                index += 1
            else:
                result[index], result[right] = result[right], result[index]
                right -= 1
        start = index
    return result


def delu_pair_order(order, connectivity, selected=None):
    """Return the ordered unique DELU/RIGU pairs (no restraint values).

    ``order`` is the .ins atom-row order, ``connectivity[a]`` the printed
    ordered neighbour list. Selected atoms must include both endpoints and
    the intermediate atom. Input objects are not mutated. Symmetry images,
    PART and residue-qualified names are outside the observations here.
    """
    occurrences = raw_pairs(order, connectivity, selected)
    grouped = partition_by_first_atom(occurrences, order)
    return list(dict.fromkeys(grouped))


def checked_output(path):
    record = json.loads((path / "complete.json").read_text())
    if (record.get("schema") != 1 or record.get("status") != "complete"
            or record.get("returncode") != 0 or record.get("outcome") != "refinement"
            or record.get("expected_errors") != []):
        raise ValueError(f"not a successful checked run: {path}")
    for name in ("t.ins", "t.hkl", "t.lst", "t.res", "stdout.txt"):
        digest = hashlib.sha256((path / name).read_bytes()).hexdigest()
        if record.get("sha256", {}).get(name) != digest:
            raise ValueError(f"completion hash differs: {path / name}")
    lst = (path / "t.lst").read_text(encoding="latin-1")
    stdout = (path / "stdout.txt").read_text()
    if not all(re.search(r"finished at[^\n]+Total elapsed time:", s) for s in (lst, stdout)):
        raise ValueError(f"missing completion footer: {path}")
    return (path / "t.ins").read_text(), lst


def read_case(path):
    ins, lst = checked_output(path)
    order = [int(n) for n in re.findall(r"^C(\d+) 1 ", ins, re.M)]
    section = lst.split("Covalent radii and connectivity table", 1)[1]
    section = section.split("Summary of restraints", 1)[0]
    nb = {a: [] for a in order}
    for a, tail in re.findall(r"^ C(\d+) - ([^\n]+)", section, re.M):
        nb[int(a)] = [int(n) for n in re.findall(r"C(\d+)", tail)]
    observations = {}
    for kind, title in (("DELU", "rigid bond"), ("RIGU", "rigid perpendicular motion")):
        commands = re.findall(rf"^{kind}\s+([^\n]+)", ins, re.M)
        if not commands:
            continue
        if len(commands) != 1:
            raise ValueError(f"multiple {kind} commands need separate selection handling: {path}")
        if ">" in commands[0] or "<" in commands[0]:
            raise ValueError(f"range selection not supported by this observation reader: {path}")
        names = re.findall(r"C(\d+)", commands[0])
        selected = {int(n) for n in names} if names else set(order)
        component = "zz " if kind == "RIGU" else ""
        pattern = rf"^\s*[-\d.]+\s+[\d.]+\s+{kind} {component}C(\d+) C(\d+)"
        rows = [tuple(map(int, p)) for p in re.findall(pattern, lst, re.M)]
        # L.S. 0 is deliberate: one complete table, no cycle concatenation.
        if len(rows) != len(set(rows)):
            raise ValueError(f"duplicate displayed pairs or multiple cycles: {path}, {kind}")
        sigma_text = lst.split(f"Sigma and atom pairs for {title} ({kind}) restraints\n",1)[1].split("\n\n",1)[0]
        sigma = defaultdict(list)
        for line in sigma_text.splitlines():
            match = re.match(r"\s+([\d.]+)\s+",line)
            if not match:
                raise ValueError(f"unparsed sigma line: {path}: {line!r}")
            pairs = [tuple(map(int,p)) for p in re.findall(r"C(\d+) - C(\d+)",line)]
            sigma[match.group(1)].extend(pairs)
        observations[kind] = dict(selected=selected, rows=rows, sigma=dict(sigma))
    if not observations:
        raise ValueError(f"no DELU/RIGU observation: {path}")
    return order, nb, observations


def validate(path):
    order, nb, observations = read_case(path)
    errors = []
    groups = 0
    for kind, obs in observations.items():
        pred = delu_pair_order(order, nb, obs["selected"])
        if pred != obs["rows"]:
            errors.append(f"{kind} rows: predicted {pred}, observed {obs['rows']}")
        groups += len({a for a,b in obs["rows"]})
        all_sigma = [p for seq in obs["sigma"].values() for p in seq]
        if len(all_sigma) != len(set(all_sigma)) or set(all_sigma) != set(pred):
            errors.append(f"{kind} sigma pair membership differs")
        for sigma, seq in obs["sigma"].items():
            members = set(seq)
            if [p for p in pred if p in members] != seq:
                errors.append(f"{kind} sigma {sigma} relative order differs")
    return len(observations), groups, errors


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("roots", nargs="+", type=Path)
    parser.add_argument("--expect-inputs", type=int, required=True)
    args = parser.parse_args()
    inputs = observations = groups = failures = 0
    for root in args.roots:
        if not root.is_dir():
            print(f"FAIL missing root: {root}")
            failures += 1
            continue
        paths = [p for p in sorted(root.iterdir()) if p.is_dir()]
        for path in paths:
            inputs += 1
            try:
                n, g, errors = validate(path)
                observations += n; groups += g
                if errors:
                    failures += 1
                    print("FAIL",path,*errors,sep="\n  ")
            except (OSError, ValueError, IndexError, KeyError) as error:
                failures += 1
                print(f"FAIL {path}: {error}")
        print(root, "inputs",len(paths),flush=True)
    if inputs != args.expect_inputs:
        failures += 1
        print(f"FAIL input count: {inputs} != {args.expect_inputs}")
    print(f"inputs={inputs} observations={observations} groups={groups} failures={failures}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
