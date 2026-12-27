"""Inputs in which no parameter of an atom is refined, made from a public structure (test_scale_only.py, tests/shelxl).

Every atom parameter of 2244034 is fixed (10 added to it; a riding U is left as it is), and AFIX, HTAB, EQIV and ACTA are
taken out.  What is left to refine is OSF, with whatever `add` names (EXTI, TWIN and BASF).
"""

from __future__ import annotations

import re

import sfac_inputs


def _fixed(value):
    # (not a value that is fixed or tied already, nor the -1.2 and -1.5 of a riding U)
    return value if abs(value) > 5 or -5 < value <= -0.5 else 10 + value


def fixed_atoms(add="", cycles="L.S. 4", cod_id="2244034"):
    """(a .res of `cod_id` with every parameter of the atoms fixed, its .hkl), with `add` after FVAR and `cycles` for L.S."""
    res, hkl = sfac_inputs.cod(cod_id)
    lines = []
    for line in res.split("\nHKLF")[0].splitlines():
        if lines and lines[-1].endswith("="):
            lines[-1] = lines[-1][:-1] + " " + line.strip()
        else:
            lines.append(line)
    out, atoms = [], False
    for line in lines:
        words = line.split()
        if re.match(r"(?i)EXTI|ACTA|AFIX|HTAB|EQIV", line):       # (the file writes `acta`)
            continue
        if line.startswith("FVAR"):
            atoms = True
            out.extend([line] + ([add] if add else []))
        elif atoms and len(words) >= 7 and words[1].isdigit():
            values = ["%.5f" % _fixed(float(word)) for word in words[2:]]
            head, rest = " ".join(words[:2] + values[:4]), values[4:]
            out.append(head + " =\n    " + " ".join(rest) if rest else head)        # (no line of 80 characters or more)
        else:
            out.append(line)
    text = "\n".join(out) + "\nHKLF 4\nEND\n"
    return re.sub(r"(?m)^L\.S\..*$", cycles, text), hkl


TWIN = "TWIN -1 0 0 0 -1 0 0 0 -1 2\nBASF 0.2"
