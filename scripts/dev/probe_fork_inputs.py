"""Make the inputs of the step P-4b: an input with EXTI, SWAT, a merohedral TWIN or a Debye-Waller correction added
(the paths of the normal equations that the workers carry since P-4b).

    PYTHONPATH=src env/bin/python scripts/dev/probe_fork_inputs.py [--strip-afix N,N] SRC DEST NAME:KIND[=VALUES] [...]

SRC/NAME/NAME.{ins,hkl} (out/p0/in of the main checkout; read only), or SRC/**/NAME.cif (a COD CIF of tests/data/cod
that has an embedded .res and .hkl; its EXTI, TWIN and BASF instructions are dropped, as the unit tests do) is
written to DEST/NAME_KIND/NAME_KIND.{ins,hkl} with, before the first WGHT line (the instructions end there), for KIND

    plain   nothing (the input as it is: the reference of a timing)
    exti    EXTI 0.002                      (`exti=0.01`: another value)
    swat    SWAT 0.2 3.0                    (`swat=0.3,3.0`: g and U)
    twin    TWIN and BASF 0.3 (the inversion twin of the command; the space group must have no centre), and MERG 2
    dw      XNPD -0.3, and the U33 of the anisotropic atom of the first SFAC type (a carbon in these inputs) with the
            largest U11 + U22 set to -0.04: the atom is below the calculation floor (adp.calc_floor), so it is held
            and the correction of dwcut.py is on (its Ueq stays positive: a riding hydrogen of it would stop the
            input with BAD Ueq DEPENDENCE); the XNPD keeps it held through the cycles

`--strip-afix 6,7` drops the AFIX lines of those codes (the atoms of the group stay, refined one by one): the command
refuses EXTI and TWIN with the rigid groups of one input (AFIX 6 and 7).

No line of the data is written here: the files are read and edited when this runs, and go to `out/` (outside git).
"""

import re
import sys
from pathlib import Path

ADDED = {
    "plain": [],
    "exti": ["EXTI 0.002"],
    "swat": ["SWAT 0.2 3.0"],
    "twin": ["TWIN", "BASF 0.3", "MERG 2"],
    "dw": ["XNPD -0.3"],
}


def hydrogen_types(lines):
    """The SFAC numbers (1-based) of the hydrogen and deuterium types."""
    for line in lines:
        if line[:4].upper() == "SFAC":
            names = line.split()[1:]
            return {str(i + 1) for i, name in enumerate(names) if name.upper() in ("H", "D")}
    return set()


def with_negative_u33(lines):
    """`lines` with the U33 of the anisotropic atom of the first SFAC type with the largest U11 + U22 (U11 U22 = on its
    line, U33 U23 U13 U12 on the next) set to -0.04: the atom with the largest U keeps a positive Ueq (a riding
    hydrogen of it would stop the input with BAD Ueq DEPENDENCE otherwise)."""
    hydrogens = hydrogen_types(lines)
    best = None
    for i, line in enumerate(lines[:-1]):
        words = line.split()
        if (len(words) == 9 and words[-1] == "=" and words[1] == "1" and words[1] not in hydrogens
                and re.fullmatch(r"[A-Za-z][A-Za-z0-9_'\-]*", words[0])):
            size = float(words[6]) + float(words[7])
            if best is None or size > best[0]:
                best = (size, i, words[0])
    if best is None:
        raise ValueError("no anisotropic non-hydrogen atom found")
    _, i, label = best
    out = list(lines)
    match = re.match(r"(\s*)(\S+)(.*)", lines[i + 1])
    out[i + 1] = "%s%s%s" % (match.group(1), "-0.04000", match.group(3))
    return out, label


def read(source, name):
    """(ins text, hkl bytes) of NAME in `source`: a folder NAME/NAME.{ins,hkl}, or NAME.cif."""
    cifs = sorted(source.glob("**/%s.cif" % name))
    if cifs:
        from takanawa.dev import cifref, shelxl
        deposit = cifref.read_deposit(cifs[0])
        text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"})
        return text, deposit.hkl_text.encode("latin-1")
    return ((source / name / (name + ".ins")).read_text(encoding="latin-1"),
            (source / name / (name + ".hkl")).read_bytes())


def make(source, dest, name, kind, strip=()):
    kind, _, values = kind.partition("=")
    added = list(ADDED[kind])
    if values:
        added = {"exti": ["EXTI %s" % values], "swat": ["SWAT %s" % values.replace(",", " ")]}[kind]
    label = "%s_%s" % (name, kind)
    folder = dest / label
    folder.mkdir(parents=True, exist_ok=True)
    text, hkl = read(source, name)
    lines = [line for line in text.splitlines()
             if not (line.split() and line.split()[0].upper() == "AFIX" and len(line.split()) > 1
                     and line.split()[1] in strip)]
    if kind == "twin":
        lines = [line for line in lines if line[:4].upper() != "MERG"]
    first_wght = next(i for i, line in enumerate(lines) if line[:4].upper() == "WGHT")
    lines[first_wght:first_wght] = added
    if kind == "dw":
        lines, atom = with_negative_u33(lines)
        print("  %s: U33 of %s set to -0.04" % (label, atom))
    (folder / (label + ".ins")).write_text("\n".join(lines) + "\n", encoding="latin-1")
    (folder / (label + ".hkl")).write_bytes(hkl)
    return folder


def main(argv):
    strip = ()
    if argv and argv[0] == "--strip-afix":
        strip = tuple(argv[1].split(","))
        argv = argv[2:]
    source, dest = Path(argv[0]), Path(argv[1])
    for item in argv[2:]:
        name, kind = item.split(":")
        print(make(source, dest, name, kind, strip))


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    main(sys.argv[1:])
