"""The synthetic structure of tests/shelxl/probe.py at its refined values, as it is and with residues, for the tests of OMIT of atoms.

With residues: CO1 and O1 in residue 0; residue 2 (class ABC) has X (the N1 of probe.py) and Y (C1); residue 3 (class DEF) has
X (C2), Z (C3, a methyl group with AFIX 137); the two disordered O atoms are in residue 0.  `X` so names an atom of two residues."""

CONVERGED = """TITL probe in P2(1)/c
CELL 0.71073 10.0000 11.0000 12.0000 90.000 100.000 90.000
ZERR 4 0.001 0.001 0.001 0 0.01 0
LATT 1
SYMM -X,0.5+Y,0.5-Z
SFAC C H N O CO
DISP $C 0.0033 0.0016 0
DISP $H 0 0 0
DISP $N 0.0061 0.0033 0
DISP $O 0.0106 0.0060 0
DISP $Co 0.3494 0.9721 0
UNIT 12 12 4 8 4
L.S. 0
WGHT 0.03 0.5
FVAR 0.3852 0.6
CO1 5 0.10000 0.20002 0.30000 11.0 0.0201 0.0221 0.0241 0.0018 0.0041 0.0011
O1 4 0.05015 0.29997 0.39992 11.0 0.0303 0.0355 0.0330 0.0030 0.0057 -0.0012
N1 3 0.30018 0.05016 0.24993 11.0 0.0292 0.0294 0.0314 -0.0013 0.0039 0.0008
C1 1 0.10006 0.20022 0.11973 11.0 0.0361 0.0290 0.0327 0.0005 0.0080 0.0018
C2 1 0.44989 0.35012 0.59981 11.0 0.0324 0.0331 0.0295 0.0012 0.0060 -0.0024
C3 1 0.60159 0.35071 0.60003 11.0 0.0398 0.0422 0.0430 0.0042 0.0083 0.0022
AFIX 137
H3A 2 0.63584 0.43198 0.61278 11.0 -1.5
H3B 2 0.61893 0.32208 0.52832 11.0 -1.5
H3C 2 0.64603 0.29845 0.65914 11.0 -1.5
AFIX 0
PART 1
O2A 4 0.62060 0.40051 0.09993 21.0 0.0509
PART 2
O2B 4 0.69117 0.40006 0.10008 -21.0 0.0579
PART 0
HKLF 4
END
"""


def with_residues(text=CONVERGED):
    lines = text.splitlines()

    def row(name):
        return next(v for v in lines if v.split()[:1] == [name])

    def named(name, new):
        return new + row(name)[len(name):]

    first, last = lines.index(row("CO1")), lines.index("PART 1")
    body = [row("CO1"), row("O1"), "RESI 2 ABC", named("N1", "X"), named("C1", "Y"), "RESI 3 DEF", named("C2", "X"),
            named("C3", "Z"), "AFIX 137", row("H3A"), row("H3B"), row("H3C"), "AFIX 0", "RESI 0"]
    return "\n".join(lines[:first] + body + lines[last:]) + "\n"


def with_omit(text, *commands):
    """The commands in front of FVAR."""
    lines = text.splitlines()
    k = next(k for k, v in enumerate(lines) if v.startswith("FVAR"))
    return "\n".join(lines[:k] + list(commands) + lines[k:]) + "\n"


# what each command names in `with_residues`, as SHELXL does (test_omit_atoms_shelxl.py): the labels in the order of the file
RESIDUE_CASES = {
    "OMIT X": ["X_2"], "OMIT_2 X": ["X_2"], "OMIT_3 X": ["X_3"], "OMIT_ABC X": ["X_2"], "OMIT_DEF X": ["X_3"],
    "OMIT_* X": ["X_2"], "OMIT X_2": ["X_2"], "OMIT X_3": ["X_3"], "OMIT X_*": ["X_2"], "OMIT X_ABC": ["X_2"],
    "OMIT X_DEF": ["X_3"], "OMIT_2 Z": [], "OMIT_3 Z": ["Z_3"], "OMIT $N": ["X_2"],
    "OMIT $C": ["Y_2", "X_3", "Z_3"], "OMIT_2 $C": ["Y_2"], "OMIT_3 $C": ["X_3", "Z_3"], "OMIT_0 $C": [],
    "OMIT_* $C": ["Y_2", "X_3", "Z_3"], "OMIT_ABC $C": ["Y_2"], "OMIT $C_2": ["Y_2"],
    "OMIT $H": ["H3A_3", "H3B_3", "H3C_3"], "OMIT_3 $H": ["H3A_3", "H3B_3", "H3C_3"], "OMIT_2 $H": [],
    "OMIT CO1": ["CO1"], "OMIT CO1_2": [], "OMIT_2 O1": [],
    "OMIT Y Z": ["Y_2", "Z_3"], "OMIT Y > Z": ["Y_2", "X_3", "Z_3"], "OMIT y > z": ["Y_2", "X_3", "Z_3"],
    "OMIT Z > Y": ["Z_3"], "OMIT CO1 > O1 > X": ["CO1", "O1", "X_2"], "OMIT LAST": ["O2B"], "OMIT Z > LAST": ["Z_3", "O2A", "O2B"],
    "OMIT $C_*": ["Y_2", "X_3", "Z_3"], "OMIT X_0": [], "OMIT H3A": [],
}
