"""An OH group (HFIX 83) in a made-up environment, for the tests of the torsion angle that SHELXL
gives its hydrogen atom (docs/findings/hfix.md section 7): the oxygen atom O1 bonded to C2, which
has substituents at given azimuths about the O1-C2 bond, and acceptors (N, O, F, Cl atoms) in the
neighbourhood, in a P1 cell of 14 x 15 x 16 A.  The reflections are made up (a random list; the
hydrogen atom is placed without them).
"""

import math
import random

from scitbx.matrix import col
from cctbx import uctbx

from takanawa.shelx import hgeom, lexer

CELL = (14.0, 15.0, 16.0)
TETRAHEDRAL = math.radians(109.4712206)


def random_hkl(n=3000, seed=7):
    rnd = random.Random(seed)
    seen, lines = set(), []
    while len(lines) < n:
        hkl = tuple(rnd.randint(-9, 9) for _ in range(3))
        if hkl == (0, 0, 0) or hkl in seen:
            continue
        seen.add(hkl)
        lines.append("%4d%4d%4d%8.2f%8.2f%4d" % (*hkl, rnd.uniform(5, 500), 6.0, 1))
    lines.append("   0   0   0    0.00    0.00   0")
    return "\n".join(lines) + "\n"


class Environment:
    """O1, C2 and the substituents of C2.  `substituents`: (azimuth, polar angle, distance,
    element, whether it has a further carbon atom of its own) in degrees and A; the azimuth is
    measured about the bond from a fixed direction."""

    def __init__(self, substituents, parent="O"):
        self.parent = parent
        self.o = col((7.0, 7.5, 8.0))
        self.u = col((0.3, 0.2, 0.93)).normalize()
        self.x = self.o + (1.43 if parent == "O" else 1.82) * self.u
        self.e1 = self.u.cross(col((1.0, 0.0, 0.0))).normalize()
        self.e2 = self.u.cross(self.e1)
        self.atoms = [(parent + "1", parent, self.o), ("C2", "C", self.x)]
        for i, (azimuth, polar, distance, element, further) in enumerate(substituents):
            direction = self.direction(azimuth, 180.0 - polar)
            site = self.x + distance * direction
            self.atoms.append(("%s%d" % (element, 3 + i), element, site))
            if further:
                away = (direction + 0.3 * self.e1 - 0.2 * self.e2).normalize()
                self.atoms.append(("C%d" % (20 + i), "C", site + 1.5 * away))
        self.acceptors = []
        # the torsion angles are measured from the nearest carbon atom bonded to C2, or from
        # the nearest atom if there is none
        bonded = sorted(((site - self.x).length(), element, site)
                        for name, element, site in self.atoms[2:]
                        if (site - self.x).length() < 1.7)
        carbons = [b for b in bonded if b[1] == "C"]
        self.reference = (carbons or bonded)[0][2]
        self.length = 0.82 if parent == "O" else 1.20

    def direction(self, azimuth, polar_from_axis):
        """The unit vector at `polar_from_axis` degrees from the direction O1 -> C2 (so that
        a substituent of C2 at a bond angle of 109.5 degrees has 70.5), turned `azimuth`."""
        a, p = math.radians(azimuth), math.radians(polar_from_axis)
        return math.cos(p) * self.u + math.sin(p) * (math.cos(a) * self.e1 + math.sin(a) * self.e2)

    def hydrogen(self, torsion):
        """The site of a hydrogen atom at the torsion angle H-O1-C2-reference (degrees)."""
        return hgeom.site_at_torsion(self.o, self.x, self.reference, self.length, torsion)

    def acceptor_on_bond(self, torsion, distance):
        """A site `distance` from the hydrogen atom at `torsion`, on the line O1 -> H."""
        h = self.hydrogen(torsion)
        return h + distance * (h - self.o).normalize()

    def acceptor_bent(self, torsion, distance, bend):
        """A site `distance` from the hydrogen atom at `torsion`, with the angle O-H...A at
        180 - `bend` degrees, in the plane of O1, H and the O1-C2 bond."""
        h = self.hydrogen(torsion)
        out = (h - self.o).normalize()
        toward = (self.u - self.u.dot(out) * out).normalize()
        b = math.radians(bend)
        return h + distance * (math.cos(b) * out + math.sin(b) * toward)

    def add(self, element, site):
        self.acceptors.append((element, site))

    def ins(self, hfix="83", afix=None):
        """The .ins; `afix` is (mn, torsion): an AFIX group with the hydrogen atom at that
        torsion angle instead of HFIX."""
        atoms = list(self.atoms) + [("%s%d" % (e, 30 + i), e, s)
                                    for i, (e, s) in enumerate(self.acceptors)]
        elements = []
        for _, e, _ in atoms + [("H1", "H", None)]:
            if e not in elements:
                elements.append(e)
        counts = {e: sum(1 for a in atoms if a[1] == e) for e in elements}
        counts["H"] = 1
        cell = uctbx.unit_cell(CELL + (90, 90, 90))
        lines = ["TITL oh", "CELL 0.71073 %g %g %g 90 90 90" % CELL, "ZERR 1 0 0 0 0 0 0",
                 "LATT -1", "SFAC " + " ".join(elements),
                 "UNIT " + " ".join(str(counts[e]) for e in elements), "L.S. 0", "WGHT 0.1",
                 "FVAR 1.0"]
        if afix is None:
            lines.append("HFIX %s %s1" % (hfix, self.parent))
        for name, element, site in atoms:
            lines.append("%-4s %d %.6f %.6f %.6f 11.0 0.04" % (
                name, elements.index(element) + 1, *cell.fractionalize(tuple(site))))
            if afix is not None and name == self.parent + "1":
                h = cell.fractionalize(tuple(self.hydrogen(afix[1])))
                lines += ["AFIX %d" % afix[0], "H1 %d %.6f %.6f %.6f 11.0 -1.5"
                          % (elements.index("H") + 1, *h), "AFIX 0"]
        lines += ["HKLF 4", "END", ""]
        return "\n".join(lines)

    def hydrogen_of(self, res_text):
        """The Cartesian site of H1 in a .res of the made-up structure."""
        cell = uctbx.unit_cell(CELL + (90, 90, 90))
        for r in lexer.lex(res_text):
            if r.kind == lexer.INSTRUCTION and r.keyword == "END":
                break
            if r.kind == lexer.ATOM and r.keyword.upper() == "H1":
                return col(cell.orthogonalize([float(w) for w in r.words[1:4]]))
        raise AssertionError("no H1")

    def torsion_of(self, res_text):
        return hgeom.dihedral(self.hydrogen_of(res_text), self.o, self.x, self.reference)


# the environments of the tests
def tetrahedral():
    """C2 with three carbon substituents (the staggered positions are at 60, 180, -60)."""
    return Environment([(0, 109.5, 1.51, "C", False), (120, 109.5, 1.53, "C", False),
                        (240, 109.5, 1.55, "C", False)])


def planar():
    """C2 with two carbon substituents in a plane with O1 (the positions are at 0, 180)."""
    return Environment([(0, 120, 1.39, "C", True), (180, 120, 1.40, "C", True)])


def carbonyl():
    """The carboxylic acid arrangement: C=O nearer than the carbon atom, which is the reference.
    C2 is pyramidal by 10 degrees, so that the torsion angles to the two substituents differ."""
    return Environment([(0, 120, 1.23, "O", False), (170, 120, 1.48, "C", True)])


def one_substituent():
    return Environment([(0, 109.5, 1.52, "C", True)])


def random_acceptors(environment, seed, count):
    """Acceptor positions about O1, away from C2 and its substituents."""
    rnd = random.Random(seed)
    others = [site for _, _, site in environment.atoms[1:]]
    found = []
    while len(found) < count:
        v = col((rnd.gauss(0, 1), rnd.gauss(0, 1), rnd.gauss(0, 1))).normalize()
        if v.dot(environment.u) > 0.1:
            continue
        site = environment.o + rnd.uniform(2.5, 4.2) * v
        if min((site - p).length() for p in others) < 2.4:
            continue
        if any((site - f).length() < 2.4 for f in found):
            continue
        found.append(site)
    return found
