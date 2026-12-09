"""Heading patterns of the .lst sections (numbers of docs/findings/listing-sections.md,
34 split into 34a-34n) and a scanner that counts them in a listing (step L-6-0)."""
import re

# (id, short name, regex of the heading line)
SECTIONS = [
    ('1', 'start frame', r'^ \+  SHELXL|^ \+  takanawa|^ takanawa '),
    ('2', 'Command line parameters', r'^ Command line parameters:'),
    ('3', 'Running N threads', r'^ Running +\d+ threads'),
    ('4a', 'input echo (TITL)', r'^ TITL '),
    ('4b', 'V = F(000) Mu Cell Wt Rho', r'^ V = +[\d.]+ +F\(000\)'),
    ('5', 'Covalent radii and connectivity table', r'^ Covalent radii and connectivity table'),
    ('6', 'Operators for generating equivalent atoms', r'^ Operators for generating equivalent atoms'),
    ('7', 'Summary of restraints for (MORE 3 initial)', r'^ Summary of restraints for '),
    ('8', 'Why rejected', r'Why rejected'),
    ('9', 'Reflections read / ranges / absences', r'Reflections read, of which'),
    ('10a', 'Unique reflections, of which', r'Unique reflections, of which'),
    ('10b', 'R(int) R(sigma) Friedel opposites', r'^ R\(int\) = .*Friedel opposites'),
    ('10c', 'Maximum memory for data reduction', r'^ Maximum memory for data reduction'),
    ('11', 'Reflection statistics (twin components)', r'^ Reflection statistics for '),
    ('12', 'Default effective X-H distances', r'^ Default effective X-H'),
    ('13', 'Unit-cell contents from UNIT', r'^ Unit-cell contents from UNIT'),
    ('14', 'Idealized hydrogen atom generation', r'^ Idealized hydrogen atom generation'),
    ('15', 'Least-squares cycle', r'^ Least-squares cycle '),
    ('16', 'wR2 before cycle', r'^ wR2 = +[\d.]+ before cycle'),
    ('17', 'Disagreeable restraints', r'^ Disagreeable restraints before cycle'),
    ('18', 'Summary of restraints applied', r'^ Summary of restraints applied in cycle'),
    ('19', 'GooF; Restrained GooF', r'^ GooF = S = +[\d.]+; +Restrained GooF'),
    ('20', 'Weight = 1 / [', r'^ Weight = '),
    ('21', 'N value esd shift/esd parameter', r'^ +N +value +esd +shift/esd +parameter'),
    ('22a', 'Mean shift/esd', r'^ Mean shift/esd ='),
    ('22b', 'Max. shift = A Max. dU', r'^ Max\. shift ='),
    ('23', 'correlation matrix elements', r'^ (Largest correlation matrix elements|No correlation matrix elements larger)'),
    ('24', 'ATOM x y z sof U (atom table)', r'^ ATOM +x +y +z +sof'),
    ('25a', 'Final Structure Factor Calculation', r'^ Final Structure Factor Calculation for'),
    ('25b', 'Total number of l.s. parameters', r'^ Total number of l\.s\. parameters'),
    ('26a', 'wR2 =, GooF = S =, Restrained GooF', r'^ wR2 = +[\d.]+, GooF = S ='),
    ('26b', 'R1 = for Fo > 4sig(Fo)', r'^ R1 = +[\d.]+ for +\d+ Fo > 4sig'),
    ('27a', 'Flack x classical', r'^ +Flack x = .*classical'),
    ('27b', 'Parsons selected quotients', r"selected quotients \(Parsons"),
    ('28a', 'R.m.s. bond length (DFIX)', r'^ R\.m\.s\. bond length deviation'),
    ('28b', 'R.m.s. bond angle (DANG)', r'^ R\.m\.s\. bond angle deviation'),
    ('29', 'Occupancy sum of asymmetric unit', r'^ Occupancy sum of asymmetric unit'),
    ('30a', 'Principal mean square atomic displacements U', r'^ Principal (mean square atomic displacements U|values of the displacement)'),
    ('30b', 'atoms may be split and NPD', r'atoms may be split and'),
    ('30c', 'EXTI/SWAT advice', r'^ \*\* Extinction \(EXTI\)'),
    ('31', 'Analysis of variance', r'^ Analysis of variance for reflections'),
    ('32', 'Recommended weighting scheme', r'^ Recommended weighting scheme'),
    ('33', 'Most Disagreeable Reflections', r'^ Most Disagreeable Reflections'),
    ('34a', 'Bond lengths and angles', r'^ Bond lengths and angles'),
    ('34b', 'Selected torsion angles (CONF)', r'^ Selected torsion angles'),
    ('34c', 'Hydrogen bonds with (HTAB)', r'^ Hydrogen bonds with'),
    ('34c2', 'Specified hydrogen bonds (HTAB D A)', r'^ Specified hydrogen bonds'),
    ('34d', 'Dihedral angle TORS (RTAB)', r'^ (Dihedral angle TORS|Distance DIST|Distance CONT|Angle ANGL)'),
    ('34e', 'Least-squares planes (MPLA)', r'^ Least-squares planes'),
    ('34f', 'R1 after merging for Fourier', r'^ R1 = +[\d.]+ for +\d+ unique reflections after merging'),
    ('34g', 'FMAP and GRID set by program', r'^ FMAP and GRID set by program'),
    ('34h', 'Electron density synthesis / Highest peak', r'^ Electron density synthesis'),
    ('34h2', 'Highest peak / Deepest hole', r'^ Highest peak'),
    ('34i', 'Fourier peaks appended to .res', r'^ Fourier peaks appended'),
    ('34j', 'Molecule (PLAN -n drawing)', r'^ Molecule +\d+'),
    ('34k', 'Shortest distances between peaks', r'^ Shortest distances between peaks'),
    ('34l', 'Time profile in seconds', r'^ Time profile in seconds'),
    ('34m', 'Please cite', r'Please cite:'),
    ('34n', 'finished frame', r'^ \+  \S.* finished at'),
]
COMPILED = [(i, n, re.compile(p)) for i, n, p in SECTIONS]


def scan(text):
    """Return {id: count} of heading lines in a listing."""
    counts = {}
    for line in text.splitlines():
        for i, _, rx in COMPILED:
            if rx.search(line):
                counts[i] = counts.get(i, 0) + 1
    return counts


def shape(line, trailing=False):
    """Digits -> '#', so two lines with the same layout compare equal.

    Trailing blanks are dropped (SHELXL pads some lines with blanks, takanawa does
    not) unless `trailing` is true, which keeps them so that the padding is compared."""
    return re.sub(r'\d', '#', line if trailing else line.rstrip())


def trailing_blanks(line):
    """Number of blanks at the end of a line."""
    return len(line) - len(line.rstrip())
