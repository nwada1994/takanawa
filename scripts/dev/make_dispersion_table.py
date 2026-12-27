"""Write src/takanawa/shelx/dispersion_table.py, the f' and f'' that takanawa takes for Cu, Mo and Ag K-alpha.

    python scripts/dev/make_dispersion_table.py templ_enum.cif [OUTPUT]

The source is templ_enum.cif of https://github.com/COMCIFS/Enumeration_Templates at the commit COMMIT (CC BY 4.0), from
https://raw.githubusercontent.com/COMCIFS/Enumeration_Templates/COMMIT/templ_enum.cif.  It gives the values of
International Tables for Crystallography Vol. C, Table 4.2.6.8, in the save frames save_dispersion_real_<radiation> and
save_dispersion_imag_<radiation>.  The file must be that one (checked with SHA256): to take another commit, change COMMIT
and SHA256, and packaging/licenses/data/ with them.  Nothing is taken from SHELXL.
"""

from __future__ import annotations

import hashlib
import re
import sys
from pathlib import Path

COMMIT = "e5d42888209340c52ebce74f1533d0cf0dc5d93d"
SHA256 = "a918b9356cc5f8eee4389699912147804911f8e15d64fb02030af4c01794d9c3"
# the radiations taken, with the wavelength of each (A) as spec §6.3 has them
RADIATIONS = (("Cu", 1.54184), ("Mo", 0.71073), ("Ag", 0.56086))
# hydrogen to californium (98 elements) and D
ENTRIES = 99
OUTPUT = Path(__file__).resolve().parents[2] / "src" / "takanawa" / "shelx" / "dispersion_table.py"

# `[ Fe ]  -0.8901  a`: the element (a list of CIF 2.0), the value, the id of the source
VALUE = re.compile(r"\[\s*([A-Z][a-z]?)\s*\]\s+(-?\d+\.\d+)\s+a(?=\s)")

HEADER = '''"""f' and f'' of Cu, Mo and Ag K-alpha radiation: International Tables for Crystallography Vol. C, Table 4.2.6.8.

The values are those that COMCIFS publishes in templ_enum.cif of Enumeration_Templates
(https://github.com/COMCIFS/Enumeration_Templates, commit %s), licensed under the Creative
Commons Attribution 4.0 International License (https://creativecommons.org/licenses/by/4.0/).  Only the values of
these three radiations are taken, and they are written here as a Python table; the numbers are unchanged.  The same
notice goes into the licenses folder of the executable (packaging/licenses/data/).

Written by scripts/dev/make_dispersion_table.py.  Do not edit.
"""

# the wavelength of each radiation (A)
WAVELENGTHS = {%s}

# {radiation: {element: (f', f'')}}
TABLES = {
'''


def frame(text, part, radiation):
    """{element: value as written} of save_dispersion_<part>_<radiation>."""
    match = re.search(r"(?ms)^save_dispersion_%s_%s[ \t]*\n(.*?)^save_[ \t]*$" % (part, radiation.lower()), text)
    if match is None:
        raise SystemExit("no save_dispersion_%s_%s" % (part, radiation.lower()))
    pairs = VALUE.findall(match[1])
    values = dict(pairs)
    # every bracket of the frame must have been read, each element once
    if not len(pairs) == len(values) == match[1].count("[") == ENTRIES:
        raise SystemExit("save_dispersion_%s_%s: %d values read, %d elements, %d entries, %d expected"
                         % (part, radiation.lower(), len(pairs), len(values), match[1].count("["), ENTRIES))
    return values


def table_module(text):
    lines = [HEADER % (COMMIT, ", ".join('"%s": %.5f' % r for r in RADIATIONS))]
    for radiation, _ in RADIATIONS:
        real, imag = frame(text, "real", radiation), frame(text, "imag", radiation)
        if list(real) != list(imag):
            raise SystemExit("%s: the elements of f' and f'' differ" % radiation)
        lines.append('    "%s": {\n' % radiation)
        entries = ['"%s": (%s, %s),' % (element, real[element], imag[element]) for element in real]
        lines.extend("        %s\n" % " ".join(entries[i:i + 4]) for i in range(0, len(entries), 4))
        lines.append("    },\n")
    lines.append("}\n")
    return "".join(lines)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not 1 <= len(argv) <= 2:
        raise SystemExit(__doc__)
    data = Path(argv[0]).read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise SystemExit("%s is not templ_enum.cif of the commit %s (sha256 differs)" % (argv[0], COMMIT))
    output = Path(argv[1]) if len(argv) == 2 else OUTPUT
    output.write_text(table_module(data.decode("utf-8")), encoding="utf-8", newline="\n")
    print("wrote %s" % output)


if __name__ == "__main__":
    main()
