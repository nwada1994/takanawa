"""The resolution limit of made-up data, the same on every machine (development tool).

A reflection at d = d_min exactly (the cells of the made-up inputs have integer edges: (7, 0, 6) of a 14 x 15 x 16 cell is at 1.6 A, (0, 0, 10)
of a 12 A edge at 1.2 A) is in or out of cctbx's set by the last bit of d*^2 against 1/d_min^2, and the last bit is not the same on an arm64
machine (fused multiply-add) and on an x86_64 machine.  The Mac left such reflections out and a Linux x86_64 machine put them in, so the
inputs of the tests differed there by a reflection, and by all the random noise that follows it (docs/findings/shelxl-x86.md).
"""


def without_the_edge(d_min):
    """d_min made a little larger, so that the reflections at d = d_min are left out on every machine, as the Mac left them out."""
    return d_min * (1 + 1e-9)
