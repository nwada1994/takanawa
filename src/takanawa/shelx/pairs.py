"""Loops over the operations of a pair of cctbx's pair tables."""

from itertools import islice


def operations(ops):
    """The operations of a pair, as iterating over `ops` gives them.  The iteration of a C++ container ends with a C++
    exception, which takes 0.1 ms (a connectivity table of 290 atoms: 0.4 s); counting them avoids it."""
    return islice(ops, len(ops))
