"""Time the blocks of the normal equations serially and in forked workers, call by call (steps P-4a, P-4b).

    PYTHONPATH=src env/bin/python scripts/dev/probe_fork_threshold.py RESULTS TAG MODE -tN NAME

Run in a folder that holds NAME.ins and NAME.hkl.  MODE `serial` makes `fork_blocks.plan` say serial (with the same -tN
for the BLAS and smtbx threads of the parent); MODE `fork` sets `fork_blocks.MIN_WORK` to 0 so that every input with
two blocks or more goes to the workers.  One JSON line goes to RESULTS: the reflections, parameters, blocks, the
number of calls of `fork_blocks.blocks` and their mean and first seconds (the call includes the rows of the design
matrix, the products, and the fork), and, from step P-4b, the same by path (`by_path`: `plain`, or a `+` list of `dw`,
`swat`, `exti`, `twin`: the corrections that the rows of the call carry).  The environment variable FORK_BLOCK_SIZE
(P-4b) sets `normal_eqns.BLOCK_SIZE` (2048 reflections): a smaller block gives two or more blocks to an input of
fewer reflections, so that the serial and the forked call can be compared at a smaller reflections x parameters.
"""

import collections
import json
import os
import re
import sys
import time

for argument in sys.argv[4:]:           # as takanawa.cli does, before numpy is loaded by the import below
    if re.fullmatch(r"-t\d+", argument):
        for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            os.environ[variable] = argument[2:]

from takanawa import cli, fork_blocks, normal_eqns, refine      # noqa: E402


def path_of(ls):
    from cctbx import xray
    names = []
    if getattr(ls, "dw_correction", None) is not None:
        names.append("dw")
    if getattr(ls, "swat", None) is not None:
        names.append("swat")
    if isinstance(ls.reparametrisation.extinction, xray.shelx_extinction_correction):
        names.append("exti")
    if len(ls.observations.merohedral_components):
        names.append("twin")
    return "+".join(names) or "plain"


def main(argv):
    results, tag, mode = argv[:3]
    if os.environ.get("FORK_BLOCK_SIZE"):
        normal_eqns.BLOCK_SIZE = int(os.environ["FORK_BLOCK_SIZE"])
    original = fork_blocks.blocks
    calls = []
    current = []

    def timed(work, n, starts, reflections, block_size):
        began = time.perf_counter()
        result = original(work, n, starts, reflections, block_size)
        calls.append((time.perf_counter() - began, reflections, n, len(starts), current[-1], dict(fork_blocks.LAST)))
        return result

    def recording(function):
        def data_normal_equations(ls):
            current.append(path_of(ls))
            return function(ls)
        return data_normal_equations

    fork_blocks.blocks = timed
    refine.data_normal_equations = recording(refine.data_normal_equations)
    if mode == "serial":
        fork_blocks.plan = lambda *a, **k: fork_blocks.Plan(1, "one-worker")
    else:
        fork_blocks.MIN_WORK = 0
    status = cli.main(argv[3:])
    if calls:
        seconds = [c[0] for c in calls]
        by_path = collections.defaultdict(list)
        for c in calls:
            by_path[c[4]].append(c[0])
        record = {"tag": tag, "mode": mode, "args": argv[3:], "calls": len(calls), "reflections": calls[0][1],
                  "parameters": calls[0][2], "blocks": calls[0][3], "block_size": normal_eqns.BLOCK_SIZE,
                  "mean": sum(seconds) / len(seconds), "first": seconds[0], "workers": calls[-1][5].get("workers"),
                  "reason": calls[-1][5].get("reason"), "status": status,
                  "by_path": {path: {"calls": len(values), "mean": sum(values) / len(values), "first": values[0]}
                              for path, values in by_path.items()}}
    else:
        record = {"tag": tag, "mode": mode, "args": argv[3:], "calls": 0, "status": status}
    with open(results, "a") as f:
        f.write(json.dumps(record) + "\n")
    return status


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
