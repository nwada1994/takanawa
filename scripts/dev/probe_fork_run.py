"""takanawa with a record of the forked workers (steps P-4a, P-4b).

    PYTHONPATH=src env/bin/python scripts/dev/probe_fork_run.py NAME [-tN]

The arguments are those of the `takanawa` command, so that probe_speed_run.py can time it with `--cmd`.  The command
is run as `takanawa.cli.main` runs it; afterwards `fork_info.json` in the current folder holds what
`takanawa.fork_blocks` recorded: COUNTS (the builds of the normal equations by 'forked' or by the reason for a serial
build) and LAST (the last decision: the workers, the reason, the BLAS threads and seconds of the workers), and, from
step P-4b, PATHS: the builds of the normal equations by the corrections their rows carry (`plain`, or a `+` list of
`dw` (Debye-Waller correction), `swat`, `exti`, `twin`), so that a run shows which path went through the workers.

Nothing that loads numpy may be imported before the thread count is in the environment; `takanawa.cli` does that from
-t before it imports the job, and this script does the same before it imports `refine` (the first version of the
P-4a script imported `fork_blocks` first and the parent's BLAS then ran with every core whatever -t said).
"""

import collections
import json
import os
import re
import sys

for argument in sys.argv[1:]:
    if re.fullmatch(r"-t\d+", argument):
        for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            os.environ[variable] = argument[2:]

from takanawa import cli, fork_blocks, refine      # noqa: E402

PATHS = collections.Counter()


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


def recording(original):
    def data_normal_equations(ls):
        PATHS[path_of(ls)] += 1
        return original(ls)
    return data_normal_equations


def main(argv):
    refine.data_normal_equations = recording(refine.data_normal_equations)
    status = cli.main(argv)
    with open("fork_info.json", "w") as f:
        json.dump({"counts": dict(fork_blocks.COUNTS), "last": fork_blocks.LAST, "paths": dict(PATHS)}, f, indent=1)
    return status


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
