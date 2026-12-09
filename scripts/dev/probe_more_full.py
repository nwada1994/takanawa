"""Observe table selection for additional MORE values."""
from pathlib import Path


def main():
    from probe_restraints_survey import micro, run_one, probe, shelxl
    base = micro()
    hkl = probe.hkl_text(base, d_min=1.0, seed=14)
    for more in ('4', '5', '-2', '1.5', '2.5', '3.5'):
        ins = shelxl.edited(base, ls_cycles=0, add=[f'MORE {more}'] + [
            f'DFIX {target:.6f} .02 C1 C2' for target in (1.450, 1.470, 1.490, 1.509, 1.511, 1.550)])
        run_one(Path('out/restraint-tables-full/more'), 'more_' + more, ins, hkl, reuse=False)


if __name__ == '__main__':
    main()
