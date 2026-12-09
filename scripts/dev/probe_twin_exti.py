"""Observe the current adjustment comparison for EXTI with a twin law."""

from pathlib import Path
from probe_twin_general_refine import make_input
from takanawa.dev import compare


def main():
    ins, hkl = make_input()
    ins = ins.replace('TWIN ', 'EXTI 0.01\nTWIN ')
    result = compare.compare(ins, hkl, Path('out/twin/exti-combination'),
                             mem='2g', experimental_twin=True)
    print(compare.format_comparison(result), flush=True)


if __name__ == '__main__':
    main()
