"""Compare out-of-range starting twin fractions on an adjustment input."""

from pathlib import Path
from probe_twin_synth import case
from takanawa.dev import compare


def main():
    ins, hkl = case(79, .3, cycles=60)
    for value in ('-0.2', '1.5', '10.3'):
        text = ins.replace('TWIN\nBASF 0.2',
                           'TWIN -1 0 0 0 -1 0 0 0 -1 2\nBASF ' + value)
        result = compare.compare(text, hkl, Path('out/twin/initial-basf') / value,
                                 mem='2g', experimental_twin=True)
        print('initial BASF', value, flush=True)
        print(compare.format_comparison(result), flush=True)


if __name__ == '__main__':
    main()
