"""Converged comparisons of circular fitted groups on independent inputs."""
from pathlib import Path

from takanawa.dev import compare
from probe_afix_shapes_compare import case


def main():
    for m in (5, 6):
        for n in (6, 9):
            for symbol, seed, distortion in [('P -1', 87, .08), ('P 1 21/c 1', 92, .24)]:
                text, hkl = case(m, n, symbol, seed, distortion, d=1.47)
                name = f'{m}_{n}_{seed}'
                result = compare.compare(text, hkl, Path('out/afix-shapes/validation') / name,
                                         mem='2g')
                print('CASE', name, flush=True)
                print(compare.format_comparison(result), flush=True)


if __name__ == '__main__':
    main()
