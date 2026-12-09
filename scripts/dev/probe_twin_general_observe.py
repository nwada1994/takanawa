"""Observe general twin input and output on a fixed synthetic adjustment case."""

from pathlib import Path
import sys

from probe_twin_synth import case
from takanawa.dev import shelxl


def main():
    ins, hkl = case(79, .3, cycles=1)
    variants = {
        'three': ('0 -1 0 1 -1 0 0 0 1 3', 'BASF 0.2 0.3\n'),
        'three_fixed': ('0 -1 0 1 -1 0 0 0 1 3', ''),
        'negative': ('1 0 0 0 -1 0 0 0 -1 -4', 'BASF 0.1 0.2 0.3\n'),
        'negative_fixed': ('1 0 0 0 -1 0 0 0 -1 -4', ''),
        'eight': ('0 -1 0 1 0 0 0 0 1 -8', 'BASF 0.1 0.1 0.1 0.1 0.1 0.1 0.1\n'),
        'ten': ('0 -1 0 1 0 0 0 0 1 -10', 'BASF ' + '0.05 ' * 9 + '\n'),
    }
    for name in sys.argv[1:] or variants:
        matrix, basf = variants[name]
        path = Path('out/twin/observe') / name
        path.mkdir(parents=True, exist_ok=True)
        path.joinpath('cmp.ins').write_text(ins.replace('TWIN\nBASF 0.2\n',
                                                       'TWIN ' + matrix + '\n' + basf))
        path.joinpath('cmp.hkl').write_text(hkl)
        result = shelxl.run(path, 'cmp', flags=('-t1',), mem='2g')
        print(name, 'exit', result.returncode, flush=True)
        print(result.stdout[-1200:], result.stderr[-1200:], flush=True)
        for suffix in ('lst', 'res'):
            output = path / ('cmp.' + suffix)
            if output.exists():
                for line in output.read_text(encoding='latin-1').splitlines():
                    if 'BASF' in line or 'TWIN' in line or 'parameter' in line.lower():
                        print(suffix, line, flush=True)


if __name__ == '__main__':
    main()
