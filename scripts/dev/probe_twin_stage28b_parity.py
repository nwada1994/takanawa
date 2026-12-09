"""Compare stable outputs against a caller-prepared main source snapshot."""

import os
from pathlib import Path
import subprocess
import sys

from probe_twin_synth import case


def stable(text):
    ignored = ('created by takanawa', 'started at ', 'finished at ', 'Memory required',
               'Memory used', 'memory used', ' memory ', 'seconds', ' at 0:', ' at 1:', ' at 2:')
    return '\n'.join(line for line in text.splitlines() if not any(s in line for s in ignored)) + '\n'


def main():
    root = Path.cwd()
    ins, hkl = case(79, .3)
    cases = {
        'plain_list4': ins.replace('TWIN\nBASF 0.2\n', '').replace('HKLF 4', 'LIST 4\nHKLF 4'),
        'plain_list6': ins.replace('TWIN\nBASF 0.2\n', '').replace('HKLF 4', 'LIST 6\nHKLF 4'),
        'plain_damp': ins.replace('TWIN\nBASF 0.2\n', 'DAMP 5 10\n'),
        'twin_list4': ins.replace('HKLF 4', 'LIST 4\nHKLF 4'),
        'twin_fixed': ins.replace('BASF 0.2\n', ''),
        'twin_damp': ins.replace('TWIN\n', 'DAMP 5 10\nTWIN\n'),
        # the 28a range that the review fixes of 28b must keep: a free variable in an occupancy,
        # and a SUMP that names the BASF
        'twin_sof_fv': ins.replace('FVAR 1.0\n', 'FVAR 1.0 0.5\n').replace(
            '0.72576 11.00000', '0.72576 21.00000').replace('0.68843 11.00000', '0.68843 -21.00000'),
        'twin_sump': ins.replace('TWIN\n', 'SUMP 0.3 0.05 1 2\nTWIN\n'),
    }
    for name, text in cases.items():
        for version, source in [('main', root / 'out/twin/main-snapshot/src'), ('branch', root / 'src')]:
            directory = root / 'out/twin/parity' / name / version
            directory.mkdir(parents=True, exist_ok=True)
            (directory / 't.ins').write_text(text)
            (directory / 't.hkl').write_text(hkl)
            env = dict(os.environ, PYTHONPATH=str(source), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
            subprocess.run([sys.executable, '-m', 'takanawa', 't', '-t1'], cwd=directory,
                           env=env, stdout=subprocess.DEVNULL, check=True)
        for extension in ('res', 'lst', 'fcf'):
            texts = [(root / 'out/twin/parity' / name / version / ('t.' + extension)).read_text(encoding='latin-1')
                     for version in ('main', 'branch')]
            if extension != 'fcf':
                texts = [stable(text) for text in texts]
            print(name, extension, 'equal', texts[0] == texts[1], flush=True)
            if not texts[0] or texts[0] != texts[1]:
                raise AssertionError((name, extension))


if __name__ == '__main__':
    main()
