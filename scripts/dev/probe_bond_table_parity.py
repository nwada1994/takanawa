"""Prepare common inputs and snapshot refinements with each source tree.

Use --prepare once, then run the existing snapshot helper with each PYTHONPATH.
This script writes only beneath its requested output, inside this worktree.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from takanawa.dev import cifref, shelxl
from takanawa.shelx import lexer

from probe_restraint_names_parity import snapshot, verify

ROOT = Path(__file__).resolve().parents[2]


def prepare(output):
    cod = ROOT/'tests/data/cod'
    paths = sorted(cod.glob('*.cif'))+[cod/'extra/1572657.cif']
    holdouts = [cod/'extra'/(name+'.cif') for name in ('1569231','1569852','2022795','2023082')]
    holdouts += [ROOT/'tests/data'/(name+'.cif') for name in ('2333601','2506278')]
    for group, files in (('cod', paths), ('holdout', holdouts)):
        for path in files:
            dep = cifref.read_deposit(path)
            # Keep the same pre-existing refusal policy in both trees. FLAT and
            # SAME are outside this step, so remove them from refinement parity.
            text = shelxl.with_disp(shelxl.edited(dep.res_text, drop={'ACTA','FLAT','SAME'},
                                                 ls_cycles=10), dep.reference.dispersion)
            directory = output/group/path.stem/'takanawa'
            directory.mkdir(parents=True, exist_ok=True)
            (directory/(path.stem+'.ins')).write_text(text, encoding='latin-1')
            (directory/(path.stem+'.hkl')).write_text(dep.hkl_text, encoding='latin-1')
            assert not any(r.keyword == 'ACTA' for r in lexer.lex(text))
            print(group, path.stem, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path)
    parser.add_argument('second', type=Path, nargs='?')
    parser.add_argument('--prepare', action='store_true')
    parser.add_argument('--compare', action='store_true')
    args = parser.parse_args()
    if args.prepare:
        prepare(args.first)
    elif args.compare:
        verify(args.first, args.second)
    else:
        snapshot(args.first, args.second)


if __name__ == '__main__':
    main()
