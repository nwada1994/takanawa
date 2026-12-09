"""Exploratory fitted AFIX groups interrupted by riding hydrogens."""
import re
from pathlib import Path

from takanawa.dev import compare
from takanawa.shelx import build, insfile, policy
import eadp_synth
from probe_afix_shapes_compare import case


def make_case(interrupted, n=6, symbol='P -1', seed=None):
    actual_seed = seed or (73 if interrupted else 74)
    text, _ = case(6, n, symbol, actual_seed, .12)
    text = text.replace('SFAC C\n', 'SFAC C H\nDISP $H 0 0 0\n')
    text = re.sub(r'(?m)^(UNIT\s+[^\n]+)$',
                  lambda m: m.group(1) + (' 2' if symbol == 'P -1' else ' 4'), text)
    lines = []
    for line in text.splitlines():
        lines.append(line)
        if line.startswith('C2 ') and interrupted:
            lines.extend(('AFIX 43', 'H2 2 0 0 0 11 -1.2', 'AFIX 65'))
        if line.startswith('C6 ') and not interrupted:
            lines.extend(('AFIX 43', 'H6 2 0 0 0 11 -1.2'))
    text = '\n'.join(lines) + '\n'
    return text, eadp_synth.hkl(text, d_min=1.0, seed=actual_seed + 1000)


def main():
    check = policy.check

    def exploratory_check(ins):
        verdict = check(ins)
        verdict.errors[:] = [e for e in verdict.errors
                             if not e.startswith(('takanawa does not fit this AFIX 66 group',
                                                  'takanawa does not fit this AFIX 69 group'))]
        return verdict

    policy.check = exploratory_check
    try:
        for n in (6, 9):
            for interrupted in (True, False):
                text, hkl = make_case(interrupted, n, 'P 1 21/c 1',
                                      115 if interrupted else 116)
                model = build.build(text)
                name = f'{n}_{interrupted}'
                print('CASE', name, 'unsupported', model.unsupported, flush=True)
                result = compare.compare(text, hkl,
                                         Path('out/afix-shapes/hydrogens-holdout') / name,
                                         mem='2g')
                print(compare.format_comparison(result), flush=True)
    finally:
        policy.check = check


if __name__ == '__main__':
    main()
