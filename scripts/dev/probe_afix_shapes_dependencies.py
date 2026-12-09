"""Compare legacy rigid groups with external riding-hydrogen parents."""
import math
from pathlib import Path
from cctbx import uctbx
from takanawa.dev import compare
from probe_afix_shapes_compare import case
import eadp_synth


def make_case(methoxy):
    text, _ = case(6, 6, 'P -1', 74, .0)
    text = text.replace('SFAC C\n', 'SFAC C H O\nDISP $H 0 0 0\nDISP $O .0106 .0060 0\n')
    text = text.replace('UNIT 22', 'UNIT 24 8 2' if methoxy else 'UNIT 24 6 0')
    text = text.replace('AFIX 66', 'AFIX 6')
    uc = uctbx.unit_cell((18, 20, 22, 90, 101, 90))
    def atom(name, sfac, xyz):
        return '%s %d %.8f %.8f %.8f 11 .04' % (name, sfac, *uc.fractionalize(xyz))
    if methoxy:
        angle = 2 * math.pi / 3
        direction = (math.cos(angle), math.sin(angle))
        oxygen = (7 + 2.75*direction[0], 8 + 2.75*direction[1], 10)
        carbon = (oxygen[0] + 1.15*direction[0] - .8*direction[1],
                  oxygen[1] + 1.15*direction[1] + .8*direction[0], 10)
        prefix = '\n'.join([atom('C12', 1, carbon), 'AFIX 33',
                           'H12A 2 0 0 0 11 -1.2', 'H12B 2 0 0 0 11 -1.2',
                           'H12C 2 0 0 0 11 -1.2', 'AFIX 0', atom('O1', 3, oxygen)])
        text = text.replace('AFIX 6\n', prefix + '\nAFIX 6\n')
        text = text.replace('AFIX 0\nC7', 'AFIX 43\nH6 2 0 0 0 11 -1.2\nAFIX 0\nC7')
    else:
        carbon = (9.91, 8, 10)
        extra = '\n'.join([atom('C12', 1, carbon), 'AFIX 137',
                           'H12A 2 0 0 0 11 -1.5', 'H12B 2 0 0 0 11 -1.5',
                           'H12C 2 0 0 0 11 -1.5', 'AFIX 0'])
        text = text.replace('HKLF 4', extra + '\nHKLF 4')
    return text, eadp_synth.hkl(text, d_min=1.0, seed=1074)


if __name__ == '__main__':
    for mode in (True, False):
        text, hkl = make_case(mode)
        result = compare.compare(text, hkl, Path('out/afix-shapes/dependency-review') / str(mode), mem='2g')
        print(mode, compare.format_comparison(result), flush=True)
