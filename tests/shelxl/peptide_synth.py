"""A small made-up chain of residues for the comparisons of relative residues (`_+`, `_-`) with shelxl and for the unit
tests (no real structure): N, CA, C, O, CB in each residue (GLY has no CB), P-1."""
import random

CELL = (24., 12., 13., 90., 90., 90.)
SFAC = {'C': 1, 'N': 3, 'O': 4}
ATOMS = (('N', 'N', (0., 0., 0.)), ('CA', 'C', (1.46, 0., 0.)), ('C', 'C', (2.0, 1.42, 0.)), ('O', 'O', (1.3, 2.43, .1)),
         ('CB', 'C', (1.98, -.78, 1.2)))


def _line(name, sfac, xyz, sof=11., u='.03'):
    return '%-4s %d %.5f %.5f %.5f %.1f %s' % ((name, sfac) + tuple(x / c for x, c in zip(xyz, CELL)) + (sof, u))


def chain(numbers=(11, 12, 13, 14), classes=('ALA', 'GLY', 'ALA', 'ALA'), anisotropic=False, water=False, spacing=2.8,
          seed=1):
    """The RESI lines and atoms of residues with these numbers, in this order in the file."""
    rng = random.Random(seed)
    lines = []
    for number, cls in zip(numbers, classes):
        lines.append('RESI %d %s' % (number, cls))
        shift = spacing * (number - min(numbers))
        for name, element, (x, y, z) in ATOMS:
            if cls == 'GLY' and name == 'CB':
                continue
            xyz = [v + rng.uniform(-.05, .05) for v in (x + shift, y + 3., z + 3.)]
            u = '.031 .029 .030 .001 .002 .001' if anisotropic else '.03'
            lines.append(_line(name, SFAC[element], xyz, u=u))
    if water:
        # on the centre of inversion at 1/2 1/2 1/2, and one off it
        lines += ['RESI %d HOH' % (max(numbers) + 1), _line('O', 4, (12., 6., 6.5), sof=10.5),
                  'RESI %d HOH' % (max(numbers) + 2), _line('O', 4, (13.5, 6.5, 7.))]
    lines.append('RESI 0')
    return lines


def text(instructions, cycles=1, **atoms):
    return '\n'.join(['TITL chain of residues', 'CELL .71073 %.3f %.3f %.3f %g %g %g' % CELL,
                      'ZERR 2 .002 .002 .002 0 0 0', 'LATT 1', 'SFAC C H N O', 'UNIT 40 40 20 20',
                      'L.S. %d' % cycles, 'MORE 3', 'WGHT .1', 'FVAR 1.0', *instructions, *chain(**atoms),
                      'HKLF 4', 'END', ''])
