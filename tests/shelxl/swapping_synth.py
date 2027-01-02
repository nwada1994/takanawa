"""A made-up =CH2 or CH3 on an atom CA with the substituents N and C, where N is the nearer at the start and C is the
nearer in the structure that the data are from, so that the order of the two changes during the refinement."""
import numpy as np

import probe

CELL = 12.
CA = np.array([5., 5., 5.])


def _unit(v):
    return v / np.linalg.norm(v)


def _atoms(length_n, length_c):
    n, c = (CA + length * np.array([np.cos(np.radians(a)), np.sin(np.radians(a)), 0.])
            for a, length in ((120, length_n), (240, length_c)))
    atoms = [('CA', 1, CA, .03), ('CB', 1, CA + 1.33 * _unit(np.array([1., 0, .12])), .04), ('N', 3, n, .035),
             ('C', 1, c, .035), ('O', 4, c + 1.23 * _unit(np.array([.5, -.86, .1])), .04),
             ('C9', 1, n + 1.46 * _unit(np.array([.5, .86, .2])), .045)]
    return ['%-3s %d %.5f %.5f %.5f 11 %.3f' % ((name, sfac) + tuple(xyz / CELL) + (u,)) for name, sfac, xyz, u in atoms]


def text(atoms, instruction, cycles=10):
    return '\n'.join(['TITL substituents', 'CELL .71073 12 12 12 90 90 90', 'ZERR 2 .001 .001 .001 0 0 0', 'LATT -1',
                      'SFAC C H N O', 'UNIT 20 20 10 10', 'L.S. %d' % cycles, 'WGHT .1', 'FVAR 1', instruction]
                     + atoms + ['HKLF 4', 'END', ''])


def job(instruction):
    """(.ins, .hkl) of the refinement of the start model against the data of the other one."""
    truth = text(_atoms(1.47, 1.40), 'HFIX 93 CB', cycles=0)
    return text(_atoms(1.40, 1.50), instruction), probe.hkl_text(truth, d_min=.8, seed=2)


def hydrogens(res):
    """{name: fractional coordinates} of the hydrogen atoms of a .res."""
    return {line.split()[0]: np.array([float(v) for v in line.split()[2:5]])
            for line in res.splitlines() if line.startswith('H') and not line.startswith(('HKLF', 'HFIX'))}
