"""A tuning case with a negative PART riding parent close to a twofold axis."""
from cctbx import uctbx

import eadp_synth as synth


def case(hydrogen_near=False):
    symbol, seed = 'P 1 2/m 1', 3
    synth.SYSTEMS[symbol] = 'mono'
    cell, _, _ = synth.structure(symbol, seed, n=7, chain=True, elements=('C',))
    uc = uctbx.unit_cell(cell)

    def edit(pairs):
        original = [float(x) for x in pairs[1][1].split()[2:5]]
        # The second translation puts one idealised H, rather than its parent,
        # about 0.075 A from the axis.
        target = uc.fractionalize((-.3333, 4., -.2151) if hydrogen_near else (.075, 4., 0.))
        delta = [target[i] - original[i] for i in range(3)]
        for k, (name, line) in enumerate(pairs):
            fields = line.split()
            fields[2:5] = ['%.7f' % (float(fields[2+i]) + delta[i]) for i in range(3)]
            line = ' '.join(fields)
            if k == 1:
                line = 'PART -1\n' + line + '\nPART 0'
            pairs[k] = name, line
        return pairs

    ins, _ = synth.ins(symbol, seed, n=7, chain=True, pool=('C',), elements=('C', 'H'),
                       aniso=False, edit=edit, instructions=['HFIX 23 {2}'], ls=40)
    return ins, synth.hkl(ins, d_min=.95, seed=seed)
