"""Compare a metric-preserving synthetic twin refinement with SHELXL."""

from pathlib import Path
import random
import sys

import numpy as np
from probe_twin_synth import case
from takanawa import fourier_data, reflections
from takanawa.dev import shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build
from takanawa.twin import integer_components


def make_input(variant='plain'):
    ins, hkl = case(79, .3, cycles=40)
    ins = ins.replace('6.308 8.146 6.466', '6.308 6.308 6.466')
    ins = ins.replace('TWIN\nBASF 0.2', 'TWIN 0 1 0 1 0 0 0 0 -1 2\nBASF 0.2')
    if variant == 'fixed':
        ins = ins.replace('BASF 0.2\n', '')
    elif variant == 'sump':
        ins = ins.replace('TWIN ', 'SUMP 0.3 0.05 1 2\nTWIN ')
    elif variant == 'damp':
        ins = ins.replace('TWIN ', 'DAMP 5 10\nTWIN ')
    elif variant != 'plain':
        raise ValueError(variant)
    model = build.build(ins)
    xs = model.xray_structure
    indices = [tuple(int(line[i:i+4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
    twin = [(h[1], h[0], -h[2]) for h in indices]
    factors, _ = fourier_data.structure_factors(indices, xs.crystal_symmetry(), xs)
    twins, _ = fourier_data.structure_factors(twin, xs.crystal_symmetry(), xs)
    intensity = .7 * np.abs(np.asarray(factors)) ** 2 + .3 * np.abs(np.asarray(twins)) ** 2
    intensity *= 3000 / max(intensity)
    rng = random.Random(79)
    lines = []
    for h, value in zip(indices, intensity):
        sigma = .03 * abs(value) + 2
        lines.append('%4d%4d%4d%8.2f%8.2f' % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append('   0   0   0    0.00    0.00')
    hkl = '\n'.join(lines) + '\n'
    return ins, hkl


def main():
    ins, hkl = make_input()
    model = build.build(ins)
    path = Path('out/twin/general-refine')
    path.mkdir(parents=True, exist_ok=True)
    (path / 'cmp.ins').write_text(ins)
    (path / 'cmp.hkl').write_text(hkl)
    result = shelxl.run(path, 'cmp', flags=('-t1',), mem='2g')
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    parsed = shelxl.read_listing((path / 'cmp.lst').read_text(encoding='latin-1'))
    raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    component = integer_components((0, 1, 0, 1, 0, 0, 0, 0, -1), 2, [.2])
    refinement = Refinement(model, fo, twin_components=component, may_parallelise=False)
    refinement.evaluate()
    refinement.run(40)
    stats = refinement.evaluate()
    print('SHELXL BASF', parsed.parameters.get('BASF 1'), 'takanawa', component[0].value)
    print('takanawa final BASF row', refinement.cycles[-1].basf_row)
    print('SHELXL wR2', parsed.wr2, 'takanawa', stats.wr2)
    print('SHELXL parameters', parsed.n_parameters, 'takanawa', refinement.n_parameters)
    coords = {atom.name.upper(): atom.values[:3] for atom in parsed.atoms}
    differences = []
    for atom, scatterer in zip(model.ins.atoms, refinement.stored_structure().scatterers()):
        if atom.label.upper() in coords:
            differences.extend(abs(a - b) for a, b in zip(coords[atom.label.upper()], scatterer.site))
    print('maximum fractional coordinate difference', max(differences, default=float('nan')))
    print('cycles', len(refinement.cycles))


if __name__ == '__main__':
    if len(sys.argv) == 1:
        main()
    else:
        from takanawa.dev import compare
        variant = sys.argv[1]
        ins, hkl = make_input(variant)
        report = compare.compare(ins, hkl, Path('out/twin/two-compare') / variant,
                                 mem='2g', experimental_twin=True)
        print(compare.format_comparison(report), flush=True)
