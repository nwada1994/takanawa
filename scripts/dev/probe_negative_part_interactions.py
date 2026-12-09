"""Synthetic near-special PART interactions, tuning inputs only."""
from pathlib import Path
import sys
from takanawa.dev import compare, fourier_check, shelxl
from takanawa.shelx import build
import eadp_synth as synth
import probe_negative_part_compare as near
import probe_bond_table as bond_probe
import compare_eadp_exyz as cases

out = Path('out/negative-part/interactions')

def base_case(name):
    if name in ('negative_pair', 'mixed_pair'):
        ins, _ = cases._disorder(cases.P21C, 3, [], aniso=False)
        if name == 'negative_pair':
            ins = ins.replace('PART 1\n', 'PART -1\n')
        ins = ins.replace('PART 2\n', 'PART -2\n')
        return ins, synth.hkl(ins, d_min=.9, seed=3)
    ins, hkl = near.case('axis', 3, False)
    if name == 'restraint':
        m = build.build(ins)
        atoms = m.ins.atoms
        a, b = atoms[0], atoms[1]
        d = m.xray_structure.unit_cell().distance(
            m.xray_structure.scatterers()[0].site, m.xray_structure.scatterers()[1].site)
        ins = shelxl.edited(ins, add=[f'DFIX {d:.5f} .1 {a.name} {b.name}'])
    elif name == 'bond':
        ins = shelxl.edited(ins, add=['BOND', 'MORE 3'])
    elif name == 'peaks':
        ins = fourier_check.prepared(ins, cycles=40, peaks=5)
    return ins, hkl


def run(name):
    ins, hkl = base_case(name)
    if name == 'peaks':
        rows, xs, outputs = fourier_check.run(ins, hkl, out / name, name)
        peaks = fourier_check.takanawa_peaks(outputs)
        print(name, 'peaks', peaks.n_shelxl, peaks.n_takanawa,
              'wrong', peaks.n_wrong, 'misordered', len(peaks.misordered),
              'extrema outside', sum(not r.ok for r in rows), flush=True)
        return
    result = compare.compare(ins, hkl, out / name, mem='2g')
    (out / name / 'comparison.md').write_text(compare.format_comparison(result, all_rows=False))
    print(name, 'compared', sum(r.ok is not None for r in result.rows),
          'outside', len(result.failures), flush=True)
    if name == 'bond':
        model = build.build(ins)
        listing = (out / name / 'shelxl' / 'cmp.lst').read_text(encoding='latin-1')
        observed, _ = bond_probe.listing_graph(model.ins, listing)
        graph = model.bond_table()
        wanted = [{(r.index, r.operation) for r in graph.neighbours(i)}
                  for i in range(len(model.ins.atoms))]
        print(name, 'graph rows differing', sum(set(a) != b for a, b in zip(observed, wanted)), flush=True)


if __name__ == '__main__':
    for name in sys.argv[1:] or ('restraint', 'bond', 'peaks', 'negative_pair', 'mixed_pair'):
        run(name)
