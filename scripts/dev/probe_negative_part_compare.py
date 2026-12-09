"""Compare independently generated synthetic negative PART structures."""
from pathlib import Path
import sys
from cctbx import uctbx
from takanawa.dev import compare
import eadp_synth as synth
import compare_eadp_exyz as report

synth.SYSTEMS['P 1 2/m 1'] = 'mono'

def case(kind, seed, aniso, damp=None, distance=.075, occupancy=None):
    symbol = 'P -1' if kind == 'centre' else 'P 1 2/m 1'
    cell, _, _ = synth.structure(symbol, seed, n=9)
    uc = uctbx.unit_cell(cell)
    cart = {'axis': (distance, 2.1, 0), 'centre': (distance * .6, distance * .6, distance * .52915), 'mirror': (2.1, distance, 2.4)}[kind]
    site = uc.fractionalize(cart)
    def edit(pairs):
        name, line = pairs[0]
        fields = line.split()
        fields[2:5] = ['%.7f' % x for x in site]
        if occupancy is not None:
            fields[5] = str(10 + occupancy)
        line = ' '.join(fields)
        if '=' in fields:
            line = line.replace(' = ', ' =\n  ')
        pairs[0] = (name, 'PART -1\n' + line + '\nPART 0')
        return pairs
    ins, _ = synth.ins(symbol, seed, n=9, aniso=aniso, edit=edit, ls=40, damp=damp)
    return ins, synth.hkl(ins, d_min=0.95, seed=seed)

def main(labels):
    out = Path('out/negative-part/compare')
    for label in labels:
        heldout = label.startswith('h_')
        kind = label.removeprefix('h_').removeprefix('t4_').split('_')[0]
        ins, hkl = case(kind, 11 if heldout else (4 if label.startswith('t4_') else 3), '_iso' not in label,
                        damp='0' if '_damp0' in label else None,
                        distance=.15 if '_far' in label else (.09 if heldout else .075))
        if label.endswith('_restr'):
            ins = ins.replace('FVAR ', 'DFIX 1.5 100 C2 C3\nFVAR ', 1)
        result = compare.compare(ins, hkl, out / label, mem='2g')
        (out / label / 'comparison.md').write_text(compare.format_comparison(result, all_rows=False))
        print(report.summary(label, result), flush=True)


if __name__ == '__main__':
    main(sys.argv[1:] or ['axis', 'centre', 'mirror'])
