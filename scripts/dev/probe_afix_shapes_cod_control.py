"""Compare the COD example using the existing generic rigid-group path."""
import re
import math
from pathlib import Path

from takanawa.dev import cifref, compare, shelxl
from takanawa.shelx import build, insfile


def main():
    deposit = cifref.read_deposit('tests/data/cod/stage3/2023025.cif')
    zero = shelxl.with_disp(shelxl.edited(deposit.res_text, drop=('ACTA', 'DELU'),
                                         ls_cycles=0), deposit.reference.dispersion)
    directory = Path('out/afix-shapes/cod-2023025-zero')
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 'job.ins').write_text(zero)
    (directory / 'job.hkl').write_text(deposit.hkl_text)
    shelxl.run(directory, 'job', flags=('-t1',), mem='2g', timeout=120)
    reference = insfile.read((directory / 'job.res').read_text())
    model = build.build(zero)
    uc = model.xray_structure.unit_cell()
    scatterers = model.xray_structure.scatterers()
    for group in model.ins.afix_groups:
        if group.mn != 66:
            continue
        differences = [math.dist(uc.orthogonalize(scatterers[i].site),
                                 uc.orthogonalize(tuple(c.written for c in reference.atoms[i].site)))
                       for i in group.atoms]
        print('COD initial', model.ins.atoms[group.atoms[0]].label,
              'max_A', max(differences), flush=True)
    text = shelxl.edited(deposit.res_text, drop=('ACTA', 'DELU'), ls_cycles=60)
    text = re.sub(r'(?im)^(AFIX\s+)66(?=\s|$)', r'\g<1>6', text)
    text = re.sub(r'(?im)^(AFIX\s+)65(?=\s|$)', r'\g<1>5', text)
    text = shelxl.with_disp(text, deposit.reference.dispersion)
    result = compare.compare(text, deposit.hkl_text,
                             Path('out/afix-shapes/cod-2023025-rigid'), mem='2g')
    print(compare.format_comparison(result), flush=True)


if __name__ == '__main__':
    main()
