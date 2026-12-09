"""Search a bounded COD sample for negative PART atoms near symmetry."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen
from cctbx import crystal
from takanawa.dev import cifref
from takanawa.shelx import build, insfile

out = Path('out/negative-part/cod-search')
out.mkdir(parents=True, exist_ok=True)

def inspect(number):
    path = out / f'{number}.cif'
    try:
        with urlopen(f'https://www.crystallography.net/cod/{number}.cif', timeout=20) as f:
            data = f.read()
        if b'_shelx_res_file' not in data or b'_shelx_hkl_file' not in data or b'PART -' not in data.upper():
            return (number, 'no candidate')
        path.write_bytes(data)
        dep = cifref.read_deposit(path)
        ins = insfile.read(dep.res_text)
        cs = build.crystal_symmetry(ins)
        settings = crystal.special_position_settings(cs, min_distance_sym_equiv=.4)
        near = []
        for atom in ins.atoms:
            if atom.part >= 0:
                continue
            site = tuple(c.value(ins.fvar) for c in atom.site)
            sym = settings.site_symmetry(site=site)
            if not sym.is_point_group_1():
                dist = cs.unit_cell().distance(site, sym.exact_site())
                near.append((atom.label, atom.part, round(dist, 4), atom.is_isotropic))
        if not near:
            path.unlink()
        return (number, near or 'negative PART but not near')
    except Exception as error:
        return (number, f'{type(error).__name__}: {error}')

with ThreadPoolExecutor(max_workers=4) as pool:
    for result in pool.map(inspect, range(2022950, 2023050)):
        print(result, flush=True)
