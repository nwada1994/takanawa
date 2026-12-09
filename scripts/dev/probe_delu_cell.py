"""Check DELU projected-U values for non-orthogonal cells."""
from pathlib import Path
import re
import numpy as np
import probe_restraints_survey as survey
from cctbx import adptbx
from takanawa.shelx import build

for name, cell in [('monoclinic','14 15 16 90 105 90'), ('triclinic','14 15 16 75 105 80')]:
    text = survey.micro().replace('14 15 16 90 90 90',cell)
    hkl = survey.probe.hkl_text(text,d_min=1.0,seed=14)
    ins = survey.shelxl.edited(text,add=['MORE 3','DELU C1 > C5'],ls_cycles=0)
    out = Path('out/delu/cell')
    survey.run_one(out,name,ins,hkl)
    xs = build.build(text).xray_structure
    orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3,3)
    rows = re.findall(r'^\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+DELU\s+(C\d+)\s+(C\d+)', (out/name/'t.lst').read_text(encoding='latin-1'),re.M)
    if len(rows) != 8: raise RuntimeError((name,rows))
    errors=[[], [], []]
    for error, sigma, a, b in rows:
        i,j = int(a[1:])-1,int(b[1:])-1
        sc = xs.scatterers(); d = orth @ (np.array(sc[i].site)-np.array(sc[j].site)); d /= np.linalg.norm(d)
        us=[]
        for k in (i,j):
            u=adptbx.u_star_as_u_cart(xs.unit_cell(),sc[k].u_star)
            us.append(np.array([[u[0],u[3],u[4]],[u[3],u[1],u[5]],[u[4],u[5],u[2]]]))
        cifs=[]
        for k in (i,j):
            u=adptbx.u_star_as_u_cif(xs.unit_cell(),sc[k].u_star)
            cifs.append(np.array([[u[0],u[3],u[4]],[u[3],u[1],u[5]],[u[4],u[5],u[2]]]))
        fractional=np.array(sc[i].site)-np.array(sc[j].site)
        fractional /= np.linalg.norm(fractional)
        values=(d@(us[0]-us[1])@d, d@(cifs[0]-cifs[1])@d,
                fractional@(cifs[0]-cifs[1])@fractional)
        for residual, value in zip(errors, values):
            residual.append(abs(float(error)-value))
    print(name, 'max printed errors', [max(e) for e in errors],flush=True)
