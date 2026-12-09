"""Compare candidate RIGU projections in monoclinic and triclinic cells."""
from pathlib import Path
import re
import numpy as np
import probe_restraint_weight_rule as p
from cctbx import adptbx
from takanawa.dev import shelxl

root = Path('out/rigu/cells')
u = {0:(.4,.3,.2,.05,.08,.12), 1:(.1,.08,.09,-.02,-.01,-.03)}
for cell, direction in [('90 90 90',(1,0,0)), ('90 110 90',(1,0,0)),
                        ('75 105 80',(1,0,0)), ('90 110 90',(0,1,0)),
                        ('90 110 90',(0,0,1)), ('90 110 90',(1,2,3))]:
    direction=np.asarray(direction,float); direction/=np.linalg.norm(direction)
    sites=p.SITES.copy(); sites[1]=sites[0]+1.45*direction
    text = p.micro_text(sites, u).replace('90 90 90', cell, 1)
    hkl, scale = p.make_data(text, 1)
    text = re.sub(r'^FVAR .*$', f'FVAR {np.sqrt(scale):.6f}', text, flags=re.M)
    tag = cell.replace(' ', '_')+'_'+''.join(str(int(x)) for x in np.rint(direction*3))
    p.survey.run_one(root, tag, shelxl.edited(text, ls_cycles=0,
                     add=['MORE 3','RIGU .004 .004 C1 C2']), hkl)
    lst = (root/tag/'t.lst').read_text(encoding='latin-1')
    rows = re.findall(r'([-\d.]+)\s+([-\d.]+)\s+RIGU\s+(zz|xz|yz)\s+C1\s+C2',lst)
    xs = p.base.build.build(text).xray_structure
    uc = xs.unit_cell(); sites = np.array(xs.sites_cart())
    z = sites[1]-sites[0]; distance=np.linalg.norm(z); z /= distance
    x=np.cross(z,[1,1.60869208,1.78260373]); x/=np.linalg.norm(x); y=np.cross(x,z)
    def matrix(sc):
        a,b,c,d,e,f = adptbx.u_star_as_u_cart(uc,sc.u_star)
        return np.array([[a,d,e],[d,b,f],[e,f,c]])
    du=matrix(xs.scatterers()[0])-matrix(xs.scatterers()[1])
    lengths=np.array(uc.parameters()[:3]); recip=np.array(uc.reciprocal().parameters()[:3])
    t=1/np.sqrt(np.mean(lengths*recip)); D=np.diag([t,t,1])
    print(tag, 'rows',rows,'distance',distance,'t',t,flush=True)
    for name,axes in [('cart',(z,x,y)),('D both',(D@z,D@x,D@y)),
                      ('D z',(D@z,x,y))]:
        zz,xx,yy=axes
        print(name,[float(w@du@zz) for w in (zz,xx,yy)],flush=True)
