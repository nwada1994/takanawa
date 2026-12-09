"""Check the exact RIGU reference and precision near its singular direction."""
from pathlib import Path
import re
import numpy as np
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/exact_parallel')
v = np.array([23., 37., 41.]); v /= np.linalg.norm(v)
a = np.cross(v, [1., 0., 0.]); a /= np.linalg.norm(a)
b = np.cross(v, a)
U = np.array([[.8,.4,.35],[.4,1.,.3],[.35,.3,1.2]])
for angle in (.002, .005, .01, .017):
    for j, direction in enumerate((a,-a,b,-b)):
        z = v*np.cos(angle)+direction*np.sin(angle)
        sites = p.SITES.copy(); sites[1] = sites[0]+1.45*z
        txt,hkl = p.micro_inputs(sites,{0:(1.1,1.3,1.5,.3,.35,.4),1:(.3,.3,.3,0,0,0)},1)
        name = f'a{angle}_{j}'
        p.survey.run_one(out,name,shelxl.edited(txt,ls_cycles=0,add=['MORE 3','RIGU C1 C2']),hkl,reuse=True)
        d = out/name
        coords = [np.array(list(map(float,l.split()[2:5])))*[14,15,16] for l in (d/'t.ins').read_text().splitlines() if re.match(r'^C[12] 1 ',l)]
        z = coords[1]-coords[0]; z /= np.linalg.norm(z)
        x = np.cross(z,v); x /= np.linalg.norm(x); y = np.cross(x,z)
        values = list(map(float,re.findall(r'^\s*(-?\d*\.\d+)\s+\d*\.\d+\s+RIGU\s+(?:zz|xz|yz).*$',(d/'t.lst').read_text(encoding='latin1'),re.M)))[:3]
        predicted = [z@U@z,x@U@z,y@U@z]
        print(name,'angle_deg',np.degrees(np.arccos(abs(z@v))),'values',values,'prediction',predicted,'max_error',max(abs(np.array(values)-predicted)),flush=True)
