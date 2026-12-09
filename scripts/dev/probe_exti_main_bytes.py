"""Compare non-EXTI file outputs with main at the same input."""
from pathlib import Path
import os, subprocess, sys
root=Path('out/exti/bytes').resolve(); root.mkdir(parents=True,exist_ok=True)
base=Path('out/exti/compare/t.ins').read_text().replace('EXTI .02\n','').replace('L.S. 40','L.S. 2')
hkl=Path('out/exti/compare/t.hkl').read_text()
for name,extra in [('list4','LIST 4\n'),('list6','LIST 6\n'),('restraint','DFIX 1.45 .02 C1 C2\n')]:
 for rev,path in [('branch',Path('src').resolve()),('main',Path('out/exti/main-src/src').resolve())]:
  d=root/name/rev;d.mkdir(parents=True,exist_ok=True);(d/'t.ins').write_text(base.replace('FVAR .8',extra+'FVAR .8'));(d/'t.hkl').write_text(hkl)
  env=os.environ | {'PYTHONPATH':str(path),'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'}
  with (d/'stdout').open('w') as out: subprocess.run([sys.executable,'-c',"from takanawa import job; job.run('t',threads=1)"],cwd=d,env=env,stdout=out,stderr=subprocess.STDOUT,check=True)
 for ext in ('res','lst','fcf'):
  def stable(p):
   return b'\n'.join(line for line in p.read_bytes().splitlines() if not any(x in line for x in (b'Memory required',b'memory for data reduction',b'Peak memory',b'CPU time',b'elapsed time',b'started at',b'finished at',b'threads on',b'Memory used',b'created by takanawa')))
  a,b=[stable(root/name/rev/('t.'+ext)) for rev in ('main','branch')]
  print(name,ext,'equal',a==b,flush=True)
