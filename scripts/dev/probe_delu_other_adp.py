"""Record three other ADP restraints in a triclinic cell."""
from pathlib import Path
import probe_restraints_survey as s
base=s.micro().replace('90 90 90','75 105 80',1)
hkl=s.probe.hkl_text(base,d_min=1.0,seed=14)
for kind in ('SIMU','ISOR','RIGU'):
 ins=s.shelxl.edited(base,add=['MORE 3',kind+' C1 > C5'],ls_cycles=0)
 s.run_one(Path('out/delu/other-adp'),kind.lower(),ins,hkl,reuse=True)
