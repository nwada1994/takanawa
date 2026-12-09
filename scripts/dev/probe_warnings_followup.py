"""Run the owner-approved follow-up cases on adjustment data."""
from pathlib import Path
import re
import sys

sys.path.insert(0, 'tests/shelxl')
import probe
from takanawa import job, weighting
from takanawa.dev import shelxl


def run(name, ins, hkl):
    path = Path('out/warnings/followup_' + name).resolve()
    path.mkdir(parents=True, exist_ok=True)
    (path / 't.ins').write_text(ins, encoding='latin-1')
    (path / 't.hkl').write_text(hkl, encoding='latin-1')
    p = shelxl.run(path, 't', flags=('-t1',), mem='2g')
    lst = (path / 't.lst').read_text(encoding='latin-1')
    print(name, 'exit', p.returncode, flush=True)
    for line in lst.splitlines():
        if any(s in line for s in ('correction may be required', 'appear excessive', 'Recommended weighting', 'GooF', '             K ')):
            print(line, flush=True)
    return path


def main():
    source = Path('out/warnings/exti_baseline')
    ins = (source / 't.ins').read_text(encoding='latin-1')
    hkl = (source / 't.hkl').read_text()
    for a in (0.01, 0.20):
        changed = re.sub(r'(?im)^WGHT\s+[^\n]*', 'WGHT %.2f 0' % a, ins)
        run('exti_wght_' + str(a), changed, hkl)
    ins = probe.npd_axis_ins_text(ls_cycles=0, physical=True)
    for seed in (17, 23):
        hkl = probe.hkl_text(ins, seed=seed)
        path = run('weight_seed_' + str(seed), ins, hkl)
        result = job.refine_files(path / 't.ins', strict=True)
        fo, sig, fc, k, n = weighting._data(result.refinement)
        g = weighting._Groups(weighting.fc_groups(fc), fo / k, sig / k, fc, n)
        print('takanawa', seed, 'scale', k, 'uncapped', weighting.search(g), flush=True)

if __name__ == '__main__':
    main()
