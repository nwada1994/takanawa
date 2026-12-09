"""Compare the four pre-registered independent warning cases once."""
from pathlib import Path
import sys

sys.path.insert(0, 'tests/shelxl')
import npd_scenarios as npd
import probe


def main():
    original = probe.npd_axis_ins_text(ls_cycles=0, physical=True)
    lines = original.splitlines()
    for i, line in enumerate(lines):
        words = line.split()
        if words and words[0] in ('C1', 'SP1'):
            lines[i] = ' '.join(words[:6]) + ' 0.30000 0.05000 ='
            lines[i + 1] = ' 0.02000 0 0 0'
        elif words and words[0] == 'C2':
            lines[i] = ' '.join(words[:6]) + ' 0.03000 0.02000 ='
            lines[i + 1] = ' -0.00100 0 0 0'
    ins = '\n'.join(lines) + '\n'
    for seed in (31, 47, 83, 109):
        dest = Path('out/warnings/independent_seed_%d' % seed).resolve()
        dest.mkdir(parents=True, exist_ok=True)
        runs = npd.run_both(ins, probe.hkl_text(original, seed=seed), dest)
        for name, (stdout, lst, _) in runs.items():
            rows = [line for line in lst.splitlines() if 'may be split into' in line
                    and 'Warning:' not in line]
            print(seed, name, 'summary', npd.summary_line(lst), 'npd', npd.npd_atoms(lst),
                  'split rows', rows, flush=True)


if __name__ == '__main__':
    main()
