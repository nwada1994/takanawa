"""Collect independent paired listings for the output inventory, sequentially."""
from pathlib import Path
import io
import json
import sys
from takanawa import job
from takanawa.dev import cifref, shelxl

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'out/listing-survey'
CASES = {
    'dfix_only': ('1573263', 0, ['DFIX 1.8 0.02 C1 C2']),
    'dang_only': ('1573263', 0, ['DANG 2.5 0.04 C1 C3']),
    'plan0': ('1573263', 2, ['FMAP 2', 'PLAN 0']),
    'plan_negative': ('1573263', 2, ['FMAP 2', 'PLAN -5']),
    'centro': ('1573263', 2, []),
    'noncentro': ('2244206', 2, []),
    'bond': ('1573263', 2, ['BOND']),
    'bond_h': ('1573263', 2, ['BOND $H', 'CONF', 'HTAB']),
    'bond_ls0': ('1573263', 0, ['BOND']),
    'fmap_plan': ('1573263', 2, ['FMAP 2', 'PLAN 10', 'LIST 6']),
    'list4': ('1573263', 2, ['LIST 4', 'ACTA']),
    'more0': ('1573263', 2, ['MORE 0', 'DFIX 1.8 0.02 C1 C2', 'DANG 2.5 0.04 C1 C3', 'SADI 0.02 C1 C2 C2 C3', 'RIGU']),
    'more1': ('1573263', 2, ['MORE 1', 'DFIX 1.8 0.02 C1 C2', 'DANG 2.5 0.04 C1 C3', 'SADI 0.02 C1 C2 C2 C3', 'RIGU']),
    'more2': ('1573263', 2, ['MORE 2', 'DFIX 1.8 0.02 C1 C2', 'DANG 2.5 0.04 C1 C3', 'SADI 0.02 C1 C2 C2 C3', 'RIGU']),
    'more3': ('1573263', 2, ['MORE 3', 'DFIX 1.8 0.02 C1 C2', 'DANG 2.5 0.04 C1 C3', 'SADI 0.02 C1 C2 C2 C3', 'RIGU']),
    'merge': ('2244206', 2, ['MERG 4']),
    'eqiv': ('1573263', 0, ['EQIV $1 -X, -Y, -Z', 'BOND']),
    'symbond': ('1573263', 0, ['BOND $H', 'DFIX 2.5 0.02 C1 C2_$1']),
    'noncentro_bond': ('2244206', 2, ['BOND $H', 'FMAP 2', 'PLAN 5']),
    'ls0_more3': ('1573263', 0, ['MORE 3', 'BOND', 'DFIX 1.8 0.02 C1 C2', 'DANG 2.5 0.04 C1 C3']),
    'list4_only': ('1573263', 2, ['LIST 4', 'FMAP 2', 'PLAN 0']),
    'ccdc': ('2333601', 0, ['BOND', 'MORE 3']),
    'exti': ('1573263', 2, ['EXTI 1']),
}

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for case, (source, cycles, add) in CASES.items():
        if len(sys.argv) > 1 and case not in sys.argv[1:]:
            continue
        path = ROOT / 'tests/data' / (('cod/' if source != '2333601' else '') + source + '.cif')
        dep = cifref.read_deposit(path)
        ins = shelxl.edited(dep.res_text, drop=('ACTA', 'BOND', 'CONF', 'HTAB', 'MORE', 'LIST', 'FMAP', 'PLAN', 'MERG', 'EXTI'), ls_cycles=cycles, add=add)
        if case == 'ccdc':
            ins = shelxl.edited(ins, drop=('AFIX',))
        for program in ('shelxl', 'takanawa'):
            dest = OUT / case / program
            dest.mkdir(parents=True, exist_ok=True)
            (dest/'t.ins').write_text(ins, encoding='latin-1')
            (dest/'t.hkl').write_text(dep.hkl_text, encoding='latin-1')
            for suffix in ('lst', 'res', 'fcf'):
                (dest/('t.'+suffix)).unlink(missing_ok=True)
            if program == 'shelxl':
                p = shelxl.run(dest, 't', flags=('-t1',), mem='2g', timeout=240)
                stdout = p.stdout + p.stderr
                status = p.returncode
            else:
                stream = io.StringIO()
                status = job.run(str(dest/'t'), threads=1, stream=stream)
                stdout = stream.getvalue()
            (dest/'stdout.txt').write_text(stdout)
            lst = (dest/'t.lst').read_text(encoding='latin-1') if (dest/'t.lst').exists() else ''
            res = (dest/'t.res').read_text(encoding='latin-1') if (dest/'t.res').exists() else ''
            summary = {'exit': status, 'finished': 'Total elapsed time:' in stdout,
                       'refined': bool(res.strip()) and 'R1 =' in lst,
                       'errors': [s.strip() for s in stdout.splitlines() if s.strip().startswith('**')]}
            (dest/'status.json').write_text(json.dumps(summary, indent=2)+'\n')
            print(case, program, summary, flush=True)

if __name__ == '__main__':
    main()
