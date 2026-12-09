"""Collect synthetic warning and naming cases for the listing survey."""
from pathlib import Path
import io
import json
import sys
import importlib.util
from takanawa import job
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]


def cases():
    spec = importlib.util.spec_from_file_location('listing_survey_probe', ROOT / 'tests/shelxl/probe.py')
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    base = probe.ins_text(ls_cycles=0)
    hkl = probe.hkl_text(base)
    yield 'npd', probe.npd_ins_text(ls_cycles=2), probe.npd_hkl_text()
    split = base.replace('0.020 0.022 0.024 0.002 0.004 0.001', '0.400 0.020 0.020 0 0 0')
    yield 'split', shelxl.edited(split, add=['BOND $H']), hkl
    short = base.replace('0.10000 0.20000 0.12000', '0.10100 0.20000 0.30000')
    yield 'short', shelxl.edited(short, add=['BOND $H']), hkl
    named = base.replace('CO1 5', 'RESI 1 LIG\nCO1 5').replace('HKLF 4', 'RESI 0\nHKLF 4')
    yield 'names', shelxl.edited(named, add=['BOND $H']), hkl
    long_names = base.replace('CO1 5', 'RESI 9999 LIG\nCO1 5').replace('C1 1 ', 'C123 1 ').replace('C2 1 ', 'PART 1\nC2 1 ').replace('C3 1 ', 'C3 1 ').replace('AFIX 137', 'PART 0\nAFIX 137').replace('HKLF 4', 'RESI 0\nHKLF 4')
    yield 'names_long', shelxl.edited(long_names, add=['BOND $H']), hkl


def main():
    for name, ins, hkl in cases():
        if len(sys.argv) > 1 and name not in sys.argv[1:]:
            continue
        for program in ('shelxl', 'takanawa'):
            dest = ROOT / 'out/listing-survey' / name / program
            dest.mkdir(parents=True, exist_ok=True)
            (dest / 't.ins').write_text(ins, encoding='latin-1')
            (dest / 't.hkl').write_text(hkl, encoding='latin-1')
            for suffix in ('lst', 'res', 'fcf'):
                (dest / ('t.' + suffix)).unlink(missing_ok=True)
            if program == 'shelxl':
                p = shelxl.run(dest, 't', flags=('-t1',), mem='2g', timeout=240)
                text = p.stdout + p.stderr
                status = p.returncode
            else:
                stream = io.StringIO()
                status = job.run(str(dest / 't'), threads=1, stream=stream)
                text = stream.getvalue()
            (dest / 'stdout.txt').write_text(text)
            lst_path, res_path = dest / 't.lst', dest / 't.res'
            lst = lst_path.read_text(encoding='latin-1') if lst_path.exists() else ''
            res = res_path.read_text(encoding='latin-1') if res_path.exists() else ''
            result = {'exit': status, 'refined': status == 0 and bool(res.strip()) and 'R1 =' in lst,
                      'warnings': [line.strip() for line in text.splitlines() if line.strip().startswith('**')]}
            (dest / 'status.json').write_text(json.dumps(result, indent=2)+'\n')
            print(name, program, result, flush=True)

if __name__ == '__main__':
    main()
