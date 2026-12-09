"""Observe SADI group expansion for residues and alternate parts."""
import json
from pathlib import Path
import probe_dfix_weights as p

OUT = Path('out/sadi/scope')


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    base = p.micro()
    residues = base.replace('C1 1', 'RESI 1 LIG\nC1 1').replace('C4 1', 'RESI 2 LIG\nC1 1').replace('C5 1', 'C2 1').replace('C6 1', 'C3 1')
    parts = base.replace('C1 1', 'PART 1\nC1 1').replace('C3 1', 'PART 2\nC1 1 .21 .27 .31 11 .03\nC2 1 .32 .37 .42 11 .04\nPART 0\nC3 1')
    cases = [(f'res_{suffix}', residues, [f'SADI_{suffix} .02 C1 C2 C2 C3']) for suffix in ('1', 'LIG', '*')]
    cases += [('parts', parts, ['SADI .02 C1 C2 C3 C4'])]
    results = []
    for name, text, lines in cases:
        hkl = p.data(text)
        current = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'DAMP .7 0.000000001'] + lines)
        summary = p.survey.run_one(OUT, name, current, hkl, True)
        lst = (OUT/name/'t.lst').read_text(encoding='latin-1')
        section = lst.split('Sigma and equivalent (non)bonds for SAME, SADI and NCSY', 1)[1].split('\n\n', 1)[0].strip()
        results.append(dict(case=name, groups=section, summary=summary))
        (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, section, flush=True)


if __name__ == '__main__':
    main()
