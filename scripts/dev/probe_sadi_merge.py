"""Observe multi-instruction SADI group merging."""
import json
from pathlib import Path
import probe_dfix_weights as p

OUT = Path('out/sadi/merge')
CASES = {
    'transitive': ['SADI .02 C1 C2 C2 C3', 'SADI .02 C2 C3 C3 C4', 'SADI .02 C3 C4 C3 C5'],
    'bridge': ['SADI .02 C1 C2 C2 C3', 'SADI .02 C3 C4 C3 C5', 'SADI .02 C2 C3 C3 C4'],
    'bridge_reverse': ['SADI .02 C3 C4 C3 C5', 'SADI .02 C1 C2 C2 C3', 'SADI .02 C3 C4 C2 C3'],
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    text = p.micro()
    hkl = p.data(text)
    results = []
    for name, lines in CASES.items():
        current = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'DAMP .7 1000000'] + lines)
        summary = p.survey.run_one(OUT, name, current, hkl, True)
        lst = (OUT/name/'t.lst').read_text(encoding='latin-1')
        section = lst.split('Sigma and equivalent (non)bonds for SAME, SADI and NCSY', 1)[1].split('\n\n', 1)[0].strip()
        results.append(dict(case=name, summary=summary, groups=section))
        (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, section, flush=True)


if __name__ == '__main__':
    main()
