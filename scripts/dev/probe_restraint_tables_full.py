"""Compare saved SHELXL final tables with current takanawa output."""
import argparse
from collections import Counter
from pathlib import Path
import io
import json
import re
import shutil


def table(path):
    text = path.read_text(encoding='latin-1').split('Final Structure Factor')[-1]
    if 'Disagreeable restraints' not in text:
        return []
    text = text.split('Disagreeable restraints', 1)[1].split('Summary of restraints applied', 1)[0]
    return [line.strip() for line in text.splitlines()
            if re.search(r'\b(?:DFIX|DANG|SAME/SADI|SUMP|FLAT|CHIV|DELU|SIMU|ISOR|RIGU)\b', line)]


def main():
    from takanawa import job
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-root', type=Path,
                        default=Path(str(Path.home()) + '/claude/takanawa/out'),
                        help='root containing saved restraint-table survey inputs')
    root = parser.parse_args().input_root
    survey = root/'restraint-table/survey'
    rigu = root/'restraint-table-2/rigu'
    cases = [(name, survey/name) for name in
             ('more_0', 'more_1', 'more_2', 'more_3', 'cut1', 'tie_a', 'boundary_precision')]
    cases += [('rigu_' + name, rigu/'boundaries/shelxl'/name) for name in ('below', 'above', 'capped')]
    cases += [('rigu_sigma', rigu/'count-hypotheses/shelxl/sigma')]
    cases += [(p.name, p) for p in sorted((root/'restraint-tables-full/more').glob('more_*'))]
    results = []
    for name, source in cases:
        dest = Path('out/restraint-tables-full/compare')/name
        dest.mkdir(parents=True, exist_ok=True)
        for ext in ('ins', 'hkl'):
            shutil.copyfile(source/('t.'+ext), dest/('t.'+ext))
        stream = io.StringIO()
        result = job.run(str(dest/'t'), threads=1, stream=stream)
        if result is None:
            raise RuntimeError(name + ': takanawa failed: ' + stream.getvalue())
        ref, actual = table(source/'t.lst'), table(dest/'t.lst')
        left, right = Counter(ref), Counter(actual)
        item = {'case': name, 'shelxl_rows': len(ref), 'takanawa_rows': len(actual),
                'identical_rows': sum((left & right).values()),
                'shelxl_only': list((left-right).elements()),
                'takanawa_only': list((right-left).elements()),
                'warnings': [line for line in stream.getvalue().splitlines()
                             if 'takanawa restraint table cycle' in line]}
        results.append(item)
        print(json.dumps(item), flush=True)
    Path('out/restraint-tables-full/comparison.json').write_text(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
