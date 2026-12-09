"""Compare product SAME/SADI rows with saved synthetic SHELXL outputs."""
import io
import json
from pathlib import Path
import shutil
from takanawa import job
from same_order import observations
from restraint_table_completion import completed

ROOT = Path('out/same-order')
OUT = ROOT / 'product-synthetic'
counts = {'inputs': 0, 'matched': 0, 'empty': 0, 'omitted': 0, 'input_errors': 0, 'errors': 0}
details = []
for family in ('train', 'explore', 'suffix', 'class-equal', 'class-four', 'extra', 'holdout', 'class-holdout'):
    for case in sorted((ROOT / family).iterdir()):
        if not case.is_dir() or not (case / 'complete.json').exists():
            continue
        record = json.loads((case / 'complete.json').read_text())
        if record.get('outcome') == 'input_error':
            continue
        counts['inputs'] += 1
        dest = OUT / family / case.name
        dest.mkdir(parents=True, exist_ok=True)
        for ext in ('ins', 'hkl'):
            shutil.copyfile(case / f't.{ext}', dest / f't.{ext}')
        for ext in ('lst', 'res', 'fcf'):
            (dest / f't.{ext}').unlink(missing_ok=True)
        try:
            metadata, _, _, expected = observations(case)
            stream = io.StringIO()
            job.run(str(dest / 't'), threads=1, stream=stream)
            from same_order import read_rows
            output = stream.getvalue()
            if 'SAME residue suffix is not supported' in output:
                status = 'input_errors'
                details.append({'case': str(case), 'status': status})
                counts[status] += 1
                continue
            actual_text = completed(dest, takanawa=True)
            actual = read_rows(actual_text)
            if 'restraint tables omitted' in actual_text:
                status = 'omitted'
            elif not expected and not actual:
                status = 'empty'
            else:
                status = 'matched' if expected == actual else 'errors'
            details.append({'case': str(case), 'status': status, 'expected': expected, 'actual': actual,
                            'warnings': [line for line in stream.getvalue().splitlines() if 'Warning:' in line]})
        except Exception as exc:
            status = 'errors'
            details.append({'case': str(case), 'status': status, 'error': repr(exc)})
        counts[status] += 1
        if status in ('errors', 'omitted'):
            print(case, status, details[-1].get('error', ''), flush=True)
    print(family, counts, flush=True)
OUT.mkdir(parents=True, exist_ok=True)
(OUT / 'results.json').write_text(json.dumps({'counts': counts, 'details': details}, indent=2) + '\n')
print(counts)
raise SystemExit(bool(counts['errors'] or counts['omitted']))
