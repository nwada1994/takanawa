"""Find deposited COD entries with partial coordinate codes, without refinement."""
from pathlib import Path
import re
import time
import urllib.request
from takanawa.shelx import insfile

out = Path('out/partly-fixed/cod')
out.mkdir(parents=True, exist_ok=True)
dest = Path('tests/data/cod/stage3')
dest.mkdir(parents=True, exist_ok=True)
start = time.monotonic()
found = 0
for number in range(2023100, 2023300):
    if time.monotonic() - start > 1100 or found >= 2:
        break
    try:
        with urllib.request.urlopen(f'https://www.crystallography.net/cod/{number}.cif', timeout=8) as r:
            data = r.read(4_000_001)
        if len(data) > 4_000_000:
            continue
        text = data.decode('utf-8', errors='replace')
        match = re.search(r'(?ms)^_shelx_res_file\s*\n;\s*\n(.*?)\n;', text)
        if not match or '_shelx_hkl_file' not in text:
            continue
        ins = insfile.read(match.group(1))
        atoms = [a.label for a in ins.atoms if any(c.kind == 'free' for c in a.site)
                 and any(c.kind in ('fixed', 'zero') for c in a.site)]
        print(number, 'partial:', ','.join(atoms) or '-', flush=True)
        if atoms:
            (dest / f'{number}.cif').write_bytes(data)
            found += 1
    except Exception as exc:
        print(number, type(exc).__name__, str(exc), flush=True)
    time.sleep(.3)
print('found', found, 'elapsed', round(time.monotonic() - start), flush=True)
