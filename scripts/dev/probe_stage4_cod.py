"""Search a bounded COD sample and retain downloads under out/."""
from pathlib import Path
import re
import sys
import time
import urllib.request

out = Path('out/stage4-survey/cod-search')
out.mkdir(parents=True, exist_ok=True)
for number in range(int(sys.argv[1]), int(sys.argv[2])):
    path = out / f'{number}.cif'
    try:
        if not path.exists():
            with urllib.request.urlopen(f'https://www.crystallography.net/cod/{number}.cif', timeout=15) as response:
                path.write_bytes(response.read(4000001))
            time.sleep(2)
        text = path.read_text(encoding='utf-8', errors='replace')
        res = re.search(r'(?ms)^_shelx_res_file\s*\n;\s*\n(.*?)\n;', text)
        if res and '_shelx_hkl_file' in text:
            lines = re.findall(r'(?im)^ *(?:EXTI|SWAT|TWIN|BASF)\b[^\n]*', res.group(1))
            if lines:
                print(number, ' | '.join(lines), flush=True)
    except Exception as exc:
        print(number, type(exc).__name__, str(exc), flush=True)
        time.sleep(2)
