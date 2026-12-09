"""Search a bounded COD sample for CIFs whose embedded .res has HKLF 5 or ABIN (step T-0, issue takanawa_private#9).

usage: probe_t0_cod.py OUTDIR MAX_DOWNLOADS START:END [START:END ...]

For each COD number in the ranges (in the order given) the CIF is taken from OUTDIR, from the
local caches of earlier searches (out/*/cod-search, copied, not downloaded again), or downloaded
(at most MAX_DOWNLOADS in all, 2 seconds apart, no personal data in the User-Agent).  A CIF that
has `_shelx_res_file` with HKLF 5 or ABIN (or TWST) and `_shelx_hkl_file` (and `_shelx_fab_file`
for ABIN) is printed with its instruction lines.  The primary server is tried first; a server
that does not answer is skipped for the rest of the run and the mirror is used.
"""
from pathlib import Path
import re
import shutil
import sys
import time
import urllib.request

SERVERS = ['https://www.crystallography.net/cod/', 'https://qiserver.ugr.es/cod/']
AGENT = 'cif-survey/0 (bounded research script)'
WAIT = 2.0
MAX_BYTES = 4_000_000
FAILED = object()
TOP = Path(__file__).resolve().parents[2]


def local_copy(number, directory):
    """Copy the CIF from an earlier search under out/ (the main work tree too) if one has it."""
    roots = [TOP / 'out', TOP.parents[2] / 'out']
    for root in roots:
        if not root.is_dir():
            continue
        for found in root.glob('*/cod-search/%d.cif' % number):
            shutil.copy(found, directory / ('%d.cif' % number))
            return True
    return False


def download(number, servers, state):
    for server in list(servers):
        try:
            request = urllib.request.Request(server + '%d.cif' % number, headers={'User-Agent': AGENT})
            with urllib.request.urlopen(request, timeout=20) as response:
                data = response.read(MAX_BYTES + 1)
            state['downloads'] += 1
            time.sleep(WAIT)
            return data if len(data) <= MAX_BYTES else None
        except urllib.error.HTTPError as exc:
            state['downloads'] += 1
            time.sleep(WAIT)
            if exc.code == 404:
                return None
            print(number, 'HTTP', exc.code, server, flush=True)
            return FAILED
        except Exception as exc:
            print(number, type(exc).__name__, server, flush=True)
            if len(servers) > 1:
                servers.remove(server)
            time.sleep(WAIT)
    return FAILED


def describe(number, text):
    res = re.search(r'(?ms)^_shelx_res_file\s*\n;\s*\n(.*?)\n;', text)
    if not res:
        return
    body = res.group(1)
    hits = re.findall(r'(?im)^ *(?:HKLF +5|ABIN|TWST|TWIN|BASF|MERG)\b[^\n]*', body)
    wanted = [h for h in hits if re.match(r'(?i)\s*(HKLF +5|ABIN|TWST)', h)]
    if not wanted:
        return
    print(number, 'hkl' if '_shelx_hkl_file' in text else 'NO-hkl',
          'fab' if '_shelx_fab_file' in text else 'no-fab', ' | '.join(h.strip() for h in hits), flush=True)


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    limit = int(sys.argv[2])
    state = {'downloads': 0}
    servers = list(SERVERS)
    for spec in sys.argv[3:]:
        start, end = (int(x) for x in spec.split(':'))
        for number in range(start, end):
            path = out / ('%d.cif' % number)
            miss = out / ('%d.none' % number)
            if miss.exists():
                continue
            if not path.exists() and not local_copy(number, out):
                if state['downloads'] >= limit:
                    print('download limit reached at', number, flush=True)
                    return
                data = download(number, servers, state)
                if data is FAILED:
                    continue
                if data is None:
                    miss.write_text('')
                    continue
                path.write_bytes(data)
            describe(number, path.read_text(encoding='utf-8', errors='replace'))
    print('done, downloads:', state['downloads'], flush=True)


if __name__ == '__main__':
    main()
