"""Record DFIX tables for MORE and least-squares cycle combinations."""
from pathlib import Path
import io
import shutil
from takanawa import job
from takanawa.dev import shelxl

source = Path(str(Path.home()) + '/claude/takanawa/out/flat-table/micro/shelxl/more0')
root = Path('out/restraint-table-2/more-cycles')
base = source.joinpath('t.ins').read_text()
base = '\n'.join(s for s in base.split('\n') if not s.startswith('FLAT'))
for more in (-1, 0, 1, 2, 3):
    for cycles in (1, 2):
        name = f'more{more}_ls{cycles}'
        ins = base.replace('L.S. 0', f'L.S. {cycles}').replace('MORE 0', f'MORE {more}\nDFIX 2 .04 C1 C2')
        for program in ('shelxl', 'takanawa'):
            dest = root / program / name
            dest.mkdir(parents=True, exist_ok=True)
            dest.joinpath('t.ins').write_text(ins)
            shutil.copy(source / 't.hkl', dest / 't.hkl')
            if program == 'shelxl':
                result = shelxl.run(dest.resolve(), 't', flags=('-t1',), mem='2g', timeout=240)
                dest.joinpath('stdout.txt').write_text(result.stdout + result.stderr)
                if result.returncode or 'Total elapsed time:' not in result.stdout:
                    raise RuntimeError(name)
            else:
                output = io.StringIO()
                job.run(str(dest / 't'), threads=1, stream=output)
                dest.joinpath('stdout.txt').write_text(output.getvalue())
            listing = dest.joinpath('t.lst').read_text(encoding='latin-1')
            selected = [s for s in listing.splitlines() if any(x in s for x in ('before cycle', 'Summary of restraints', 'DFIX C1', 'Restrained GooF'))]
            print(name, program, *selected, sep='\n', flush=True)
