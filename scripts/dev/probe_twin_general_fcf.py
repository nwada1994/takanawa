"""Compare LIST 4 and 6 for a previously generated adjustment input."""

from pathlib import Path
import sys

from takanawa import fcf, job
from takanawa.dev import fcf_check, shelxl
from takanawa.shelx import insfile


def main():
    source = Path(sys.argv[1])
    original = (source / 'cmp.ins').read_text()
    hkl = (source / 'cmp.hkl').read_text()
    for code in (4, 6):
        path = Path('out/twin/fcf-general') / source.parent.name / str(code)
        path.mkdir(parents=True, exist_ok=True)
        ins = original.replace('HKLF 4', 'LIST %d\nHKLF 4' % code)
        (path / 'cmp.ins').write_text(ins)
        (path / 'cmp.hkl').write_text(hkl)
        result = shelxl.run(path, 'cmp', flags=('-t1',), mem='2g')
        if result.returncode:
            raise RuntimeError(result.stdout + result.stderr)
        refined = job.refine_files(path / 'cmp.ins', experimental_twin=True)
        output = fcf.write(fcf.document(refined.refinement, insfile.read(ins), 'cmp', code))
        report = fcf_check.compare((path / 'cmp.fcf').read_text(), output, 'LIST %d' % code)
        print(fcf_check.format_report(report), flush=True)


if __name__ == '__main__':
    main()
