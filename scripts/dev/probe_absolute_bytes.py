"""Compare six saved synthetic cases against the specified main commit."""
import difflib
import os
import re
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')
MAIN_COMMIT = '3c03111f8667d8dac678ec023c932356cf333a58'
VARIANTS = ('centric', 'centric_ls1', 'merg3', 'twin_ls1', 'no_signal', 'a_eq_b_nminus4_ls1')
FRIEDEL = re.compile(r'^ R\(int\) =\s*\S+\s+R\(sigma\) =\s*\S+\s+Friedel opposites (?:not )?merged\s*$')


def normalize(data, output):
    """Exclude only the added listing line; normalize clocks and memory figures."""
    text = data.decode('latin-1')
    text = re.sub(r'(?<=at )\d{2}:\d{2}:\d{2}', 'HH:MM:SS', text)
    text = re.sub(r'(Total elapsed time:)\s*[\d.]+', r'\1 TIME', text)
    lines = []
    for line in text.splitlines(keepends=True):
        if output == 'lst' and FRIEDEL.fullmatch(line.rstrip('\r\n')):
            continue
        line = re.sub(r'(Memory required =)[ \d]+/[ \d]+/[ \d]+', r'\1 MEMORY', line)
        line = re.sub(r'(Maximum memory for data reduction =)[ \d]+/[ \d]+', r'\1 MEMORY', line)
        lines.append(line)
    return ''.join(lines)


def main():
    work = ROOT / 'out/absolute/bytecheck'
    work.mkdir(exist_ok=True)
    commit = subprocess.check_output(['git', '-C', str(MAIN), 'rev-parse', 'HEAD'], text=True).strip()
    if commit != MAIN_COMMIT:
        raise ValueError('main must be at ' + MAIN_COMMIT + ', found ' + commit)
    print('main commit:', commit)
    failed = False
    for variant in VARIANTS:
        for suffix in ('ins', 'hkl'):
            shutil.copyfile(ROOT / 'out/absolute' / variant.removesuffix('_ls1') / ('x.' + suffix), work / ('x.' + suffix))
        if variant.endswith('_ls1'):
            p = work / 'x.ins'
            text = p.read_text().replace('L.S. 0', 'L.S. 1')
            if variant == 'a_eq_b_nminus4_ls1':
                # The earliest saved probe had only one BASF for four domains.
                text = text.replace('BASF 0.2\n', 'BASF 0.2 0.1 0.1\n')
            p.write_text(text)
        outputs = []
        for source in (MAIN / 'src', ROOT / 'src'):
            env = dict(os.environ, PYTHONPATH=str(source))
            for suffix in ('res', 'lst', 'fcf'):
                (work / ('x.' + suffix)).unlink(missing_ok=True)
            result = subprocess.run([str(MAIN / 'env/bin/python'), '-m', 'takanawa.cli', 'x', '-t1'], cwd=work, env=env, capture_output=True, check=True)
            out = {'stdout': result.stdout}
            for suffix in ('res', 'lst', 'fcf'):
                out[suffix] = (work / ('x.' + suffix)).read_bytes()
                if not out[suffix]:
                    raise ValueError('empty output: ' + suffix)
            outputs.append(out)
        for key in outputs[0]:
            left, right = (normalize(o[key], key) for o in outputs)
            print(variant, key, left == right, flush=True)
            if left != right:
                failed = True
                print(''.join(difflib.unified_diff(left.splitlines(True), right.splitlines(True), fromfile='main:'+key, tofile='branch:'+key)))
    current = subprocess.check_output(['git', '-C', str(MAIN), 'rev-parse', 'HEAD'], text=True).strip()
    if current != commit:
        raise ValueError('main moved during the comparison')
    return int(failed)


if __name__ == '__main__':
    raise SystemExit(main())
