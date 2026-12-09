"""Compare cycle 1 listing blocks with saved SHELXL SADI and distance probes."""
import difflib
import io
import re
import shutil
from pathlib import Path

from takanawa.job import run

ROOT = Path(str(Path.home()) + '/claude/takanawa/out')
OUT = Path('out/restraint-table/saved')
CASES = [('sadi/groups', name) for name in ('m2', 'm3', 'm4', 'm6', 'overlap', 'defs')]
CASES += [('sadi/groups', 'overlap_reverse')]
CASES += [('sadi/merge', name) for name in ('bridge', 'bridge_reverse', 'transitive')]
CASES += [('sadi/balanced', name) for name in ('m5', 'm6', 'overlap', 'different_sigma')]
CASES += [('sadi/chain', name) for name in ('eqiv', 'riding', 'special')]
CASES += [('sadi/scope', name) for name in ('parts', 'res_1', 'res_LIG', 'res_*')]
CASES += [('dfix', name) for name in ('fv_DFIX_positive_only', 'fv_DFIX_negative_only',
                                        'fv_DANG_positive_only', 'fv_DANG_negative_only')]
CASES += [('worktree-archive/2026-10-26/stage2-restraints-survey/restraints/framework', name)
          for name in ('eqiv', 'res_all', 'part0', 'part_pair', 'part_tag', 'riding_h',
                       'negative_dfix_active', 'negative_dfix_inactive', 'none')]
PATTERN = re.compile(r'(?: Disagreeable restraints before cycle\s+1\n.*?\n\n\n)?'
                     r' Summary of restraints applied in cycle\s+1\n.*?\n\n\n', re.S)
failures = []

for group, name in CASES:
    source = ROOT / group / name
    dest = OUT / group.replace('/', '_') / name
    dest.mkdir(parents=True, exist_ok=True)
    for ext in ('ins', 'hkl'):
        shutil.copyfile(source / ('t.' + ext), dest / ('t.' + ext))
    if name.startswith('fv_'):
        path = dest / 't.ins'
        path.write_text(re.sub(r'(?im)^L\.S\.\s+\d+', 'L.S. 0', path.read_text()))
    stream = io.StringIO()
    (dest / 't.lst').unlink(missing_ok=True)
    run(str(dest / 't'), threads=1, stream=stream)
    def block(path):
        match = PATTERN.search(path.read_text(encoding='latin-1'))
        return match.group() if match else None
    left, right = block(source / 't.lst'), block(dest / 't.lst')
    if left and right and left == right:
        status = 'MATCH'
    elif left is None and right is None and name in ('none', 'negative_dfix_inactive',
                                                       'fv_DFIX_negative_only'):
        status = 'MATCH (both absent)'
    else:
        status = 'DIFF'
        failures.append((group, name))
        if left is not None and right is not None:
            print(''.join(difflib.unified_diff(left.splitlines(True), right.splitlines(True))))
    print(group, name, status, flush=True)
if failures:
    raise SystemExit('Missing or different table blocks: ' + repr(failures))
