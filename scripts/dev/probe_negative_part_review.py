"""Diagnostic comparisons; bypass only the guards under investigation."""
from pathlib import Path
import sys
sys.path.insert(0, 'scripts/dev')
from takanawa.dev import compare
from takanawa.shelx import build
import probe_negative_part_compare as probe
import compare_eadp_exyz as report
original = build.build
def diagnostic(*args, **kwargs):
    model = original(*args, **kwargs)
    model.unsupported = [m for m in model.unsupported if 'anisotropic negative PART' not in m and 'non-unit fixed occupancy' not in m]
    return model
build.build = diagnostic
for label, distance, aniso, occupancy in [('occ10_5', .075, False, True), ('distance001', .005, False, False), ('aniso042', .21, True, False)]:
    ins, hkl = probe.case('axis', 3, aniso, distance=distance)
    if occupancy:
        lines = ins.splitlines()
        i = lines.index('PART -1') + 1
        fields = lines[i].split(); fields[5] = '10.5'; lines[i] = ' '.join(fields)
        ins = '\n'.join(lines) + '\n'
    dest = Path('out/negative-part/compare') / label
    result = compare.compare(ins, hkl, dest, mem='2g')
    (dest / 'comparison.md').write_text(compare.format_comparison(result, all_rows=False))
    print(report.summary(label, result), flush=True)
