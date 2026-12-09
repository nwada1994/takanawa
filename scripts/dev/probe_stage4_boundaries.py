"""SHELXL boundary cases using the stage 4 micro model and COD example."""
from pathlib import Path
import json
import math
import sys
from takanawa.dev import cifref, shelxl
import probe_restraints_survey as survey

out = Path('out/stage4-survey/boundaries').resolve()
micro = survey.micro().replace('L.S. 1', 'L.S. 0\nLIST 4')
hkl = survey.probe.hkl_text(survey.micro(), d_min=1.0, seed=14)
def extinction_data(text, coefficient):
    lines = []
    for line in text.splitlines():
        try:
            h, k, l = (int(line[i:i+4]) for i in (0, 4, 8))
            value, sigma = float(line[12:20]), float(line[20:28])
            dstar2 = (h/14)**2 + (k/15)**2 + (l/16)**2
            sintheta = .71073 * math.sqrt(dstar2) / 2
            sin2theta = 2 * sintheta * math.sqrt(max(0, 1-sintheta*sintheta))
            multiplier = 1 / math.sqrt(1 + coefficient * max(value, 0) / sin2theta) if sin2theta else 1
            lines.append(f'{h:4d}{k:4d}{l:4d}{value*multiplier:8.2f}{sigma:8.2f}')
        except ValueError:
            lines.append(line)
    return '\n'.join(lines) + '\n'

def swat_data(text):
    lines = []
    for line in text.splitlines():
        try:
            h, k, l = (int(line[i:i+4]) for i in (0, 4, 8))
            value, sigma = float(line[12:20]), float(line[20:28])
            dstar2 = (h/14)**2 + (k/15)**2 + (l/16)**2
            multiplier = 1 - 0.7 * math.exp(-4 * math.pi**2 * dstar2)
            lines.append(f'{h:4d}{k:4d}{l:4d}{value*multiplier:8.2f}{sigma:8.2f}')
        except ValueError:
            lines.append(line)
    return '\n'.join(lines) + '\n'

real = cifref.read_deposit('tests/data/cod/stage4/2020017.cif')
realins = shelxl.edited(real.res_text, drop={'ACTA'}, ls_cycles=1)
cases = {
    'converge_exti': (micro.replace('L.S. 0', 'L.S. 100').replace('FVAR .8', 'EXTI .1\nFVAR .8'), hkl),
    'swat_signal': (micro.replace('L.S. 0', 'L.S. 100').replace('FVAR .8', 'SWAT .5 2\nFVAR .8'), swat_data(hkl)),
    'exti_damp_restraint': (micro.replace('L.S. 0', 'L.S. 1\nDAMP 0.7 1').replace('FVAR .8', 'DFIX 1.45 .02 C1 C2\nEXTI .1\nFVAR .8'), hkl),
    'twin_exti': (micro.replace('L.S. 0', 'L.S. 1').replace('FVAR .8', 'TWIN -1 0 0 0 1 0 0 0 -1 2\nBASF .2\nEXTI .1\nFVAR .8'), hkl),
    'twin_swat': (micro.replace('L.S. 0', 'L.S. 1').replace('FVAR .8', 'TWIN -1 0 0 0 1 0 0 0 -1 2\nBASF .2\nSWAT .5 2\nFVAR .8'), hkl),
    'converge_swat': (micro.replace('L.S. 0', 'L.S. 100').replace('FVAR .8', 'SWAT .1 2\nFVAR .8'), hkl),
    'warning_low': (micro, extinction_data(hkl, .0001)),
    'warning_mid': (micro, extinction_data(hkl, .001)),
    'warning_high': (micro, extinction_data(hkl, .01)),
    'zero_base': (micro, hkl),
    'zero_exti': (micro.replace('FVAR .8', 'EXTI .1\nFVAR .8'), hkl),
    'zero_negative': (micro.replace('FVAR .8', 'EXTI -.1\nFVAR .8'), hkl),
    'zero_swat': (micro.replace('FVAR .8', 'SWAT\nFVAR .8'), hkl),
    'zero_swat_zero': (micro.replace('FVAR .8', 'SWAT 0\nFVAR .8'), hkl),
    'zero_swat_02': (micro.replace('FVAR .8', 'SWAT 0 2\nFVAR .8'), hkl),
    'zero_swat_g': (micro.replace('FVAR .8', 'SWAT .1\nFVAR .8'), hkl),
    'sump_basf': (micro.replace('L.S. 0', 'L.S. 1').replace('FVAR .8', 'TWIN -1 0 0 0 1 0 0 0 -1 -4\nBASF .1 .2 .3\nFVAR .8\nSUMP .5 .01 1 2 1 3'), hkl),
    'sump_exti_fvar': (micro.replace('L.S. 0', 'L.S. 1').replace('FVAR .8', 'EXTI .1\nFVAR .8 .4\nSUMP .5 .01 1 2 1 3'), hkl),
    'real_zero_twin': (shelxl.edited(realins, ls_cycles=0).replace('HKLF 4', 'LIST 4\nHKLF 4'), real.hkl_text),
    'real_zero_plain': (shelxl.edited('\n'.join(line for line in realins.split('\n') if not line.strip().upper().startswith(('TWIN', 'BASF'))), ls_cycles=0).replace('HKLF 4', 'LIST 4\nHKLF 4'), real.hkl_text),
    'real_twin': (realins, real.hkl_text),
    'real_no_twin': ('\n'.join(line for line in realins.split('\n') if not line.strip().upper().startswith(('TWIN', 'BASF'))), real.hkl_text),
    'real_twin_merg3': (realins.replace('TWIN\n', 'MERG 3\nTWIN\n'), real.hkl_text),
    'real_twin_no_basf': ('\n'.join(line for line in realins.split('\n') if not line.strip().upper().startswith('BASF')), real.hkl_text),
}
# Non-centrosymmetric model with anomalous scattering; L.S. 0 preserves inputs.
real0 = shelxl.edited(realins, ls_cycles=0).replace('HKLF 4', 'LIST 4\nHKLF 4')
plain0 = "\n".join(line for line in real0.splitlines() if not line.strip().upper().startswith(('TWIN', 'BASF')))
for label, basf in [('equal', ''), ('negative', 'BASF -.1 .2 .3'), ('over_one', 'BASF 1.2 .1 .1'), ('sum_over', 'BASF .4 .4 .4'), ('short', 'BASF .1 .2'), ('explicit_equal', 'BASF .25 .25 .25'), ('component_1', 'BASF 0 0 0'), ('component_2', 'BASF 1 0 0'), ('component_3', 'BASF 0 1 0'), ('component_4', 'BASF 0 0 1')]:
    directive = 'TWIN -1 0 0 0 1 0 0 0 -1 -4\n' + basf + '\n'
    cases['noncent_' + label] = (plain0.replace('HKLF 4', directive + 'HKLF 4'), real.hkl_text)
cases['real_zero_no_basf'] = ("\n".join(line for line in real0.splitlines() if not line.strip().upper().startswith('BASF')), real.hkl_text)

# P1 with a deliberately anomalous second element; four distinct intensities.
p1 = micro.replace('LATT 1', 'LATT -1').replace('SFAC C\nDISP C 0 0 0\nUNIT 12', 'SFAC C S\nDISP C 0 0 0\nDISP S .3 .8 0\nUNIT 5 1').replace('C1 1 ', 'C1 2 ')
for label, basf in [('equal', ''), ('negative', 'BASF -.1 .2 .3'), ('over_one', 'BASF 1.2 .1 .1'), ('sum_over', 'BASF .4 .4 .4'), ('short', 'BASF .1 .2'), ('explicit_equal', 'BASF .25 .25 .25'), ('component_1', 'BASF 0 0 0'), ('component_2', 'BASF 1 0 0'), ('component_3', 'BASF 0 1 0'), ('component_4', 'BASF 0 0 1')]:
    directive = 'TWIN -1 0 0 0 1 0 0 0 -1 -4\n' + basf + '\n'
    cases['p1_' + label] = (p1.replace('HKLF 4', directive + 'HKLF 4'), hkl)

for name in sys.argv[1:] or cases:
    ins, reflections = cases[name]
    directory = out / name
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 't.ins').write_text(ins, encoding='latin-1')
    (directory / 't.hkl').write_text(reflections, encoding='latin-1')
    result = shelxl.run(directory, 't', flags=('-t1',), mem='2g', timeout=180)
    (directory / 'stdout.txt').write_text(result.stdout + result.stderr)
    lst = (directory / 't.lst').read_text(encoding='latin-1') if (directory / 't.lst').exists() else ''
    print(json.dumps({'case': name, 'returncode': result.returncode, 'errors': shelxl.read_listing(lst).errors}), flush=True)
