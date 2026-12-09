"""Survey DELU/RIGU table forms; missing tables and differences fail."""
from pathlib import Path
import io
import re
import probe_restraints_survey as survey
from takanawa import job
from takanawa.dev import shelxl
from restraint_table_completion import completed
from probe_simu_multi_table import block

OUT = Path('out/restraint-order/adp-forms')

def main():
    failed = []
    for kind in ('DELU', 'RIGU'):
        for form in ('global', 'overlap', 'disjoint', 'part', 'residue', 'different-element'):
            base = survey.micro()
            lines = base.splitlines()
            for idx, line in enumerate(lines):
                fields = line.split()
                if fields and re.fullmatch(r'C\d+', fields[0]) and line.endswith('='):
                    atom = int(fields[0][1:])
                    fields[6] = '%.6f' % (float(fields[6]) + 10 + atom*atom*.000013)
                    fields[7] = '%.6f' % (float(fields[7]) + 10 + atom*atom*.000021)
                    lines[idx+1] = ' ' + ' '.join('%.6f' % (float(x)+10+atom*atom*(k+3)*.000011)
                                                     for k, x in enumerate(lines[idx+1].split()))
                    lines[idx] = ' '.join(fields)
            base = '\n'.join(lines) + '\n'
            sigma = '.01 .02' if kind == 'DELU' else '.001 .009'
            command = f'{kind} {sigma}'
            if form == 'overlap':
                commands = [command+' C1 C2 C3', command+' C2 C3 C4']
            elif form == 'disjoint':
                commands = [command+' C1 C2', command+' C4 C5']
            elif form == 'part':
                base = base.replace('\nC2 1 ', '\nPART 1\nC2 1 ').replace('\nC3 1 ', '\nPART 2\nC3 1 ').replace('\nC4 1 ', '\nPART 0\nC4 1 ')
                commands = [command]
            elif form == 'residue':
                base = base.replace('\nC1 1 ', '\nRESI 1 ABC\nC1 1 ')
                commands = [kind+'_1 '+sigma]
            elif form == 'different-element':
                base = base.replace('SFAC C\nDISP C 0 0 0\nUNIT 12', 'SFAC C S\nDISP C 0 0 0\nDISP S 0 0 0\nUNIT 10 2').replace('\nC1 1 ', '\nC1 2 ')
                commands = [command+' C1 C2 C3']
            else:
                commands = [command]
            hkl = survey.probe.hkl_text(base, d_min=1., seed=14)
            tag = f'{kind.lower()}-{form}'
            if kind == 'RIGU':
                # Pick a common sigma away from known display rounding guards.
                # Both programs receive the same selected input.
                trial = OUT/'trials'/tag
                trial.mkdir(parents=True, exist_ok=True)
                (trial/'t.hkl').write_text(hkl)
                for n in range(1, 31):
                    candidate = f'{.0007 + n*.000137:.6f}'
                    changed = [c.replace('.001 .009', candidate+' '+candidate) for c in commands]
                    (trial/'t.ins').write_text(shelxl.edited(base, ls_cycles=0, add=['MORE 3'] + changed))
                    trial_stream = io.StringIO()
                    job.run(str(trial/'t'), threads=1, stream=trial_stream)
                    if (trial/'t.res').stat().st_size and 'restraint tables omitted' not in trial_stream.getvalue():
                        commands = changed
                        break
                print(tag, 'sigma', candidate, flush=True)
            text = shelxl.edited(base, ls_cycles=0, add=['MORE 3'] + commands)
            survey.run_one(OUT/'shelxl', tag, text, hkl)
            dest = OUT/'takanawa'/tag
            dest.mkdir(parents=True, exist_ok=True)
            (dest/'t.ins').write_text(text); (dest/'t.hkl').write_text(hkl)
            stream = io.StringIO()
            job.run(str(dest/'t'), threads=1, stream=stream)
            a = block(completed(OUT/'shelxl'/tag), 'final')
            try:
                b = block(completed(dest, takanawa=True), 'final')
            except ValueError:
                print(tag, 'takanawa did not complete:', stream.getvalue().splitlines()[-3:], flush=True)
                failed.append(tag)
                continue
            same = bool(a and b and a == b)
            # Rows are compared as a multiset to distinguish differences in order.
            same_contents = bool(a and b and sorted(a.splitlines()) == sorted(b.splitlines()))
            print(tag, 'exact', same, 'same-lines', same_contents, 'omitted', not bool(b),
                  'warning', 'order may differ from SHELXL' in stream.getvalue(), flush=True)
            if not same:
                failed.append(tag)
    if failed:
        raise SystemExit('Not exact or omitted: '+', '.join(failed))

if __name__ == '__main__':
    main()
