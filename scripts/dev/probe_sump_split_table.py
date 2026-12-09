"""Print out/sump/split/summary.jsonl (probe_sump_split.py) as a markdown table.

For each structure and method, the latest record counts.  Columns: the comparison (failures in the
section 2 comparison, whether both programs converged), the restraint count and Restrained GooF,
FVAR 2 (shelxl / takanawa, su), the difference of FVAR 2 from the control (complementary
occupancies `21`/`-21`, a different model: reference only, not the effect of SUMP) and the effect
of SUMP: the change of FVAR 2 against the same two free occupancies without SUMP (`21`/`31`), in
units of the su of the reference.
"""
import json
from pathlib import Path

path = Path('out/sump/split/summary.jsonl')
latest = {}
for line in path.read_text().splitlines():
    record = json.loads(line)
    latest[(record['structure'], record['method'])] = record


GROUPS = {'1566848': 'P2₁/c', '1567881': 'P2₁/c', '2244206': 'P2₁2₁2₁', '2022851': 'P2₁2₁2₁',
          '2023294': 'P-1', '1572657': 'P2₁/c', '2022833': 'I2/a'}


def status(result):
    if result['status'] != 'compared':
        return 'not comparable (%s)' % result['reason'].split(':')[0]
    if not result['converged']:
        who = []
        if result['last_shift'] is None or result['last_shift'] >= 1e-4:
            who.append('takanawa not converged (max shift/su %s)' % result['last_shift'])
        if result['shelxl_last_shift'] is None or result['shelxl_last_shift'] > 0.001:
            who.append('shelxl not converged (max shift/su %s)' % result['shelxl_last_shift'])
        return '%d, %s' % (result['failures'], ', '.join(who))
    return '%d' % result['failures']


def fv(result, name='FVAR 2'):
    if result['status'] != 'compared':
        return '-'
    value, su = result['fvar'][name][0], result['fvar'][name + ' su'][0]
    return '%.5f (%.5f)' % (value, su)


print('| COD | space group | split atom | method | input | failures (when both converged) | restraint count shelxl=takanawa | Restrained GooF shelxl / takanawa | FVAR 2 shelxl (su) | FVAR 3 shelxl (su) | difference of the model (reference only) | difference of FVAR 2 against the one without SUMP |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|')
for (number, method), record in latest.items():
    if 'control' not in record:
        print('| %s | | | %s | - | cannot make the input: %s | | | | | | |' % (number, method, record.get('reason')))
        continue
    control = record['control']
    rows = [('control (21/-21, without SUMP)', control)]
    if 'nosump' in record:
        rows.append(('21/31, without SUMP', record['nosump']))
    for item in record.get('sump', []):
        rows.append(('SUMP 1 %g 1 2 1 3' % item['sigma'], item))
    if 'sump_only' in record:
        rows.append(('SUMP 1.05 .05 1 2 1 3 1 4', record['sump_only']))
    for label, result in rows:
        if result['status'] != 'compared':
            print('| %s | %s | %s | %s | %s | %s | | | | | | |' % (
                number, GROUPS[number], record['split']['atom'], method, label, status(result)))
            continue
        effect = against_none = ''
        if label.startswith('SUMP 1 ') and control['status'] == 'compared':
            v0, s0 = control['fvar']['FVAR 2'][0], control['fvar']['FVAR 2 su'][0]
            v1 = result['fvar']['FVAR 2'][0]
            effect = '%+.5f = %.1f su' % (v1 - v0, abs(v1 - v0) / s0)
            nosump = record.get('nosump')
            if nosump and nosump['status'] == 'compared':
                v2, s2 = nosump['fvar']['FVAR 2'][0], nosump['fvar']['FVAR 2 su'][0]
                against_none = '%+.5f = %.1f su' % (v1 - v2, abs(v1 - v2) / s2)
        fv3 = fv(result, 'FVAR 3') if 'FVAR 3' in result.get('fvar', {}) else '-'
        if label.startswith('SUMP 1.05'):
            fv3 += ' / FVAR 4 ' + fv(result, 'FVAR 4')
        print('| %s | %s | %s | %s | %s | %s | %s=%s | %s / %.3f | %s | %s | %s | %s |' % (
            number, GROUPS[number], record['split']['atom'], method, label, status(result),
            result['shelxl_n_restraints'], result['n_restraints'],
            result['shelxl_restrained_goof'], result['restrained_goof'], fv(result), fv3,
            effect, against_none))
