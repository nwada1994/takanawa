"""Require complete comparisons, including parameters with PART display suffixes.

On top of the audit of probe_sadi_final.checked_parameters (every independent parameter of
takanawa is in the .lst table, and is compared with a su on both sides), this one requires:
  - the atom labels are unique (the rows are named by label, so two atoms of one name in
    different PARTs would hide each other in a table keyed by the name),
  - every free variable that a SUMP names (also one that no atom uses) is compared with a value
    and a su,
  - the overall scale factor (FVAR 1) of the .res agrees with shelxl within 0.05 su of the printed
    OSF (takanawa solves the scale apart and has no su for it; the su of the scale is not compared),
  - a row that could not be compared is a failure, never a shorter table.
"""
import probe_sadi_final as sadi
from takanawa.dev import compare


def checked_parameters(result, lst, ins_s, ins_t, tk):
    labels = [a.label.upper() for a in ins_s.atoms]
    if len(set(labels)) != len(labels):
        raise RuntimeError('Atom labels are not unique; the comparison rows would hide each other')
    r = tk.refinement
    keys = sadi.p._refined_keys(r)
    printed = {name.upper(): value for name, value in lst.parameters.items()}
    for key in keys:
        if key.startswith('U ') and key.upper() not in printed:
            alias = 'U11 ' + key[2:].upper()
            if alias in printed:
                printed[key.upper()] = printed[alias]
    if not lst.atoms or not printed or not keys:
        raise RuntimeError('Missing atom or independent-parameter listing')
    sadi.p._expected_printed(r, list(keys), printed, 'independent parameters')
    sadi._original_parameters(result, lst, ins_s, ins_t, tk)
    compared = {row.item.upper(): row for row in result.rows}
    riding = sadi.p._not_in_table(r)
    for key in keys:
        parts = key.split()
        if len(parts) != 2 or parts[1] in riding or parts[0] == 'tors':
            continue
        item = (key if parts[0] == 'FVAR' else parts[1].split('^')[0] + ' ' + parts[0]).upper()
        if item not in compared or compared[item].ok is None or item+' SU' not in compared:
            raise RuntimeError('Independent parameter was not compared with su: '+key)
    for item in r.model.sump_restraints:
        for _, number in item.terms:
            for name in (f'FVAR {number}', f'FVAR {number} SU'):
                if name not in compared or compared[name].ok is None:
                    raise RuntimeError('SUMP FVAR not compared: '+name)
    osf = printed.get('OSF')
    if osf is None:
        raise RuntimeError('OSF is not printed in the .lst')
    shelxl_osf, su = osf
    if ins_s.fvar[0] is None or tk.fvar[0] is None or su is None:
        raise RuntimeError('OSF is missing on one side')
    tolerance = 0.05 * su + 0.5e-5
    result.rows.append(compare.Row('OSF', ins_s.fvar[0], round(tk.fvar[0], 6), '%.2g' % tolerance,
                                   abs(ins_s.fvar[0] - tk.fvar[0]) < tolerance))
    for row in result.rows:
        if row.ok is None and row.tolerance == '-' and row.item != 'max shift/su, last cycle':
            raise RuntimeError('Missing comparable value: '+row.item)
