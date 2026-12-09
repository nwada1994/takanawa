"""Held-out SUMP comparison on COD structures with an artificial split atom.

Method "axis": the most anisotropic light atom (C, N, O, F) of a COD structure is split in two
positions along its principal axis of U, both positions refined (coordinates and U), the
occupancies fv2 and 1 - fv2 (the control: `21` and `-21`, no SUMP) or fv2 and fv3
(`21` and `31`, `SUMP 1 sigma 1 2 1 3`).  Hydrogen atoms and AFIX/HFIX are removed so that the
split atom has no riding neighbour.  The real reflection data are used.

Method "synthetic": the same split model, but the reflection data are Fo^2 = k Fc^2 (true
occupancies TRUE_FVAR = .55 / .40, the displacement of the positions larger) plus noise of the
original sigmas, on the original reflection indices; the refinement starts from fv2 = .5.

Per structure the control is compared first (shelxl and takanawa, both converged, no failure in
the section 2 comparison); a control that does not pass is recorded with its reason and the SUMP
inputs of that structure are not run.  The comparison of the parameters is the audited one
(probe_sump_checks: every independent parameter and the FVARs that only SUMP names, with su).

Run from the worktree root:
  PYTHONPATH=src:scripts/dev SHELXL_MEM=2g <main env>/bin/python scripts/dev/probe_sump_split.py \
      --method axis --cases 1566848 2244206
Output: out/sump/split/<method>/...; summary rows in out/sump/split/summary.jsonl
"""
import argparse
import json
from pathlib import Path
import re

import numpy as np
from cctbx import adptbx, miller, uctbx
from cctbx.array_family import flex

import probe_sump_checks  # noqa: F401  (audited comparison of the parameters)
from takanawa.dev import compare
with compare.using_parameters(probe_sump_checks.checked_parameters):
    import probe_dfix_final as final
    import probe_dfix_weights as p
    from takanawa.shelx import insfile

    OUT = Path('out/sump/split')
    LIGHT = ('C', 'N', 'O', 'F')


    def prepared_text(number, cycles=120):
        """The COD .res as a plain refinement input: no output-only commands, no hydrogen atoms,
        no riding groups, zero DISP, L.S. `cycles`, MORE 3."""
        deposit = p.base.scenarios.cifref.read_deposit(next(Path('tests/data').rglob(number + '.cif')))
        text = p.shelxl.edited(deposit.res_text, drop=p.DROP | p.base.scenarios.OUTPUT_ONLY |
                               {'EXTI', 'TWIN', 'BASF'}, ls_cycles=cycles)
        text = p.shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
        ins = insfile.read(text)
        for hydrogen in (a for a in ins.atoms if a.element.upper() in ('H', 'D')):
            text = text.replace(hydrogen.record.text + '\n', '', 1)
        text = p.shelxl.edited(text, drop={'AFIX', 'HFIX'})
        text = p.shelxl.edited(text, drop={'MORE'}, add=['MORE 3'])
        return text, deposit.hkl_text


    def choose_atom(ins):
        """The light, anisotropic atom on a general position (sof 11) with the largest
        lambda_max - lambda_mid of U_cart; returns (atom, cell, U_cart, eigenvalues, axis)."""
        cell = uctbx.unit_cell(ins.cell)
        best = None
        for atom in ins.atoms:
            if (atom.is_isotropic or atom.part or atom.sof.written != 11
                    or atom.element.upper() not in LIGHT):
                continue
            u = [c.p for c in atom.u]
            u_cart = adptbx.u_cif_as_u_cart(cell, (u[0], u[1], u[2], u[5], u[4], u[3]))
            m = np.array([[u_cart[0], u_cart[3], u_cart[4]], [u_cart[3], u_cart[1], u_cart[5]],
                          [u_cart[4], u_cart[5], u_cart[2]]])
            w, v = np.linalg.eigh(m)
            score = w[2] - w[1]
            if best is None or score > best[0]:
                best = (score, atom, cell, m, w, v[:, 2])
        if best is None:
            raise ValueError('no suitable atom')
        return best[1:]


    def split_atom(text, spec):
        """Replace the chosen atom by two refined positions (PART 1 and PART 2) along the principal
        axis.  `spec`: 'half' (the half separation in A; the "axis" method may lower it, see below),
        'reduce_u' (take the variance along the axis out of U, so that the two positions together
        keep the second moments of the original atom), 'a_code' and 'b_code' (the sof codes),
        'jitter' (A, a random offset of the refined positions, to start away from the truth),
        'fix_b' (the coordinates and U of the second position are fixed, written as 10 + value).
        Returns (text, record)."""
        ins = insfile.read(text)
        atom, cell, m, w, axis = choose_atom(ins)
        half = spec['half']
        if spec['reduce_u']:
            # no more than the variance along the axis can lose
            half = min(half, np.sqrt(max(0.5 * (w[2] - w[1]), 0.0)))
            m_split = m - half ** 2 * np.outer(axis, axis)
        else:
            m_split = m
        if np.linalg.eigvalsh(m_split)[0] <= 0.003:
            raise ValueError('U not positive definite after the split')
        u_cif = adptbx.u_cart_as_u_cif(cell, (m_split[0, 0], m_split[1, 1], m_split[2, 2],
                                              m_split[0, 1], m_split[0, 2], m_split[1, 2]))
        u_res = (u_cif[0], u_cif[1], u_cif[2], u_cif[5], u_cif[4], u_cif[3])   # U11 U22 U33 U23 U13 U12
        x0 = np.array([c.p for c in atom.site])
        rng = np.random.default_rng(spec.get('seed', 5))

        def offset():
            if not spec.get('jitter'):
                return np.zeros(3)
            return np.array(cell.fractionalize(tuple(rng.normal(0.0, spec['jitter'] / np.sqrt(3), 3))))
        shift = np.array(cell.fractionalize(tuple(half * axis)))

        def line(name, site, code, fixed=False):
            # a coordinate or U written as 10 + value is fixed (m = 1, spec section 4.2)
            add = 10.0 if fixed else 0.0
            return ('%s %d %.6f %.6f %.6f %s %.6f %.6f =\n   %.6f %.6f %.6f %.6f'
                    % ((name, atom.sfac, *(add + v for v in site), code, *(add + v for v in u_res))))
        first = line(atom.name, x0 - shift + offset(), spec['a_code'])
        second = line('ZQ1', x0 + shift + (np.zeros(3) if spec.get('fix_b') else offset()),
                      spec['b_code'], fixed=spec.get('fix_b', False))
        new = text.replace(atom.record.text, 'PART 1\n%s\nPART 2\n%s\nPART 0' % (first, second), 1)
        if new == text:
            raise ValueError('atom record not found')
        record = dict(atom=atom.name, element=atom.element, half_separation=round(float(half), 4),
                      eigenvalues=[round(float(x), 4) for x in w], u_after=[round(float(x), 4) for x in
                                                                            np.linalg.eigvalsh(m_split)])
        return new, record


    def add_fvar(text, values):
        return re.sub(r'^(FVAR[^\n]*)', r'\1 ' + ' '.join(values), text, count=1, flags=re.M)


    def check_hkl(text, rows, fo, sigma):
        """The written file reads back as intended: one line per reflection of 28 characters (the
        terminator excepted), the indices, Fo^2 and sigma within the rounding of '%8.2f', and no
        sigma written as zero."""
        lines = text.splitlines()
        if len(lines) != len(rows) + 1:
            raise ValueError('synthetic .hkl has %d reflections, not %d' % (len(lines) - 1, len(rows)))
        for line, row, value, error in zip(lines, rows, fo, sigma):
            if len(line) != 28:
                raise ValueError('synthetic .hkl line of %d characters: %r' % (len(line), line))
            read = (int(line[0:4]), int(line[4:8]), int(line[8:12]), float(line[12:20]), float(line[20:28]))
            if read[:3] != row[:3] or abs(read[3] - value) > .005 + 1e-9 or abs(read[4] - error) > .005 + 1e-9:
                raise ValueError('synthetic .hkl line does not read back as written: %r' % line)
            if error > 0 and read[4] <= 0:
                raise ValueError('synthetic sigma rounds to zero: %r' % line)


    def synthetic_hkl(split_text, hkl_text, seed=17):
        """Fo^2 = k Fc^2 of the split model (true occupancies TRUE_FVAR) + noise of the original sigmas.

        Fo^2 and sigma are multiplied by one factor, 10^-j with the smallest j that keeps every
        value inside the 8-column field of '%8.2f' (below 99999 and above -9999): a value of
        99999.995 or more takes nine characters and shifts the columns (2022851, 2023294, 2022833).
        OSF is refined, so the scale does not change the answer for a WGHT with a alone; a b term
        (2023294: WGHT .0638 1.4873) weighs P differently when Fo^2 and sigma are scaled, so the
        weights change with the factor.  Both programs read the same file, so the comparison holds.
        Returns (text,
        correlation with the real data, the factor)."""
        xs = p.base.build.build(split_text).xray_structure
        rows = []
        for line in hkl_text.splitlines():
            if len(line) < 28:
                continue
            h, k, l = int(line[0:4]), int(line[4:8]), int(line[8:12])
            if (h, k, l) == (0, 0, 0):
                break
            rows.append((h, k, l, float(line[12:20]), float(line[20:28])))
        indices = flex.miller_index([r[:3] for r in rows])
        ms = miller.set(xs.crystal_symmetry(), indices, anomalous_flag=True)
        fc2 = ms.structure_factors_from_scatterers(xs, algorithm='direct').f_calc().as_intensity_array()
        ins = insfile.read(split_text)
        osf = ins.fvar[0]
        real = np.array([r[3] for r in rows])
        model = np.array(list(fc2.data()))
        # the scale of the deposited data against the model of the real structure is OSF^2 ~ Fo^2/Fc^2
        sigma = np.array([r[4] for r in rows])
        k = osf ** 2
        rng = np.random.default_rng(seed)
        fo = k * model + rng.normal(0.0, 1.0, len(rows)) * sigma
        j = 0
        while max(fo.max(), sigma.max()) * 10.0 ** -j >= 99999 or fo.min() * 10.0 ** -j <= -9999:
            j += 1
        scale = 10.0 ** -j
        fo, sigma = fo * scale, sigma * scale
        out = ['%4d%4d%4d%8.2f%8.2f' % (r[0], r[1], r[2], v, s) for r, v, s in zip(rows, fo, sigma)]
        text = '\n'.join(out) + '\n   0   0   0    0.00    0.00\n'
        check_hkl(text, rows, fo, sigma)
        return text, float(np.corrcoef(real, k * model)[0, 1]), scale


    TRUE_FVAR = ('.55', '.40')          # the occupancies that the synthetic data are made with
    SPECS = {'axis': dict(half=0.3, reduce_u=True),
             'synthetic': dict(half=0.4, reduce_u=False, fix_b=True)}


    def build_inputs(number, method):
        text, hkl = prepared_text(number)
        ins = insfile.read(text)
        if len(ins.fvar) != 1:
            raise ValueError('existing free variables')
        spec = SPECS[method]
        control, record = split_atom(text, dict(spec, a_code='21', b_code='-21', jitter=0.04))
        sump, _ = split_atom(text, dict(spec, a_code='21', b_code='31', jitter=0.04))
        if method == 'synthetic':
            truth, _ = split_atom(text, dict(spec, a_code='21', b_code='31', fix_b=False))
            hkl, correlation, scale = synthetic_hkl(add_fvar(truth, list(TRUE_FVAR)), hkl)
            record['synthetic_correlation_with_real'] = round(correlation, 4)
            record['true_fvar'] = list(TRUE_FVAR)
            record['hkl_scale'] = scale
        control = add_fvar(control, ['.5'])
        sump = add_fvar(sump, ['.5', '.5'])
        return control, sump, hkl, record


    def fvar_rows(payload):
        rows = {r['item']: r for r in payload['rows'] if r['item'].startswith('FVAR')}
        return {k: (r['shelxl'], r['takanawa']) for k, r in rows.items()}


    def attempt(directory, name, text, hkl):
        """Run one comparison; returns a result dict or a dict with the reason it could not be made."""
        try:
            result = final.run_case(directory, name, text, hkl)
        except Exception as exc:  # the reason is the record
            return dict(name=name, status='not compared', reason='%s: %s' % (type(exc).__name__, str(exc)[:300]))
        return dict(name=name, status='compared', converged=result['converged'],
                    failures=len(result['failures']), failed_items=[f['item'] for f in result['failures']][:12],
                    n_restraints=result['n_restraints'], shelxl_n_restraints=result['shelxl']['n_restraints'],
                    restrained_goof=result['restrained_goof'], shelxl_restrained_goof=result['shelxl']['restrained_goof'],
                    last_shift=result['last_shift'], shelxl_last_shift=result['shelxl_last_shift'],
                    fvar=fvar_rows(result))


    def main():
        parser = argparse.ArgumentParser()
        parser.add_argument('--method', choices=['axis', 'synthetic'], default='axis')
        parser.add_argument('--cases', nargs='+', required=True)
        parser.add_argument('--sigmas', nargs='*', type=float, default=[.002, .01, .05, .2])
        parser.add_argument('--control-only', action='store_true')
        parser.add_argument('--complement', action='store_true',
                            help='only: SUMP .55 .005 1 2 on the control (fv2 is also used as 1 - fv2)')
        args = parser.parse_args()
        directory = OUT / args.method
        directory.mkdir(parents=True, exist_ok=True)
        summary = OUT / 'summary.jsonl'
        if args.complement:
            # a SUMP on a free variable that one atom uses as fv and the other as 1 - fv
            for number in args.cases:
                control, sump, hkl, split = build_inputs(number, args.method)
                case = p.shelxl.edited(control, add=['SUMP .55 .005 1 2'])
                record = dict(structure=number, method=args.method, split=split,
                              complement=attempt(directory, number + '_complement', case, hkl))
                print(json.dumps(record), flush=True)
                with (OUT / 'summary_complement.jsonl').open('a') as f:
                    f.write(json.dumps(record) + '\n')
            return
        for number in args.cases:
            record = dict(structure=number, method=args.method)
            try:
                control, sump, hkl, split = build_inputs(number, args.method)
            except Exception as exc:
                record.update(status='no input', reason=str(exc))
                print(json.dumps(record), flush=True)
                with summary.open('a') as f:
                    f.write(json.dumps(record) + '\n')
                continue
            record['split'] = split
            record['control'] = attempt(directory, number + '_control', control, hkl)
            control_result = record['control']
            record['control_passes'] = bool(control_result['status'] == 'compared'
                                           and control_result['converged']
                                           and control_result['failures'] == 0)
            if record['control_passes'] and not args.control_only:
                # the same two free occupancies without the SUMP line, to see what SUMP does
                record['nosump'] = attempt(directory, number + '_nosump', sump, hkl)
                record['sump'] = []
                for sigma in args.sigmas:
                    case = p.shelxl.edited(sump, add=['SUMP 1 %s 1 2 1 3' % sigma])
                    record['sump'].append(dict(sigma=sigma, **attempt(directory, '%s_s%s' % (number, sigma), case, hkl)))
                # a free variable that only SUMP names (fv4 = 1.05 - fv2 - fv3), its value and su compared
                only = add_fvar(sump, ['.1'])
                only = p.shelxl.edited(only, add=['SUMP 1.05 .05 1 2 1 3 1 4'])
                record['sump_only'] = attempt(directory, number + '_only', only, hkl)
            print(json.dumps(record), flush=True)
            with summary.open('a') as f:
                f.write(json.dumps(record) + '\n')


    if __name__ == '__main__':
        main()
