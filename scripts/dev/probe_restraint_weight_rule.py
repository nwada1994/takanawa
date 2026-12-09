"""Does the SUMP weight rule, sigma_eff = max(sigma', |delta|/100), also act in DFIX, DANG, SADI, CHIV, FLAT, DELU?

A research probe (no product code).  shelxl L.S. 1, cycle-1 table (value, esd) read from the .lst.

  rule  : two inputs that differ only in the restraint sigma (sigma1 and sigma2 = 2 sigma1), |delta| > 100 sigma2.
          With a rule sigma_eff = |delta| / 100 for both, so the cycle-1 esd and the new values agree.
  ctrl  : |delta| < 100 sigma1.  The rule cannot act; esd and values differ.
  mid   : (DFIX) sigma1 < |delta| / 100 < sigma2.
  bracket: the rule case with a tiny sigma (A) against the same delta with sigma_B = delta / c (c = 50 ... 200).  If
          sigma_eff = max(sigma', |delta| f), B agrees with A (all values and esds) exactly when c >= 1 / f.
Restrained GooF always differs (its R uses 1/sigma'^2).

Templates: `micro` = probe_restraints_survey.micro() geometry (six C, orthogonal 14 x 15 x 16 cell) with synthetic
reflections (Fo^2 = scale Fc^2 + noise; --noise multiplies the sigmas and the noise: 1 is the usual probe_dfix_weights
size, 20 makes the restraint matter against the data).  `COD <n>` = the deposited structure tests/data/cod/<n>.cif with
the deposited reflections (sigmas times --noise), restraints chosen from its geometry.

PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_restraint_weight_rule.py micro --noise 20
PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/probe_restraint_weight_rule.py cod 2023204 --noise 10
Output: out/restraint-weight-rule/<template>_noise<k>/<case>/, summary.json
"""
import argparse
import io
import json
import random
import re
from pathlib import Path

import numpy as np
from cctbx import adptbx, miller
from cctbx.array_family import flex

import probe_i28_scale as base
import probe_restraints_survey as survey
from takanawa.dev import cifref, shelxl
from takanawa.shelx import insfile

ROOT = Path('out/restraint-weight-rule')
SITES = np.array(survey.SITES, float)
CELL = np.array([14., 15., 16.])
CMDS = ('DFIX', 'DANG', 'SADI', 'CHIV', 'FLAT', 'DELU')
RESTRAINTS = {'DFIX', 'DANG', 'SADI', 'SIMU', 'DELU', 'RIGU', 'ISOR', 'FLAT', 'SAME', 'CHIV', 'BUMP', 'SUMP'}
COUNTS = (10, 20, 30, 40, 45, 49, 50, 55, 60, 70, 80, 90, 95, 99, 100, 101, 105, 110, 120, 150, 200, 250, 300, 350, 400)


# ------------------------------------------------------------------ micro template
def micro_text(sites, u_override=None, osf=.8):
    lines = ["TITL restraint weight rule", "CELL .71073 14 15 16 90 90 90",
             "ZERR 2 .001 .001 .001 0 0 0", "LATT 1", "SFAC C", "DISP C 0 0 0",
             "UNIT 12", "L.S. 1", "WGHT .03 .5", "FVAR %.6f" % osf, "MERG 2"]
    for i, site in enumerate(sites / CELL):
        u = default_u(i)
        if u_override and i in u_override:
            u = u_override[i]
        lines.append("C%d 1 %s 11 %s =\n %s" % (i+1, " ".join("%.9f" % v for v in site),
                     " ".join("%.6f" % v for v in u[:2]), " ".join("%.6f" % v for v in u[2:])))
    return "\n".join(lines + ["HKLF 4", "END", ""])


def default_u(i):  # SHELX order U11 U22 U33 U23 U13 U12
    return (.025 + i*.003, .035 + i*.002, .045 - i*.002, .002 + i*.001, .003 - i*.001, -.001 + i*.001)


def make_data(text, noise, dmin=1.7, seed=141):
    xs = base.build.build(text).xray_structure
    ms = miller.build_set(xs.crystal_symmetry(), anomalous_flag=True, d_min=dmin)
    inten = ms.structure_factors_from_scatterers(xs, algorithm='direct').f_calc().as_intensity_array()
    scale = 3000 / flex.max(inten.data())
    rng = random.Random(seed)
    sig = flex.double(noise*(.10*scale*v + 5) for v in inten.data())
    val = flex.double(scale*v + rng.gauss(0, s) for v, s in zip(inten.data(), sig))
    stream = io.StringIO()
    inten.customized_copy(data=val, sigmas=sig).export_as_shelx_hklf(file_object=stream)
    return stream.getvalue(), scale


def micro_inputs(sites, u_override, noise):
    hkl, scale = make_data(micro_text(sites, u_override), noise)
    return micro_text(sites, u_override, osf=np.sqrt(scale)), hkl      # data are scale * Fc^2: OSF = sqrt(scale)


# ------------------------------------------------------------------ geometry
def vol4(p0, p1, p2, p3):          # a . (b x c), a, b, c = p1 - p0, p2 - p0, p3 - p0 (CHIV: centre p0)
    return float((p1 - p0) @ np.cross(p2 - p0, p3 - p0))


def flat_volume(p0, p1, p2, p3):   # FLAT: triple product of the first three atoms and a later atom
    return float(np.cross(p1 - p0, p2 - p0) @ (p3 - p0))


def u_along(p, ucart, i, j):
    d = p[j] - p[i]
    d /= np.linalg.norm(d)
    return float(d @ ucart[i] @ d), float(d @ ucart[j] @ d)


def micro_ucart(u_override):
    out = []
    for k in range(6):
        u = u_override[k] if u_override and k in u_override else default_u(k)
        u11, u22, u33, u23, u13, u12 = u
        out.append(np.array([[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]]))
    return out


def micro_cases():
    S = SITES
    P = lambda k: S[k-1]
    out = []
    # two sigma scales for the distances: A (sigma1 .002) and B (sigma1 .0005: the restraint counts more against the data)
    sets = {'A': dict(rule=(.002, .5), ctrl=(.002, .1), mid=(.002, .3)),
            'B': dict(rule=(.0005, .2), ctrl=(.0005, .04), mid=(.0005, .075))}
    d12, d13 = np.linalg.norm(P(1)-P(2)), np.linalg.norm(P(1)-P(3))
    v = vol4(P(3), P(2), P(4), P(5))
    sadi = dict(rule=((1, 2), (1, 3)), ctrl=((2, 3), (3, 5)))   # |d1 - d2| / 2 = .553 and .0087
    for sname, kinds in sets.items():
        for kind, (s1, delta) in kinds.items():
            def add(cmd, value, line, atoms, d=delta):
                out.append(dict(cmd=cmd, set=sname, kind=kind, s1=s1, delta=d, value=value, line=line, atoms=atoms,
                                inputs=lambda noise: micro_inputs(S, None, noise)))
            add('DFIX', float(d12), lambda sg, d=delta: 'DFIX %.6f %g C1 C2' % (d12 + d, sg), ['C1', 'C2'])
            if kind != 'mid':
                add('DANG', float(d13), lambda sg, d=delta: 'DANG %.6f %g C1 C3' % (d13 + d, sg), ['C1', 'C3'])
                add('CHIV', v, lambda sg, d=delta: 'CHIV %.6f %g C3' % (v + d, sg), ['C2', 'C3', 'C4', 'C5'])
        for kind in ('rule', 'ctrl'):
            pr = sadi[kind]
            ds = [float(np.linalg.norm(P(a)-P(b))) for a, b in pr]
            out.append(dict(cmd='SADI', set=sname, kind=kind, s1=kinds[kind][0], delta=abs(ds[0]-ds[1])/2, value=ds,
                            line=lambda sg, p=pr: 'SADI %g ' % sg + ' '.join('C%d C%d' % q for q in p),
                            atoms=['C%d' % k for k in sorted({x for p in pr for x in p})],
                            inputs=lambda noise: micro_inputs(S, None, noise)))
    # SADI with three distances (C1 C2, C1 C3, C2 C4: 1.450, 2.556, 2.327): d - mean = -.661 .445 .216;
    # d - mean of the others = -.99 .67 .32.  The bracket agrees from c = 100 delta_ref / (smallest row delta)
    pr = ((1, 2), (1, 3), (2, 4))
    ds = np.array([np.linalg.norm(P(a)-P(b)) for a, b in pr])
    out.append(dict(cmd='SADI3', set='B', kind='rule', s1=.0005, delta=float(np.max(np.abs(ds-ds.mean()))), value=ds.tolist(),
                    line=lambda sg: 'SADI %g C1 C2 C1 C3 C2 C4' % sg, atoms=['C1', 'C2', 'C3', 'C4'],
                    inputs=lambda noise: micro_inputs(S, None, noise)))
    # FLAT C1 C2 C3 C4: one volume, target 0, delta = |V|.  rule: the original sites (|V| = .2871);
    # ctrl: C4 z moved so that |V| = .05.  sigma .001 / .002
    S2 = S.copy()
    S2[3, 2] = 2 + (abs(flat_volume(P(1), P(2), P(3), P(4))) - .05) / 1.74
    for kind, sites in (('rule', S), ('ctrl', S2)):
        vv = flat_volume(sites[0], sites[1], sites[2], sites[3])
        out.append(dict(cmd='FLAT', set='A', kind=kind, s1=.001, delta=abs(vv), value=vv, line=lambda sg: 'FLAT %g C1 C2 C3 C4' % sg,
                        atoms=['C1', 'C2', 'C3', 'C4'], inputs=lambda noise, s=sites: micro_inputs(s, None, noise)))
    # DELU C1 C2: delta = Uz(C1) - Uz(C2) along the bond; C1 isotropic big.  sigma .001 / .002 (the floor is .001)
    for kind, big in (('rule', .45), ('ctrl', .10)):
        u = {0: (big, big, big, 0, 0, 0), 1: (.03, .03, .03, 0, 0, 0)}
        a, b = u_along(S, micro_ucart(u), 0, 1)
        out.append(dict(cmd='DELU', set='A', kind=kind, s1=.001, delta=abs(a-b), value=[a, b], line=lambda sg: 'DELU %g %g C1 C2' % (sg, sg),
                        atoms=['C1', 'C2'], inputs=lambda noise, u=u: micro_inputs(S, u, noise)))
    for case_ in out:
        case_['orth'] = np.diag(CELL)
    return out


# ------------------------------------------------------------------ COD template
def scale_sigmas(hkl, k):
    if k == 1:
        return hkl
    out = []
    for line in hkl.split('\n'):
        if len(line) >= 28 and line[:12].strip() and not line[:12].split() == ['0', '0', '0']:
            s = float(line[20:28]) * k
            if s >= 99999:
                raise RuntimeError('sigma too large for F8.2')
            line = line[:20] + '%8.2f' % s + line[28:]
        out.append(line)
    return '\n'.join(out)


def set_big_u(text, label, u):
    """Give the anisotropic atom `label` U11 = U22 = U33 = u, no off-diagonal terms (DELU acts only on anisotropic pairs).
    The deposited .res writes an atom over two lines ('=' continuation)."""
    lines = text.split('\n')
    for i, line in enumerate(lines):
        w = line.split()
        if w and w[0].upper() == label.upper() and len(w) > 6 and w[1].isdigit():
            j = i
            while lines[j].rstrip().endswith('='):
                j += 1
            lines[i:j+1] = ['%s %s %s %s %s %s %.4f %.4f =' % (w[0], w[1], w[2], w[3], w[4], w[5], u, u),
                            ' %.4f 0 0 0' % u]
            return '\n'.join(lines)
    raise RuntimeError('atom %s not found' % label)


def cod_template(number):
    dep = cifref.read_deposit(Path('tests/data/cod/%s.cif' % number))
    text = shelxl.edited(dep.res_text, drop=RESTRAINTS | base.scenarios.OUTPUT_ONLY | {'MORE'}, ls_cycles=1)
    text = shelxl.with_disp(text, {el: (0., 0.) for el in insfile.read(text).sfac})
    return text, dep.hkl_text


def sym(u):
    u11, u22, u33, u12, u13, u23 = u
    return np.array([[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]])


def cod_geometry(text):
    xs = base.build.build(text).xray_structure
    sc = xs.scatterers()
    labels = [s.label.upper() for s in sc]
    p = np.array(xs.sites_cart())
    heavy = [i for i, s in enumerate(sc) if s.element_symbol().upper() != 'H']
    ucart = [sym(adptbx.u_star_as_u_cart(xs.unit_cell(), s.u_star)) if s.flags.use_u_aniso()
             else np.eye(3) * s.u_iso for s in sc]
    return labels, p, heavy, ucart


def cod_cases(number):
    text, hkl = cod_template(number)
    labels, p, heavy, ucart = cod_geometry(text)
    d = lambda i, j: float(np.linalg.norm(p[i]-p[j]))
    bonds = [(i, j) for a, i in enumerate(heavy) for j in heavy[a+1:] if d(i, j) < 1.65]
    elem = [s.element_symbol().upper() for s in base.build.build(text).xray_structure.scatterers()]
    near = lambda i, j: d(i, j) < (1.25 if 'H' in (elem[i], elem[j]) else 1.75)
    nb = {i: [j for j in range(len(labels)) if j != i and near(i, j)] for i in heavy}
    bondset = set(bonds) | {(j, i) for i, j in bonds}
    paths = [(a, b, c) for (a, b) in bonds for c in nb[b] if c in heavy and c != a and (b, c) in bondset]
    chains = [(a, b, c, e) for (a, b, c) in paths for e in nb[c] if e in heavy and e not in (a, b)]
    out = []
    sets = {'B': dict(rule=(.0005, .2), ctrl=(.0005, .04), mid=(.0005, .075))}
    # DFIX / DANG / CHIV: first suitable atoms
    b0 = bonds[0]
    a, b, c = paths[0]
    centres = [i for i in heavy if len(nb[i]) == 3 and all(j in heavy for j in nb[i])]
    c0 = centres[0]
    # SADI: rule = a bond and the 1-3 distance of the path; ctrl = the two most similar bonds sharing no restriction
    bpairs = sorted(((abs(d(*x)-d(*y)), x, y) for k, x in enumerate(bonds) for y in bonds[k+1:]))
    lab = lambda *ix: [labels[i] for i in ix]
    base_ins = text
    for sname, kinds in sets.items():
        for kind, (s1, delta) in kinds.items():
            def add(cmd, value, line, atoms, d_=delta, ins=base_ins):
                out.append(dict(cmd=cmd, set=sname, kind=kind, s1=s1, delta=d_, value=value, line=line, atoms=atoms,
                                inputs=lambda noise, ins=ins: (ins, scale_sigmas(hkl, noise))))
            add('DFIX', d(*b0), lambda sg, dd=delta: 'DFIX %.6f %g %s %s' % (d(*b0) + dd, sg, *lab(*b0)), lab(*b0))
            if kind != 'mid':
                add('DANG', d(a, c), lambda sg, dd=delta: 'DANG %.6f %g %s %s' % (d(a, c) + dd, sg, labels[a], labels[c]), lab(a, c))
                vc = vol4(p[c0], *[p[j] for j in nb[c0]])
                add('CHIV', vc, lambda sg, dd=delta: 'CHIV %.6f %g %s' % (vc + dd, sg, labels[c0]), lab(c0, *nb[c0]))
    # SADI
    bondlist = [(a, b), (a, c)]       # a-b bond and the a...c distance of the path
    ds = [d(a, b), d(a, c)]
    for kind, s1, pr in (('rule', .0005, bondlist), ('ctrl', .0005, [bpairs[0][1], bpairs[0][2]])):
        dd = [d(*x) for x in pr]
        out.append(dict(cmd='SADI', set='B', kind=kind, s1=s1, delta=abs(dd[0]-dd[1])/2, value=dd,
                        line=lambda sg, pr=pr: 'SADI %g %s %s %s %s' % (sg, *lab(*pr[0]), *lab(*pr[1])),
                        atoms=sorted({labels[i] for x in pr for i in x}),
                        inputs=lambda noise: (base_ins, scale_sigmas(hkl, noise))))
    # FLAT: rule = a chain of four heavy atoms with the largest |V| ; ctrl = the smallest |V|
    fl = sorted(chains, key=lambda ch: abs(flat_volume(*[p[i] for i in ch])))
    for kind, ch, s1 in (('ctrl', fl[0], .001), ('rule', fl[-1], .0002)):   # rule: |V| .09 > 100 * .0004
        vv = flat_volume(*[p[i] for i in ch])
        out.append(dict(cmd='FLAT', set='B', kind=kind, s1=s1, delta=abs(vv), value=vv,
                        line=lambda sg, ch=ch: 'FLAT %g %s %s %s %s' % (sg, *lab(*ch)), atoms=lab(*ch),
                        inputs=lambda noise: (base_ins, scale_sigmas(hkl, noise))))
    # DELU: atom i of the first bond with a big (rule) or ordinary-but-large (ctrl) isotropic-like anisotropic U
    i, j = b0
    for kind, big in (('rule', .45), ('ctrl', .10)):
        ins = set_big_u(base_ins, labels[i], big)
        labs, pp, hv, uc = cod_geometry(ins)
        a_, b_ = u_along(pp, uc, i, j)
        out.append(dict(cmd='DELU', set='B', kind=kind, s1=.001, delta=abs(a_-b_), value=[a_, b_],
                        line=lambda sg: 'DELU %g %g %s %s' % (sg, sg, *lab(i, j)), atoms=lab(i, j),
                        inputs=lambda noise, ins=ins: (ins, scale_sigmas(hkl, noise))))
    orth = np.array(base.build.build(text).xray_structure.unit_cell().orthogonalization_matrix()).reshape(3, 3)
    for case_ in out:
        case_['orth'] = orth
    return out


# ------------------------------------------------------------------ running and comparing
def run(outdir, name, text, hkl, line, sigma, reuse, cycles=1):
    ins = shelxl.edited(text, ls_cycles=cycles, add=['MORE 3', line(sigma)])
    row = survey.run_one(outdir, name, ins, hkl, reuse)
    lst = (outdir / name / 't.lst').read_text(encoding='latin-1')
    return row, base.printed_shifts(lst)


def compare(t1, t2, atoms):
    atoms = {a.upper() for a in atoms}
    keys = [k for k in t1 if k in t2 and k.split()[-1] in atoms and k != 'OSF']
    ratios = [t2[k][1] / t1[k][1] for k in keys if t1[k][1] > 0]
    allkeys = [k for k in t1 if k in t2]
    return dict(n=len(keys), ratio_min=min(ratios), ratio_max=max(ratios), ratio_median=float(np.median(ratios)),
                dvalue_max=max(abs(t2[k][0]-t1[k][0]) for k in keys),
                dvalue_all=max(abs(t2[k][0]-t1[k][0]) for k in allkeys),
                desd_all=max(abs(t2[k][1]-t1[k][1]) for k in allkeys),
                n_all=len(allkeys))


def takanawa_su(directory):
    """takanawa's su of every displayed parameter at the start of the saved input (the matrix of L.S. 0; shelxl's cycle-1 esd
    is made from the same start)."""
    r = base.refinement((directory / 't.ins').read_text(encoding='latin-1'), (directory / 't.hkl').read_text(encoding='latin-1'))
    r._setup()
    r._set_weighting()
    r.ls.build_up()
    r.build_covariance()
    cov = r.ls.covariance_matrix().matrix_packed_u_as_symmetric().as_numpy_array()
    n = len(cov)
    inverse = np.zeros((n + 1, n + 1))
    inverse[1:, 1:] = cov * r.su_scale() ** 2
    names = list(base.displayed_step(r, np.zeros(n + 1)))
    columns = [base.displayed_step(r, b) for b in np.eye(n + 1)]
    mapping = np.array([[c[k] for c in columns] for k in names])
    su = np.sqrt(np.maximum(np.einsum('ij,jk,ik->i', mapping, inverse, mapping), 0))
    return {k.upper(): float(s) for k, s in zip(names, su)}


def takanawa_compare(outdir, tag, t1, t2, atoms):
    a1, a2 = takanawa_su(outdir / (tag + '_s1')), takanawa_su(outdir / (tag + '_s2'))
    atoms = {x.upper() for x in atoms}
    keys = [k for k in t1 if k in a1 and k in t2 and k != 'OSF' and k.split()[-1] in atoms and a1[k] > 0 and t1[k][1] > 0]
    rr = [a2[k] / a1[k] for k in keys]
    s1 = [a1[k] / t1[k][1] for k in keys]
    s2 = [a2[k] / t2[k][1] for k in keys]
    return dict(tk_ratio_min=min(rr), tk_ratio_max=max(rr), tk_over_sh1_min=min(s1), tk_over_sh1_max=max(s1),
                tk_over_sh2_min=min(s2), tk_over_sh2_max=max(s2))


def pair_runs(outdir, case, noise, reuse, with_takanawa=False):
    text, hkl = case['inputs'](noise)
    tag = '%s_%s_%s' % (case['cmd'], case['set'], case['kind'])
    s1, s2 = case['s1'], 2 * case['s1']
    r1, t1 = run(outdir, tag + '_s1', text, hkl, case['line'], s1, reuse)
    r2, t2 = run(outdir, tag + '_s2', text, hkl, case['line'], s2, reuse)
    info = dict(cmd=case['cmd'], set=case['set'], kind=case['kind'], sigma1=s1, sigma2=s2, delta=case['delta'],
                delta_over_100=case['delta']/100, value=case['value'], atoms=case['atoms'])
    info.update(compare(t1, t2, case['atoms']))
    info.update(goof1=r1['restrained_goof'], goof2=r2['restrained_goof'], n_restraints=r1['n_restraints'])
    # a pair with no restraint (e.g. a CHIV centre shelxl ignores) is not a test of the rule
    info['has_restraint'] = min(r1['n_restraints'], r2['n_restraints']) >= 1
    if with_takanawa:
        info.update(takanawa_compare(outdir, tag, t1, t2, case['atoms']))
    return info


def bracket(outdir, case, noise, reuse):
    text, hkl = case['inputs'](noise)
    tag = '%s_%s_bracket' % (case['cmd'], case['set'])
    delta = case['delta']
    sigma_a = max(delta / 500, .0001)
    _, ta = run(outdir, tag + '_A', text, hkl, case['line'], sigma_a, reuse)
    rows = []
    for c in COUNTS:
        _, tb = run(outdir, '%s_c%g' % (tag, c), text, hkl, case['line'], delta / c, reuse)
        cmp_ = compare(ta, tb, case['atoms'])
        rows.append(dict(c=c, dvalue_all=cmp_['dvalue_all'], desd_all=cmp_['desd_all'], ratio_min=cmp_['ratio_min'], ratio_max=cmp_['ratio_max']))
    agree = [r['c'] for r in rows if r['dvalue_all'] == 0 and r['desd_all'] == 0]
    return dict(cmd=case['cmd'], set=case['set'], delta=delta, sigma_a=sigma_a, rows=rows, agree_from=min(agree) if agree else None,
                disagree_up_to=max([r['c'] for r in rows if r['c'] not in agree], default=None))


def final_runs(outdir, case, noise, reuse, cycles):
    """Does the difference survive convergence?  shelxl and takanawa, `cycles` cycles, sigma1 and sigma2 = 2 sigma1: the
    final coordinates of the atoms (Angstrom) compared between shelxl sigma1 / sigma2, takanawa sigma1 / sigma2, and
    shelxl / takanawa at each sigma.  The listing's last shift/esd is kept to judge convergence."""
    from takanawa import job
    text, hkl = case['inputs'](noise)
    tag = '%s_%s_%s_final' % (case['cmd'], case['set'], case['kind'])
    atoms = {a.upper() for a in case['atoms']}
    results = {}
    for which, sigma in (('s1', case['s1']), ('s2', 2 * case['s1'])):
        run(outdir, '%s_sh_%s' % (tag, which), text, hkl, case['line'], sigma, reuse, cycles)
        directory = outdir / ('%s_tk_%s' % (tag, which))
        directory.mkdir(parents=True, exist_ok=True)
        (directory / 't.ins').write_text(shelxl.edited(text, ls_cycles=cycles, add=['MORE 3', case['line'](sigma)]), encoding='latin-1')
        (directory / 't.hkl').write_text(hkl, encoding='latin-1')
        for f in ('t.lst', 't.res'):
            (directory / f).unlink(missing_ok=True)
        try:
            job.run(str(directory / 't'), threads=1)
        except Exception as e:                       # a takanawa stop is a result
            results['tk_' + which] = None
            (directory / 'error.txt').write_text(repr(e))
            continue
        for kind, d in (('sh', outdir / ('%s_sh_%s' % (tag, which))), ('tk', directory)):
            sites = {}
            for line in (d / 't.res').read_text(encoding='latin-1').split('\n'):
                w = line.split()
                if len(w) >= 6 and w[0].upper() in atoms and w[1].isdigit():
                    sites[w[0].upper()] = case['orth'] @ np.array([float(x) for x in w[2:5]])
            results['%s_%s' % (kind, which)] = sites
    def diff(a, b):
        if a is None or b is None:
            return None
        return float(max(np.linalg.norm(a[k] - b[k]) for k in a))
    r = {k: results.get(k) for k in ('sh_s1', 'sh_s2', 'tk_s1', 'tk_s2')}
    out = dict(cmd=case['cmd'], set=case['set'], cycles=cycles, sigma1=case['s1'], delta=case['delta'],
               sh_s1_vs_s2=diff(r['sh_s1'], r['sh_s2']), tk_s1_vs_s2=diff(r['tk_s1'], r['tk_s2']),
               sh_vs_tk_s1=diff(r['sh_s1'], r['tk_s1']), sh_vs_tk_s2=diff(r['sh_s2'], r['tk_s2']))
    for which in ('s1', 's2'):
        lst = (outdir / ('%s_sh_%s' % (tag, which)) / 't.lst').read_text(encoding='latin-1')
        m = re.findall(r'Mean shift/esd =\s*(\S+)\s+Maximum =\s*(\S+)', lst)
        out['shelxl_last_max_shift_' + which] = float(m[-1][1]) if m else None
    return out


def summary_name(args):
    name = 'summary' + ('_takanawa' if args.takanawa else '') + ('_' + '_'.join(args.only) if args.only else '')
    return name + '.json'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('template', choices=['micro', 'cod'])
    ap.add_argument('number', nargs='?')
    ap.add_argument('--noise', type=float, default=1.0)
    ap.add_argument('--only', nargs='*')
    ap.add_argument('--no-bracket', action='store_true')
    ap.add_argument('--no-pairs', action='store_true')
    ap.add_argument('--reuse', action='store_true')
    ap.add_argument('--dry', action='store_true')
    ap.add_argument('--final', type=int, default=0, help='instead of the cycle-1 pairs: N cycles, shelxl and takanawa, rule cases only')
    ap.add_argument('--takanawa', action='store_true', help='also compute the takanawa su at the start of each saved input')
    args = ap.parse_args()
    name = args.template if args.template == 'micro' else args.number
    outdir = ROOT / ('%s_noise%g' % (name, args.noise))
    outdir.mkdir(parents=True, exist_ok=True)
    cases = micro_cases() if args.template == 'micro' else cod_cases(args.number)
    pairs, brackets = [], []
    for case in cases:
        if args.only and case['cmd'] not in args.only:
            continue
        if args.dry:
            print(json.dumps({k: v for k, v in case.items() if k not in ('line', 'inputs')}), case['line'](case['s1']))
            continue
        if args.final:
            if case['kind'] == 'rule' and (case['set'] == 'B' or case['cmd'] in ('FLAT', 'DELU')):
                info = final_runs(outdir, case, args.noise, args.reuse, args.final)
                pairs.append(info)
                print(json.dumps(info), flush=True)
                (outdir / ('final_%d.json' % args.final)).write_text(json.dumps(pairs, indent=1) + '\n')
            continue
        if not args.no_pairs:
            info = pair_runs(outdir, case, args.noise, args.reuse, args.takanawa)
            pairs.append(info)
            print(json.dumps(info), flush=True)
        if not args.no_bracket and not args.final and case['kind'] == 'rule' and (case['set'] == 'B' or case['cmd'] in ('FLAT', 'DELU')):
            info = bracket(outdir, case, args.noise, args.reuse)
            brackets.append(info)
            print(json.dumps({k: v for k, v in info.items() if k != 'rows'}), flush=True)
        (outdir / summary_name(args)).write_text(json.dumps(dict(pairs=pairs, brackets=brackets), indent=1) + '\n')


if __name__ == '__main__':
    main()
