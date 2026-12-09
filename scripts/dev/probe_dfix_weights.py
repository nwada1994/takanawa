"""Bounded DFIX/DANG experiments; never alter product input policy or code.

Run with PYTHONPATH=src and the main checkout's Python. Raw SHELXL outputs
are cached with the survey helper's input/output hashes and exit checks.
"""
from __future__ import annotations

import argparse
import io
import json
from pathlib import Path
import random
import re

import probe_restraints_survey as survey
import probe_i28_scale as base
import probe_shift_cycles as cycles
import numpy as np
from cctbx import miller, sgtbx
from cctbx.array_family import flex
from takanawa.dev import shelxl
from takanawa.shelx import restraints as selectors
from takanawa.shelx import insfile


DROP = {'DFIX', 'DANG', 'SADI', 'SIMU', 'DELU', 'RIGU', 'ISOR', 'FLAT', 'SAME'}


def micro(group='centric', merg=2):
    text = survey.micro()
    if group != 'centric':
        sym = '' if group == 'polar' else '\nSYMM .5-X,-Y,.5+Z\nSYMM .5+X,.5-Y,-Z\nSYMM -X,.5+Y,.5-Z'
        text = text.replace('LATT 1', 'LATT -1'+sym)
        text = text.replace('UNIT 12','UNIT 6' if group=='polar' else 'UNIT 24')
    return shelxl.edited(text, add=['MERG %d'%merg])


def data(text, dmin=1.7, seed=141):
    xs = base.build.build(text).xray_structure
    ms = miller.build_set(xs.crystal_symmetry(), anomalous_flag=True, d_min=dmin)
    intensity = ms.structure_factors_from_scatterers(xs, algorithm='direct').f_calc().as_intensity_array()
    scale = 3000 / flex.max(intensity.data())
    rng = random.Random(seed)
    sigmas = flex.double(.10*scale*v+5 for v in intensity.data())
    values = flex.double(scale*v+rng.gauss(0,s) for v,s in zip(intensity.data(),sigmas))
    stream = io.StringIO()
    intensity.customized_copy(data=values,sigmas=sigmas).export_as_shelx_hklf(file_object=stream)
    return stream.getvalue()


def state(text, hkl, k0=None):
    r = base.refinement(shelxl.edited(text,drop=DROP),hkl)
    if k0 is None:
        r.evaluate(max_builds=500,tolerance=1e-13)
        k0 = r.scale
    return r,snapshot(r,k0)


def snapshot(r,k0):
    r.scale = k0
    r._setup()
    r.ls.build_up()
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    linear = r.ls.one_h_linearisation
    design = []
    for h in r.fo_sq.indices():
        linear.linearise(h)
        design.append((jac*linear.grad_observable).as_numpy_array().copy())
    y = r.ls.fc_sq.data().as_numpy_array().copy()
    o,w = r.fo_sq.data().as_numpy_array(),r.ls.weights.as_numpy_array().copy()
    k = float(w@(o*y)/(w@(y*y)))
    a = np.column_stack((2*np.sqrt(k)*y,k*np.array(design)))
    n = len(o)
    nf = n-r.fo_sq.n_bijvoet_pairs() if r.fo_sq.anomalous_flag() else n
    return dict(k=k,k0=k0,Q=float(w@(o-k*y)**2),n=n,nf=nf,p=a.shape[1],
                  normal=a.T@(w[:,None]*a),rhs=a.T@(w*(o-k*y)),w=w,y=y,o=o,design=np.array(design))


def bond(r, labels, operation='x,y,z'):
    xs = r.model.xray_structure
    names = [a.label.upper() for a in xs.scatterers()]
    i,j = [names.index(s.upper()) for s in labels]
    op = sgtbx.rt_mx(operation)
    rot = np.array(op.r().as_double()).reshape(3,3)
    orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3,3)
    sites = np.array(xs.sites_frac())
    delta = orth@(sites[i]-np.array(op*tuple(sites[j])))
    distance = float(np.linalg.norm(delta))
    grad = delta@orth/distance
    pm = xs.parameter_map()
    full = np.zeros(pm.n_parameters)
    if pm[i].site>=0:
        full[pm[i].site:pm[i].site+3] += grad
    if pm[j].site>=0:
        full[pm[j].site:pm[j].site+3] -= grad@rot
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    return distance,np.r_[0,jt@full]


def restrained(eq, rows, factor, damp=.7):
    normal,rhs = eq['normal'].copy(),eq['rhs'].copy()
    for row,delta,sigma in rows:
        normal += factor/sigma**2*np.outer(row,row)
        rhs += factor/sigma**2*row*delta
    normal[np.diag_indices(len(normal))] *= 1+damp/1000
    return np.linalg.solve(normal,rhs),np.linalg.inv(normal)


def _refined_keys(r):
    """Display keys of the independent parameters, the columns of the least-squares
    Jacobian. _parameter_names() names each one after the full parameter that dominates
    its row, so the set comes from the derivative rows and not from the size of a step:
    a dependent coordinate or U of a special position (a function of an independent
    parameter, not one itself) is not in it, and neither is a fixed one."""
    return {' '.join(name) for name in r._parameter_names()}


def _not_in_table(r):
    """Labels of dependent hydrogen coordinates, including rotating AFIX groups. SHELXL does not
    refine them, so the cycle table has no row for them; the model moves them with
    a parent atom."""
    labels = r._display_labels()
    kinds = [g.kind for g in r.model.afix_groups]
    return {labels[i] for i, atom in enumerate(r.model.ins.atoms)
            if atom.afix_group is not None and (kinds[atom.afix_group] in ('riding_h','riding','rotating')
            or (kinds[atom.afix_group] == 'rigid' and atom.element.upper() in ('H', 'D')))}


def _expected_printed(r, names, printed, what):
    """Every independent parameter among `names`, other than riding atoms, must be in the
    .lst table: a missing one is a failure, never a silently shorter comparison. OSF is
    left out, as before: this probe does not check the scale here. The set does not
    depend on the step, so a parameter the step leaves at 0 (near convergence, or a
    right-hand side that cancels) is still checked."""
    refined = _refined_keys(r)
    skipped = _not_in_table(r)
    expected = [name for name in names
                if name in refined and name!='OSF' and name.split()[-1] not in skipped]
    missing = [name for name in expected if name.upper() not in printed]
    if missing:
        raise RuntimeError('Predicted %s not printed in the .lst: %s' % (what, ', '.join(missing)))
    return expected


def value_errors(r, shift, printed, initial):
    predicted = base.displayed_step(r,shift)
    _expected_printed(r, list(predicted), printed, 'cycle values')
    errors = {key:float(initial[key]+v-printed[key.upper()][0]) for key,v in predicted.items()
              if key!='OSF' and key.upper() in printed}
    if not errors:
        raise RuntimeError('No comparable cycle parameters')
    return dict(max_error=max(abs(v) for v in errors.values()),n=len(errors),errors=errors)


def su_errors(r, inverse, scale, printed):
    names = list(base.displayed_step(r,np.zeros(len(inverse))))
    columns = [base.displayed_step(r,b) for b in np.eye(len(inverse))]
    mapping = np.array([[column[name] for column in columns] for name in names])
    expected = _expected_printed(r, names, printed, 'su')
    sigmas = np.sqrt(np.maximum(np.einsum('ij,jk,ik->i',mapping,inverse,mapping)*scale,0))
    # a printed su below .0005 has too few digits to compare at 1%: not a missing row
    ratios = {name:float(s/printed[name.upper()][1]) for name,s in zip(names,sigmas)
              if name in expected and printed[name.upper()][1]>=.0005}
    return dict(n=len(ratios),n_printed=len(expected),median_ratio=float(np.median(list(ratios.values()))) if ratios else None,
                max_relative_error=max((abs(v-1) for v in ratios.values()),default=None),ratios=ratios)


def observe(args,name,text,hkl):
    summary = survey.run_one(args.output,name,text,hkl,args.reuse)
    directory = args.output/name
    lst = (directory/'t.lst').read_text(encoding='latin-1')
    if not re.search(r'for\s+\d+ data and\s+\d+ /\s*\d+ parameters',lst):
        raise RuntimeError('No data/parameter count: '+name)
    return summary,lst


def weights(args, keyword='DFIX'):
    results = []
    for group,merg in [('centric',2),('nonpolar',2),('nonpolar',3)]:
        text = micro(group,merg)
        hkl = data(text)
        r,eq = state(text,hkl)
        text = base.scenarios.with_osf(text,np.sqrt(eq['k']))
        k0 = float(re.search(r'^FVAR\s+(\S+)',text,re.M)[1])**2
        r,eq = state(text,hkl,k0)
        for sigma in (.002,.2):
            target = 1.6
            distance,row = bond(r,('C1','C2'))
            rows = [(row,target-distance,sigma)]
            R = ((target-distance)/sigma)**2
            name = '%s_m%d_s%g'%(group,merg,sigma)
            if keyword=='DANG':
                name += '_dang'
            current = shelxl.edited(text,ls_cycles=1,add=['MORE 3','DAMP .7 1000000',
                                   '%s %g %g C1 C2'%(keyword,target,sigma)])
            summary,lst = observe(args,name,current,hkl)
            printed = base.printed_shifts(lst)
            initial = base.initial_values(r,np.sqrt(k0))
            predictions = {}
            for key,factor in [('Q/n',eq['Q']/eq['n']),('Q/nf',eq['Q']/eq['nf']),('unit',1.)]:
                step,inverse = restrained(eq,rows,factor)
                predictions[key] = value_errors(r,.75*step,printed,initial)
            step,inverse = restrained(eq,rows,eq['Q']/eq['n'])
            scales = {'data_nf':eq['Q']/(eq['nf']-eq['p']),
                      'restrained_nf':(eq['Q']+eq['Q']/eq['n']*R)/(eq['nf']+1-eq['p']),
                      'restrained_n':(eq['Q']+eq['Q']/eq['n']*R)/(eq['n']+1-eq['p'])}
            result = dict(case=name,**{k:eq[k] for k in ('n','nf','p','Q')},R=R,summary=summary,
                          predictions=predictions,su={k:su_errors(r,inverse,s,printed) for k,s in scales.items()})
            results.append(result)
            (args.output/('weights.json' if keyword=='DFIX' else 'dang.json')).write_text(json.dumps(results,indent=2)+'\n')
    return results


def dang(args):
    return weights(args,'DANG')


def scalar(args):
    from smtbx.refinement import constraints
    from takanawa.normal_eqns import data_normal_equations

    class ExtraScalar:
        constrained_parameters = ()

        def add_to(self,rp):
            self.parameter = rp.add(constraints.independent_scalar_parameter,.7)

    r = base.refinement(micro(),data(micro()))
    old = r.n_parameters
    extra = ExtraScalar()
    r.constraints.append(extra)
    r._setup()
    r.ls.build_up(objective_only=True)
    normal,rhs = data_normal_equations(r.ls)
    matrix = normal.matrix_packed_u_as_symmetric().as_numpy_array()
    index = extra.parameter.index
    shift = np.zeros(r.reparametrisation.n_independents)
    shift[index] = .1
    r.reparametrisation.apply_shifts(flex.double(shift))
    r.reparametrisation.linearise()
    r.reparametrisation.store()
    result = dict(old_p=old,new_p=r.n_parameters,index=index,
                  max_data_normal_column=float(np.max(abs(matrix[:,index]))),
                  rhs=float(rhs[index]),shifted_value=float(extra.parameter.value),
                  jacobian_rows=r.reparametrisation.jacobian_transpose_matching_grad_fc().n_rows)
    (args.output/'scalar.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
    return result


def statistics(args):
    results = []
    for group,merg in [('centric',2),('nonpolar',2),('nonpolar',3),('polar',2)]:
        text = micro(group,merg)
        hkl = data(text)
        r,eq = state(text,hkl)
        text = base.scenarios.with_osf(text,np.sqrt(eq['k']))
        k0 = float(re.search(r'^FVAR\s+(\S+)',text,re.M)[1])**2
        r,eq = state(text,hkl,k0)
        R = ((1.6-bond(r,('C1','C2'))[0])/.02)**2+((2.6-bond(r,('C1','C3'))[0])/.07)**2
        for ls in (0,1):
            name = 'stats_%s_m%d_ls%d'%(group,merg,ls)
            current = shelxl.edited(text,ls_cycles=ls,add=['MORE 3','DAMP .7 0.000000001',
                                      'DFIX 1.6 .02 C1 C2','DANG 2.6 .07 C1 C3'])
            summary,lst = observe(args,name,current,hkl)
            p = eq['p']
            count = 2+(r.n_origin_fixing if ls else 0)
            # The ratio removes the LS0 scale convention and final Q print noise.
            n = eq['n']
            candidates = {key:summary['goof']*np.sqrt((n-p)*(1+R/den)/(den+count-p))
                          for key,den in [('n',n),('nf',eq['nf'])]}
            results.append(dict(case=name,n=n,nf=eq['nf'],p=p,R=R,count=count,
                                predictions=candidates,summary=summary))
            (args.output/'statistics.json').write_text(json.dumps(results,indent=2)+'\n')
    return results


def semantics(args):
    text = micro()
    hkl = data(text)
    definitions = {
        'neg_dfix_active':['DFIX -1.6 .02 C1 C2'],
        'neg_dfix_inactive':['DFIX -1.3 .02 C1 C2'],
        'neg_dang_active':['DANG -1.6 .02 C1 C2'],
        'neg_dang_inactive':['DANG -1.3 .02 C1 C2'],
        'pos_dang':['DANG 1.3 .02 C1 C2'],
        'neg_cross':['DFIX -1.48 .02 C1 C2','DFIX 1.7 .002 C1 C2'],
        'neg_enter':['DFIX -1.43 .02 C1 C2','DFIX 1.2 .002 C1 C2'],
        'defs_dang':['DEFS .03 .2 .005 .06','DANG 1.6 C1 C2'],
        'explicit_dang':['DANG 1.6 .06 C1 C2'],
        'default_dang':['DANG 1.6 C1 C2'],
        'explicit_default_dang':['DANG 1.6 .04 C1 C2'],
    }
    results = []
    for name,lines in definitions.items():
        freeze = not name.startswith('neg_cross') and not name.startswith('neg_enter')
        current = shelxl.edited(text,ls_cycles=3 if not freeze else 1,
                               add=['MORE 3','DAMP .7 '+('0.000000001' if freeze else '1000000')]+lines)
        summary,lst = observe(args,name,current,hkl)
        results.append(dict(case=name,summary=summary,
                            counts=re.findall(r'Restrained GooF =\s*([\d.]+) for\s+(\d+) restraints',lst),
                            restraint_lines=[s.strip() for s in lst.splitlines() if re.search(r'\s(?:DFIX|DANG)\s+C1',s)]))
    (args.output/'semantics.json').write_text(json.dumps(results,indent=2)+'\n')
    return results


def fvar(args):
    results = []
    for kw in ('DFIX','DANG'):
        for target in (21.5,-21.5):
            for linked in (False,True):
                text = micro().replace('FVAR .8','FVAR .8 .7')
                if linked:
                    text = text.replace('11 0.025000','21 0.025000')
                hkl = data(text)
                name = 'fv_%s_%s_%s'%(kw,'positive' if target>0 else 'negative','linked' if linked else 'only')
                current = shelxl.edited(text,ls_cycles=5,add=['MORE 3','DAMP .7 1000000',
                                               '%s %g .02 C1 C2'%(kw,target)])
                summary,lst = observe(args,name,current,hkl)
                results.append(dict(case=name,summary=summary,
                                    parameters=shelxl.read_listing(lst).parameters,
                                    counts=re.findall(r'for\s+(\d+) data and\s+\d+ /\s*(\d+) parameters',lst),
                                    restraint_lines=[s.strip() for s in lst.splitlines() if re.search(r'\s(?:DFIX|DANG)\s+C1',s)]))
                (args.output/'fvar.json').write_text(json.dumps(results,indent=2)+'\n')
    return results


def history(args):
    results = []
    for group,merg in [('centric',2),('nonpolar',2),('nonpolar',3)]:
        truth = micro(group,merg)
        hkl = data(truth,dmin=1.0)
        text = base.coordinates(truth,.025,seed=142)
        r,eq = state(text,hkl)
        text = base.scenarios.with_osf(text,.7*np.sqrt(eq['k']))
        k0 = float(re.search(r'^FVAR\s+(\S+)',text,re.M)[1])**2
        target = round(bond(r,('C1','C2'))[0]+.03,6)
        current = shelxl.edited(text,ls_cycles=4,add=['MORE 3','DAMP .7 1000000',
                                     'DFIX %.6f .002 C1 C2'%target])
        name = 'history_dense_%s_m%d'%(group,merg)
        summary,lst = observe(args,name,current,hkl)
        tables = cycles.tables(lst)
        hypotheses = {}
        for hypothesis in ('current','previous','reweighted'):
            r,_ = state(text,hkl,k0)
            scale = k0
            previous_step = np.zeros(r.n_parameters)
            previous_q = None
            rows = []
            for number,table in enumerate(tables,1):
                eq = snapshot(r,scale)
                transform = np.ones(eq['p'])
                transform[0] = 1/(2*np.sqrt(eq['k']))
                eq['normal'] *= transform[:,None]*transform[None,:]
                eq['rhs'] *= transform
                distance,row = bond(r,('C1','C2'))
                if hypothesis=='previous' and previous_q is not None:
                    q = previous_q
                elif hypothesis=='reweighted':
                    p = (np.maximum(eq['o'],0)+2*eq['k']*eq['y'])/3
                    sig = r.fo_sq.sigmas().as_numpy_array()
                    w = 1/(sig**2+(r.a*p)**2+r.b*eq['k']*p)
                    kk = float(w@(eq['o']*eq['y'])/(w@(eq['y']**2)))
                    q = float(w@(eq['o']-kk*eq['y'])**2)
                else:
                    q = eq['Q']
                raw,_ = restrained(eq,[(row,target-distance,.002)],q/eq['n'])
                applied = cycles.history_step(raw,previous_step)
                initial = base.initial_values(r,np.sqrt(scale))
                errors = value_errors(r,applied,table['rows'],initial)
                rows.append(dict(cycle=number,Q=eq['Q'],lambda_Q=q,**errors))
                r.reparametrisation.apply_shifts(flex.double(applied[1:]))
                r.reparametrisation.linearise()
                r.reparametrisation.store()
                scale = eq['k']+applied[0]
                previous_step,previous_q = raw,eq['Q']
            hypotheses[hypothesis] = rows
        results.append(dict(case=name,summary=summary,predictions=hypotheses))
        (args.output/'history.json').write_text(json.dumps(results,indent=2)+'\n')
    return results


def finite_difference(r,labels,operation):
    distance,row = bond(r,labels,operation)
    numerical = np.zeros(len(row))
    eps = 1e-7
    for i in range(1,len(row)):
        shift = np.zeros(len(row)-1)
        shift[i-1] = eps
        r.reparametrisation.apply_shifts(flex.double(shift))
        r.reparametrisation.linearise()
        r.reparametrisation.store()
        plus = bond(r,labels,operation)[0]
        r.reparametrisation.apply_shifts(flex.double(-2*shift))
        r.reparametrisation.linearise()
        r.reparametrisation.store()
        minus = bond(r,labels,operation)[0]
        r.reparametrisation.apply_shifts(flex.double(shift))
        r.reparametrisation.linearise()
        r.reparametrisation.store()
        numerical[i] = (plus-minus)/(2*eps)
    labels_map = ['OSF']+[' '.join(pair) for pair in r._parameter_names()]
    differences = {label:dict(analytic=float(a),numerical=float(b),error=float(a-b))
                   for label,a,b in zip(labels_map,row,numerical) if abs(a-b)>1e-6}
    return dict(distance=distance,analytic_norm=float(np.linalg.norm(row)),differences=differences,
                max_error=float(np.max(abs(row-numerical))),
                relative_error=float(np.max(abs(row-numerical))/max(1,np.max(abs(row)))))


def chain(args):
    riding = survey.probe.ins_text(1)
    riding = '\n'.join(line for line in riding.splitlines() if not line.startswith(('O2','PART')))
    riding = riding.replace('FVAR 1.0 0.6','FVAR .8')+'\n'
    cases = [('riding_external',riding,('O1','H3A'),'x,y,z'),
             ('riding_parent',riding,('C3','H3A'),'x,y,z'),
             ('special',shelxl.edited(survey.probe.npd_axis_ins_text(physical=True).replace(
                 'UNIT 8','DISP C 0 0 0\nUNIT 8'),drop={'DAMP'}),('C1','SP5'),'x,y,z'),
             ('eqiv',micro(),('C1','C2'),'-x,-y,-z')]
    simple = micro().replace('LATT 1','LATT 1\nSYMM -x,y,-z')
    simple = re.sub(r'^(C1 1) \S+ (\S+) \S+',r'\1 0 \2 0',simple,flags=re.M)
    cases.append(('special_simple',simple,('C1','C2'),'x,y,z'))
    results = []
    for name,text,labels,op in cases:
        hkl = data(text,dmin=1.1,seed=143)
        r,eq = state(text,hkl)
        text = base.scenarios.with_osf(text,np.sqrt(eq['k']))
        k0 = float(re.search(r'^FVAR\s+(\S+)',text,re.M)[1])**2
        r,eq = state(text,hkl,k0)
        distance,row = bond(r,labels,op)
        target = round(distance+.1,6)
        extra = ['EQIV $1 '+op] if op!='x,y,z' else []
        extra += ['DFIX %.6f .002 %s %s%s'%(target,*labels,'_$1' if op!='x,y,z' else ''),
                  'MORE 3','DAMP .7 1000000']
        summary,lst = observe(args,'chain_'+name,shelxl.edited(text,ls_cycles=1,drop={'DAMP','MORE'},add=extra),hkl)
        initial = base.initial_values(r,np.sqrt(k0))
        printed = base.printed_shifts(lst)
        raw,_ = restrained(eq,[(row,target-distance,.002)],eq['Q']/eq['n'])
        no_restraint,_ = restrained(eq,[],0)
        result = dict(case=name,summary=summary,
                      chain=value_errors(r,.75*raw,printed,initial),
                      ignored=value_errors(r,.75*no_restraint,printed,initial),
                      finite_difference=finite_difference(r,labels,op))
        results.append(result)
        (args.output/'chain.json').write_text(json.dumps(results,indent=2)+'\n')
    return results


def heldout(args):
    results = []
    for name in ('2023085','1573263','1569852','2333601'):
        if name in ('2023085','1573263'):
            text,hkl = base.scenarios.base(name)
            clean = shelxl.edited(text,drop=DROP)
            r,eq = state(clean,hkl)
            labels = ('AU1','CL1') if name=='2023085' else ('C1','C2')
            xs = r.model.xray_structure
            actual = {s.label.upper():s.label for s in xs.scatterers()}
            labels = tuple(actual[s] for s in labels)
            distance = bond(r,labels)[0]
            text = shelxl.edited(clean,add=['DFIX %.6f .002 %s %s'%(distance+.15,*labels),
                                          'DANG %.6f .07 %s %s'%(distance+.05,*labels)])
        else:
            path = Path('tests/data/cod/extra/1569852.cif') if name=='1569852' else Path('tests/data/2333601.cif')
            deposit = base.scenarios.cifref.read_deposit(path)
            text = shelxl.edited(deposit.res_text,drop=base.scenarios.OUTPUT_ONLY | (DROP-{'DFIX','DANG'}))
            text = shelxl.with_disp(text,{el:(0.,0.) for el in insfile.read(text).sfac})
            hkl = deposit.hkl_text
        original = insfile.read(text)
        resolved = [s for s in selectors.resolve_instructions(original) if s.instruction.keyword in ('DFIX','DANG')]
        r = base.refinement(shelxl.edited(text,drop=DROP),hkl)
        r.evaluate(max_builds=500,tolerance=1e-13)
        xs = r.model.xray_structure
        sites = np.array(xs.sites_frac())
        orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3,3)
        R = 0.
        counts = {'DFIX':0,'DANG':0}
        for resolved_item in resolved:
            target,sigma = resolved_item.instruction.parameters
            for first,second in resolved_item.pairs:
                a = np.array(sgtbx.rt_mx(first.operation)*tuple(sites[first.index]))
                b = np.array(sgtbx.rt_mx(second.operation)*tuple(sites[second.index]))
                distance = np.linalg.norm(orth@(a-b))
                R += ((target-distance)/sigma)**2
                counts[resolved_item.instruction.keyword] += 1
        current = shelxl.edited(text,ls_cycles=0,drop={'DAMP','MORE'},add=['MORE 3'])
        summary,lst = observe(args,'heldout_'+name,current,hkl)
        n,p = r.fo_sq.size(),r.n_parameters
        count = sum(counts.values())
        ratio = float(np.sqrt((n-p)*(1+R/n)/(n+count-p)))
        results.append(dict(case=name,n=n,p=p,R=float(R),counts=counts,summary=summary,
                            ratio=ratio,restrained_prediction=summary['goof']*ratio,
                            implied_goof_interval=[(summary['restrained_goof']-.0005)/ratio,
                                                   (summary['restrained_goof']+.0005)/ratio]))
        (args.output/'heldout.json').write_text(json.dumps(results,indent=2)+'\n')
    return results


def fvar_derivatives(args):
    results = []
    for linked in (False,True):
        text = micro().replace('FVAR .8','FVAR .8 .7')
        if linked:
            text = text.replace('11 0.025000','21 0.025000')
        hkl = data(text)
        r,eq = state(text,hkl)
        text = base.scenarios.with_osf(text,np.sqrt(eq['k']))
        k0 = float(re.search(r'^FVAR\s+(\S+)',text,re.M)[1])**2
        r,eq = state(text,hkl,k0)
        distance,row = bond(r,('C1','C2'))
        if linked:
            link = r.model.free_variable_links[2]
            pm = r.model.xray_structure.parameter_map()
            jt = r.reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
            row -= np.r_[0,1.5*jt[:,pm[link.scatterer].occupancy]/link.a]
        else:
            n = np.zeros((eq['p']+1,eq['p']+1))
            n[:-1,:-1] = eq['normal']
            eq['normal'] = n
            eq['rhs'] = np.r_[eq['rhs'],0]
            eq['p'] += 1
            row = np.r_[row,-1.5]
        step,inverse = restrained(eq,[(row,1.5*.7-distance,.02)],eq['Q']/eq['n'])
        name = 'fv_derivative_'+('linked' if linked else 'only')
        current = shelxl.edited(text,ls_cycles=1,add=['DFIX 21.5 .02 C1 C2','MORE 3','DAMP .7 1000000'])
        summary,lst = observe(args,name,current,hkl)
        printed = base.printed_shifts(lst)
        initial = base.initial_values(r,np.sqrt(k0))
        if linked:
            errors = value_errors(r,.75*step,printed,initial)
            fv = base.displayed_step(r,step)['FVAR 2']
            fv_direction = np.r_[0,jt[:,pm[link.scatterer].occupancy]/link.a]
        else:
            errors = value_errors(r,.75*step[:-1],printed,initial)
            fv = step[-1]
            fv_direction = np.eye(len(step))[-1]
        su = float(np.sqrt(fv_direction@inverse@fv_direction*eq['Q']/(eq['nf']-eq['p'])))
        results.append(dict(case=name,n=eq['n'],p=eq['p'],Q=eq['Q'],summary=summary,
                            fv_predicted=.7+.75*fv,fv_printed=printed['FVAR 2'][0],
                            su_predicted=su,su_printed=printed['FVAR 2'][1],atoms=errors))
        (args.output/'fvar-derivatives.json').write_text(json.dumps(results,indent=2)+'\n')
    # Frozen-coordinate controls reveal decoding independently of the solver.
    for kw,encoded,fv in [('DFIX',-21.5,1.2),('DANG',-21.5,1.2),
                         ('DANG',18.5,.7),('DANG',15.,.7)]:
        text = micro().replace('FVAR .8','FVAR .8 %g'%fv)
        hkl = data(text)
        name = 'fv_decode_%s_%g_%g'%(kw,encoded,fv)
        summary,lst = observe(args,name,shelxl.edited(text,ls_cycles=1,
                     add=['%s %g .02 C1 C2'%(kw,encoded),'MORE 3','DAMP .7 0.000000001']),hkl)
        results.append(dict(case=name,summary=summary,restraint_lines=[s.strip() for s in lst.splitlines()
                          if re.search(r'\s(?:DFIX|DANG|BUMP)\s+C1',s)]))
    (args.output/'fvar-derivatives.json').write_text(json.dumps(results,indent=2)+'\n')
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['weights','statistics','semantics','fvar','history','chain','fvar_derivatives','heldout','dang','scalar'])
    parser.add_argument('--output',type=Path,default=Path('out/dfix'))
    parser.add_argument('--reuse',action='store_true')
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    globals()[args.mode](args)


if __name__=='__main__':
    main()
