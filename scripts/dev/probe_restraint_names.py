"""Bounded, sequential SHELXL experiments for restraint name resolution."""
from __future__ import annotations

import argparse
import json
from itertools import combinations
from pathlib import Path
import re

import probe_restraints_survey as survey
from takanawa.dev import shelxl, cifref
from takanawa.restraints import _lists_of_parts
from takanawa.shelx import build, insfile, restraints
from collections import Counter

ROOT = Path(__file__).resolve().parents[2]


def cases():
    old = survey.cases()
    names = ('res_num res_class res_all res_next_attached res_crossrange reverse eqiv '
             'part0 part_pair part_tag missing missing_range riding_h').split()
    out = {k: old[k] for k in names}
    base = survey.micro()
    residues = base.replace('C1 1', 'RESI 1 LIG\nC1 1').replace('C4 1', 'RESI 2 LIG\nC1 1').replace('C5 1', 'C2 1').replace('C6 1', 'C3 1')
    # Relative residues: H1 distinct names, H2 class/global expansion, H3 alias.
    out['relative_number'] = shelxl.edited(residues, add=['DFIX_1 3 .0001 C1 C2_+'])
    out['relative_class'] = shelxl.edited(residues, add=['DFIX_LIG 3 .0001 C1 C2_+'])
    out['relative_alias'] = shelxl.edited(residues.replace('RESI 1 LIG', 'RESI 1 LIG 3').replace('RESI 2 LIG', 'RESI 2 LIG 0'), add=['DFIX_* 3 .0001 C1 C2_+'])
    # Both endpoints duplicated: H1 Cartesian, H2 equal PART/zero, H3 zip.
    both = base.replace('C1 1', 'PART 1\nC1 1').replace('C3 1', 'PART 2\nC1 1 .21 .27 .31 11 .03\nC2 1 .32 .37 .42 11 .04\nPART 0\nC3 1')
    out['both_parts'] = shelxl.edited(both, add=['DFIX 3 .0001 C1 C2'])
    out['both_tagged'] = shelxl.edited(both, add=['DFIX 3 .0001 C1^a C2^b'])
    out['negative_parts'] = shelxl.edited(both.replace('PART 1', 'PART -1').replace('PART 2', 'PART -2'), add=['DFIX 3 .0001 C1 C2'])
    out['negative_tagged'] = shelxl.edited(both.replace('PART 1', 'PART -1').replace('PART 2', 'PART -2'), add=['DFIX 3 .0001 C1^a C2^a'])
    out['eqiv_part_after'] = shelxl.edited(both, add=['EQIV $1 -X,-Y,-Z', 'DFIX 9 .0001 C1^a C2_$1^b'])
    out['eqiv_part_before'] = shelxl.edited(both, add=['EQIV $1 -X,-Y,-Z', 'DFIX 9 .0001 C1^a C2^b_$1'])
    out['eqiv_tag_a_after'] = shelxl.edited(both, add=['EQIV $1 -X,-Y,-Z', 'DFIX 9 .0001 C1^a C2_$1^a'])
    out['eqiv_tag_b_before'] = shelxl.edited(both, add=['EQIV $1 -X,-Y,-Z', 'DFIX 9 .0001 C1^b C2^b_$1'])
    out['eqiv_tag_b_after'] = shelxl.edited(both, add=['EQIV $1 -X,-Y,-Z', 'DFIX 9 .0001 C1^b C2_$1^b'])
    out['eqiv_negative'] = shelxl.edited(both.replace('PART 1', 'PART -1').replace('PART 2', 'PART -2'), add=['EQIV $1 -X,-Y,-Z', 'DFIX 9 .0001 C1 C2_$1'])
    out['parts_unbalanced'] = shelxl.edited(both.replace('C2 1 .32', 'PART 3\nC2 1 .32'), add=['DFIX 3 .0001 C1 C2'])
    out['parts_mixed_sign'] = shelxl.edited(both.replace('C2 1 .32', 'PART -2\nC2 1 .32'), add=['DFIX 3 .0001 C1 C2'])
    out['eqiv_part0'] = shelxl.edited(old['part0'], add=['EQIV $1 -X,-Y,-Z'],drop={'DFIX'})
    out['eqiv_part0'] = shelxl.edited(out['eqiv_part0'], add=['DFIX 9 .0001 C1 C2_$1'])
    out['eqiv_parts'] = shelxl.edited(both, add=['EQIV $1 -X,-Y,-Z', 'DFIX 9 .0001 C1 C2_$1'])
    for kw in ('DFIX', 'DANG', 'SADI', 'CHIV', 'DELU', 'SIMU', 'RIGU', 'ISOR', 'SAME'):
        prefix = '3 .0001 ' if kw in ('DFIX', 'DANG') else '.0001 '
        if kw == 'CHIV':
            prefix = '0 .0001 '
        text = base
        if kw == 'SAME':
            text = text.replace('C1 1', 'SAME .0001 C6 < C4\nC1 1')
        else:
            text = shelxl.edited(text, add=[kw+' '+prefix+'C6 < C1'])
        out['reverse_'+kw.lower()] = text
    out['range_h'] = shelxl.edited(base.replace('SFAC C','SFAC C H').replace('DISP C 0 0 0','DISP C 0 0 0\nDISP H 0 0 0').replace('UNIT 12','UNIT 12 2').replace('C3 1','H1 2 .27 .2 .15 11 .04\nC3 1'), add=['FLAT .0001 C1 > C5'])
    out['range_eqiv'] = shelxl.edited(base,add=['EQIV $1 -X,-Y,-Z','FLAT .0001 C1_$1 > C5_$1'])
    out['range_parts'] = shelxl.edited(both,add=['FLAT .0001 C1 > C4'])
    atom_lines = [a.record.text for a in insfile.read(base).atoms]
    reordered = (base[:base.index('C1 1')]+'PART 1\n'+'\n'.join(atom_lines[:3])+
                 '\nPART 2\nC1 1 .21 .27 .31 11 .03\n'+atom_lines[2]+
                 '\nC2 1 .32 .37 .42 11 .04\nPART 0\n'+
                 '\n'.join(atom_lines[3:])+'\nHKLF 4\nEND\n')
    out['range_parts_order'] = shelxl.edited(reordered, add=['FLAT .0001 C1 > C4'])
    out['class_missing'] = shelxl.edited(residues.replace('RESI 2 LIG','RESI 2 ALT'),add=['DFIX_LIG 3 .0001 C1 XX'])
    # H1 skip the residue, H2 skip only its missing pair, H3 skip the class.
    incomplete = 'XX 1'.join(residues.rsplit('C3 1', 1))
    for suffix, name in (('LIG', 'class'), ('*', 'all')):
        out[name+'_missing_pairs'] = shelxl.edited(incomplete, add=[
            'DFIX_'+suffix+' 3 .0001 C1 C2 C2 C3'])
    # Three additional inputs distinguish both EQIV bounds and either bound.
    for name, bounds, other in (
        ('both', 'C1_$1 > C5_$1', 'RIGU'),
        ('left', 'C1_$1 > C5', 'SIMU'),
        ('right', 'C1 > C5_$1', 'DELU')):
        out['range_eqiv_'+name] = shelxl.edited(base, add=[
            'EQIV $1 -X,-Y,-Z', other+' .0001 '+bounds,
            'ISOR .0001 '+bounds])
    out['defs_maxsof'] = shelxl.edited(base.replace('C1 1','DEFS .02 .1 .01 .04 .4\nC1 1').replace('11 0.025000 0.035000','.8 0.025000 0.035000'),add=['MORE 3'],ls_cycles=1)
    out['defs_order'] = shelxl.edited(base, add=['DFIX 3 C1 C2','DEFS .03 .2 .005 .06 .9','DFIX 3 C2 C3','DANG 3 C1 C3','SADI C1 C2 C3 C4','FLAT C1 > C5','DELU C1 > C5','SIMU C1 > C5','ISOR C1','RIGU C1 > C5'])
    out['defs_partial'] = shelxl.edited(base, add=['DEFS .03 .2 .005 .06 .9','DEFS .05','DFIX 3 C1 C2','FLAT C1 > C5','DELU C1 > C5','SIMU C1 > C5'])
    # Review probes: at most three competing rules per question, see findings.
    elements = base.replace('SFAC C', 'SFAC C O').replace('UNIT 12', 'UNIT 8 4')
    elements = elements.replace('C3 1', 'O1 2').replace('C4 1', 'O2 2')
    elements = elements.replace('C5 1', 'O3 2').replace('C6 1', 'O4 2')
    for kw in ('DFIX', 'DANG', 'SADI'):
        prefix = '3 .0001 ' if kw != 'SADI' else '.0001 '
        for kind, tokens in (('even', '$C $O'), ('odd', '$C O1'),
                             ('single', '$O')):
            out['element_'+kw.lower()+'_'+kind] = shelxl.edited(
                elements, add=[kw+' '+prefix+tokens])
        out['distance_range_'+kw.lower()] = shelxl.edited(
            base, add=[kw+' '+prefix+'C1 > C4'])
        out['distance_parts_'+kw.lower()] = shelxl.edited(
            reordered, add=[kw+' '+prefix+'C1 > C4'])
    out['eqiv_redefined'] = shelxl.edited(base, add=[
        'EQIV $1 -X,-Y,-Z', 'DFIX 9 .0001 C1 C2_$1',
        'EQIV $1 1-X,-Y,-Z', 'DFIX 8 .0001 C3 C4_$1'])
    # Every residue has a bonded pair; one anisotropic H tests its exclusion.
    adp = base.replace('SFAC C', 'SFAC C H').replace('UNIT 12', 'UNIT 12 2')
    adp = adp.replace('C3 1', 'RESI 1 LIG\nC3 1').replace(
        'C5 1', 'RESI 2 DOD\nC5 1')
    adp = adp.replace('0.428571429 0.333333333 0.312500000',
                      '0.403571429 0.306666667 0.156250000')
    adp = adp.replace('HKLF 4',
        'H1 2 .31 .32 .33 11 .04 .05 .06 .001 .002 .003\nHKLF 4')
    for kw in ('ISOR', 'SIMU', 'DELU', 'RIGU'):
        for kind, command in (('suffix', kw+'_2'), ('zero', kw), ('inside', kw)):
            text = adp
            if kind == 'zero':
                text = shelxl.edited(text, add=['RESI 0'])
            out['implicit_'+kw.lower()+'_'+kind] = (
                text.replace('HKLF 4', command+' .000001 .000001\nHKLF 4')
                if kind == 'inside' else shelxl.edited(
                    text, add=[command+' .000001 .000001']))
            selected = 'C5_2 C6_2' if kind != 'zero' else (
                'C1_0 C2_0 C3_1 C4_1 C5_2 C6_2')
            out['explicit_'+kw.lower()+'_'+kind] = shelxl.edited(
                text, add=[kw+' .000001 .000001 '+selected])
    zero = base.replace('C3 1', 'RESI 3 DOD\nC3 1')
    # A: current residue, residue zero, or current-then-zero fallback (3 hypotheses).
    for location, anchor in (('before', 'RESI 3 DOD'), ('inside', 'C4 1')):
        for kind, selectors in (('local', 'C3 C4'), ('zero', 'C1 C2'),
                                ('mixed', 'C3 C1')):
            out['scope_'+location+'_'+kind] = zero.replace(
                anchor, 'DFIX 2.1 .0001 '+selectors+'\n'+anchor)
    for kw, args in (('DANG', '2.1 .0001 C1 C2'),
                     ('SADI', '.0001 C1 C2 C1 C2_3')):
        source = zero.replace('C4 1', 'C2 1') if kw == 'SADI' else zero
        out['scope_inside_'+kw.lower()] = source.replace(
            'HKLF 4', kw+' '+args+'\nHKLF 4')
    for kw in ('ISOR', 'SIMU', 'DELU', 'RIGU'):
        for kind, selectors in (('zero', 'C1 C2'), ('local', 'C3 C4')):
            out['scope_adp_'+kw.lower()+'_'+kind] = zero.replace(
                'HKLF 4', kw+' .000001 .000001 '+selectors+'\nHKLF 4')
    # Wildcards: H1 include zero, H2 numbered residues only, H3 named/implicit differ.
    for kind, command in (('zero', 'DFIX_* 2.1 .0001 C1 C2'),
                          ('local', 'DFIX_* 2.1 .0001 C3 C4'),
                          ('implicit', 'ISOR_* .000001 .000001')):
        out['scope_star_'+kind] = zero.replace('HKLF 4', command+'\nHKLF 4')
    out['scope_star_empty'] = shelxl.edited(base, add=['ISOR_* .000001 .000001'])
    for suffix in ('3', 'DOD'):
        out['scope_eqiv_'+suffix.lower()] = shelxl.edited(zero, add=[
            'EQIV $1 -X,-Y,-Z', 'DFIX_'+suffix+' 9 .0001 C3 C4_$1'])
    # B: explicit residue zero, rejected suffix, or another interpretation.
    for kind, command in (
            ('both', 'DFIX 2.1 .0001 C1_0 C2_0'),
            ('one', 'DFIX 2.1 .0001 C1_0 C2'),
            ('cross_plain', 'DFIX 2.1 .0001 C3_3 C1'),
            ('cross_zero', 'DFIX 2.1 .0001 C3_3 C1_0'),
            ('local_control', 'DFIX_3 2.1 .0001 C3 C4')):
        out['zero_control_'+kind] = zero.replace('RESI 3 DOD', command+'\nRESI 3 DOD')
    for kind, command in (
            ('suffix_both', 'DFIX_3 2.1 .0001 C3_0 C4_0'),
            ('suffix_one', 'DFIX_3 2.1 .0001 C3 C4_0'),
            ('suffix_missing', 'DFIX_3 2.1 .0001 C3 XX'),
            ('class_local', 'DFIX_DOD 2.1 .0001 C3 C4_0')):
        out['zero_control_'+kind] = zero.replace('RESI 3 DOD', command+'\nRESI 3 DOD')
    for kind, command in (
            ('suffix_zero_pair', 'DFIX_3 2.1 .0001 C1_0 C2_0'),
            ('suffix_mixed_pairs', 'DFIX_3 2.1 .0001 C3 C4 C1_0 C2_0'),
            ('class_zero_pair', 'DFIX_DOD 2.1 .0001 C1_0 C2_0'),
            ('class_mixed_pairs', 'DFIX_DOD 2.1 .0001 C3 C4 C1_0 C2_0')):
        out['zero_control_'+kind] = zero.replace('RESI 3 DOD', command+'\nRESI 3 DOD')
    # Trailing residue-zero blocks of other sizes: one non-zero pair plus one or three zeros, or only one zero.
    for kind, command in (
            ('trailing_one', 'DFIX_3 2.1 .0001 C3 C4 C1_0'),
            ('only_one', 'DFIX_3 2.1 .0001 C1_0'),
            ('trailing_three', 'DFIX_3 2.1 .0001 C3 C4 C1_0 C2_0 C1_0')):
        out['zero_control_'+kind] = zero.replace('RESI 3 DOD', command+'\nRESI 3 DOD')
    for suffix in ('_3', '_DOD'):
        out['zero_cross'+('_class' if suffix == '_DOD' else '')] = zero.replace(
            'HKLF 4', 'DFIX'+suffix+' 2.1 .0001 C3 C1_0\nHKLF 4')
    for location, anchor in (('before', 'C3 1'), ('middle', 'C4 1'),
                             ('after', 'HKLF 4')):
        out['current_distance_'+location] = zero.replace(
            anchor, 'DFIX 2.1 .0001 C3 C1_0\n'+anchor)
    # Numeric placement: H1 position independent, H2 rejected, H3 other values.
    for kw, numbers, atoms in (
            ('DFIX', '1.6 .0001', 'C1 C2'),
            ('DANG', '1.6 .0001', 'C1 C2'),
            ('SADI', '.0001', 'C1 C2 C3 C4'),
            ('FLAT', '.0001', 'C1 C2 C3 C4'),
            ('CHIV', '8 .0001', 'C3'),
            ('SIMU', '.0001 .0002 3', 'C1 C2'),
            ('DELU', '.0001 .0002', 'C1 C2'),
            ('RIGU', '.0001 .0002', 'C1 C2'),
            ('ISOR', '.0001 .0002', 'C1 C2'),
            ('SAME', '.0001 .0002', 'C4 C5 C6'),
            ('BUMP', '.0001', 'C1 C2'),
            ('XNPD', '.001', 'C1 C2'),
            ('SUMP', '1 .0001 1 2', 'C1')):
        words = atoms.split()
        for placement, args in (
                ('first', numbers+' '+atoms),
                ('middle', words[0]+' '+numbers+' '+' '.join(words[1:])),
                ('last', atoms+' '+numbers)):
            command = kw+' '+args
            source = base
            if kw == 'SUMP':
                source = re.sub(r'^FVAR[^\n]*', 'FVAR .8 .6', source, flags=re.M)
            out['numeric_'+kw.lower()+'_'+placement] = (
                source.replace('C1 1', command+'\nC1 1', 1) if kw == 'SAME'
                else shelxl.edited(source, add=[command]))
    for kw in ('DFIX', 'DANG'):
        for placement, args in (
                ('first', '1.6 .0001 C1 C2'),
                ('middle', 'C1 1.6 .0001 C2'),
                ('last', 'C1 C2 1.6 .0001')):
            out['numeric_'+kw.lower()+'_class_'+placement] = shelxl.edited(
                residues, add=[kw+'_LIG '+args])
    # _0: H1 remove each entry, H2 truncate at first entry, H3 reject.
    for kind, atoms in (
            ('leading', 'C1_0 C3 C4'),
            ('interleaved', 'C3 C1_0 C4 C2_0'),
            ('middle_pair', 'C1_0 C2_0 C3 C4'),
            ('missing_after', 'C1_0 XX')):
        out['zero_position_'+kind] = shelxl.edited(
            zero, add=['DFIX_3 2.1 .0001 '+atoms])
    # Keep geometry fixed and make every nonzero mismatch visible.
    return {k:shelxl.edited(v, drop={'MORE','DAMP'}, add=['MORE 3','DAMP .7 0.000000001'],ls_cycles=1 if k=='defs_maxsof' else 0) for k,v in out.items()}


def observe(directory):
    listing = (directory/'t.lst').read_text(encoding='latin-1')
    stdout = (directory/'stdout.txt').read_text()
    if not all(re.search(r'finished at[^\n]+Total elapsed time:', t) for t in (listing,stdout)):
        raise RuntimeError('Incomplete SHELXL run: '+str(directory))
    result = shelxl.read_listing(listing)
    table = re.search(r'Disagreeable restraints[^\n]*\n(.*?)Summary of restraints applied',listing,re.S)
    summary = re.search(r'Summary of restraints applied.*?\n\s*Number([^\n]*)',listing,re.S)
    sigmas = []
    for line in (table[1] if table else '').splitlines():
        match = re.search(r'([0-9]+\.[0-9]+)\s+(DFIX|DANG|SAME/SADI|FLAT|CHIV|DELU|SIMU|ISOR|RIGU)\s+(.+)', line)
        if match:
            sigmas.append((match[2], tuple(match[3].split()), float(match[1])))
    final_sof = {}
    res = (directory/'t.res').read_text(encoding='latin-1')
    if res.strip():
        final = insfile.read(res)
        final_sof = {a.name+'_'+str(a.residue_number):a.sof.value(final.fvar)
                     for a in final.atoms}
    return dict(errors=result.errors, count=result.n_restraints,
                sigmas=sigmas, final_sof=final_sof,
                table=table[1].strip() if table else None,
                counts=[int(v) for v in summary[1].split()] if summary else None)


def run_case(output, name, ins, hkl, reuse=False):
    directory = output/name
    directory.mkdir(parents=True,exist_ok=True)
    marker = directory/'complete.json'
    valid = False
    if reuse and marker.exists():
        try:
            state = json.loads(marker.read_text())
            valid = (state['returncode'] == 0 and state['sha256'] == survey.file_hashes(directory)
                     and (directory/'t.ins').read_bytes()==ins.encode('latin-1')
                     and (directory/'t.hkl').read_bytes()==hkl.encode('latin-1'))
            if valid:
                observe(directory)
        except (OSError, ValueError, KeyError, RuntimeError):
            valid = False
    if not valid:
        marker.unlink(missing_ok=True)
        (directory/'t.ins').write_text(ins,encoding='latin-1')
        (directory/'t.hkl').write_text(hkl,encoding='latin-1')
        for f in ('t.lst','t.res','t.fcf','stdout.txt'):
            (directory/f).unlink(missing_ok=True)
        result = shelxl.run(directory.resolve(),'t',flags=('-t1',),mem='2g',timeout=240)
        (directory/'stdout.txt').write_text(result.stdout+result.stderr)
        if result.returncode:
            raise RuntimeError('SHELXL launcher failed: '+str(result.returncode))
        observed = observe(directory)
        # Both successful refinements and completed input rejections are observations.
        if not observed['errors'] and (observed['count'] is None or not (directory/'t.res').read_text().strip()):
            raise RuntimeError('Missing refinement output: '+str(directory))
        marker.write_text(json.dumps(dict(returncode=0,sha256=survey.file_hashes(directory))))
    observed = observe(directory)
    (directory/'result.json').write_text(json.dumps(observed,indent=2)+'\n')
    print(name,json.dumps(observed),flush=True)
    return observed


def table_rows(observed):
    rows = []
    for line in (observed['table'] or '').splitlines():
        match = re.search(r"\b(DFIX|DANG|SAME/SADI|FLAT|CHIV|ISOR|DELU|SIMU|RIGU)\s+(.+)", line)
        if match:
            words = match[2].split()
            if match[1] in ('ISOR', 'SIMU', 'RIGU'):
                words = words[1:]  # tensor component
            rows.append((match[1], tuple(words)))
    return rows


def reference_key(ins, token, operations):
    # SHELXL output labels include both residue and EQIV. Such labels are not
    # valid user input; keep this exception exclusive to listing interpretation.
    selector = restraints.parse_selector(token, listing_label=True)
    atoms = [a for a in ins.atoms if a.name.upper()==selector.name
             and a.residue_number==(selector.residue or 0)
             and (selector.part is None or abs(a.part)==selector.part)]
    if len(atoms)!=1:
        raise AssertionError(('Non-unique listing label', token, len(atoms)))
    return (atoms[0].index, dict(operations)[selector.symmetry]
            if selector.symmetry is not None else restraints.IDENTITY)


def ref_key(ref):
    return ref.index,ref.operation


def verify_synthetic(name, ins, observed):
    parsed = insfile.read(ins)
    try:
        resolved = restraints.resolve_instructions(parsed)
        for item in resolved:
            if item.instruction.keyword in restraints.PAIR_COMMANDS:
                item.pairs
        if name.startswith('numeric_'):
            verify_numeric_probe(name, parsed, resolved, observed)
    except insfile.ShelxError as error:
        # These diagnostics deliberately bound unverified language forms. Do
        # not label a successful SHELXL input as an equivalent rejection.
        guarded = (name.startswith('zero_position_') and str(error) ==
                   'Non-trailing _0 in numeric DFIX is not supported')
        if guarded:
            return dict(case=name, matched=False, guarded=True,
                        shelxl_count=observed['count'], rejection=str(error))
        missing = re.fullmatch(r'No match for (\S+) in (\w+)', str(error))
        matching_missing = missing and any(re.search(
            r'No match for (.*?) in '+re.escape(missing[2])+r'(?:_\w+)?\b', message)
            and missing[1] in re.search(r'No match for (.*?) in ', message)[1].split()
            for message in observed['errors'])
        class_eqiv_rejection = (name == 'scope_eqiv_dod'
            and str(error) == 'EQIV references with a DFIX class suffix are not supported'
            and any('BAD DFIX_DOD C4_$1' in message for message in observed['errors']))
        if not (matching_missing or class_eqiv_rejection) and not any(
                str(error) in message for message in observed['errors']):
            raise AssertionError((name,str(error),observed['errors']))
        if observed['count'] is not None:
            raise AssertionError((name,'Expected rejection'))
        return dict(case=name, instructions=sum(r.keyword in restraints.COMMANDS
                    for r in parsed.records if id(r) in parsed.residue_at),
                    pairs=None, matched=True, rejection=str(error))
    # read_listing also reports these nonfatal suggestions as errors. Synthetic
    # disorder inputs retain their original, deliberately rough UNIT and data.
    nonfatal = ('Cell contents from UNIT instruction and atom list do not agree',
                'Extinction (EXTI) or solvent water (SWAT) correction may be required')
    unexpected = [message for message in observed['errors']
                  if message.strip(' *') not in nonfatal and not re.fullmatch(
                      r'Warning:\s+\d+\s+atoms may be split and\s+\d+\s+atoms NPD',
                      message.strip(' *'))]
    if unexpected or observed['count'] is None:
        raise AssertionError((name, 'Unexpected SHELXL rejection', observed['errors']))
    expected = Counter((item.instruction.keyword,tuple(map(ref_key,pair)))
        for item in resolved if item.instruction.keyword in ('DFIX','DANG')
        for pair in item.pairs)
    operations = dict(op for item in resolved for op in item.instruction.operations)
    actual = Counter((kw,tuple(reference_key(parsed,t,operations.items()) for t in names))
        for kw,names in table_rows(observed) if kw in ('DFIX','DANG'))
    if actual != expected:
        raise AssertionError((name,'Pair mismatch',expected,actual))
    def distance_key(pair):
        return tuple(sorted(map(ref_key, pair)))
    expected_sadi = Counter(tuple(sorted((distance_key(a), distance_key(b))))
        for item in resolved if item.instruction.keyword=='SADI'
        for a,b in combinations(item.pairs, 2))
    actual_sadi = Counter()
    for kw, names in table_rows(observed):
        if kw == 'SAME/SADI':
            refs = tuple(reference_key(parsed,t,operations.items()) for t in names)
            actual_sadi[tuple(sorted((tuple(sorted(refs[:2])), tuple(sorted(refs[2:])))))] += 1
    if not any(item.instruction.keyword=='SAME' for item in resolved):
        if actual_sadi != expected_sadi:
            raise AssertionError((name, 'SADI distance groups', expected_sadi, actual_sadi))
    elif name == 'reverse_same':
        item, = resolved
        if tuple(ref.index for ref in item.atoms) != (5,4,3):
            raise AssertionError((name, 'SAME source order', item.atoms))
        expected_same = Counter(tuple(sorted((tuple((i, restraints.IDENTITY) for i in a),
                                             tuple((i, restraints.IDENTITY) for i in b))))
            for a,b in (((4,5),(0,1)), ((3,4),(1,2)), ((3,5),(0,2))))
        if actual_sadi != expected_same or observed['count'] != 3:
            raise AssertionError((name, 'SAME correspondence', actual_sadi))
    model = build.build(ins)
    mismatches = [u for u in model.unsupported if 'iotbx restraint resolution mismatch' in u]
    if mismatches:
        raise AssertionError((name, 'Adapter proxy mismatch', mismatches))
    if name.startswith(('implicit_', 'explicit_', 'scope_adp_')) or (
            name.startswith('numeric_') and resolved[0].instruction.keyword in restraints.ADP_COMMANDS):
        verify_adp_probe(name, parsed, resolved, observed)
    if name.startswith('defs_'):
        verify_defaults(name, parsed, observed)
    instructions = restraints.read_instructions(parsed)
    if any(item.keyword=='FLAT' for item in instructions):
        groups = [group for item in resolved if item.instruction.keyword=='FLAT'
                  for group in _lists_of_parts(parsed, item.ordered_atoms or item.atoms)]
        count = sum(max(0,len(group)-3) for group in groups)
        if (observed['counts'] or [0]*12)[6] != count:
            raise AssertionError((name,'FLAT count',count,(observed['counts'] or [0]*12)[6]))
        if groups and all(len(group)==4 for group in groups):
            expected_planes = Counter(tuple(map(ref_key, group)) for group in groups)
            actual_planes = Counter(tuple(reference_key(parsed,t,operations.items()) for t in names)
                                    for kw,names in table_rows(observed) if kw=='FLAT')
            if expected_planes != actual_planes:
                raise AssertionError((name, 'FLAT groups', expected_planes, actual_planes))
    if any(item.keyword=='ISOR' for item in instructions):
        expected_isor = Counter(ref_key(ref) for item in resolved
            if item.instruction.keyword=='ISOR' for ref in item.atoms
            if not parsed.atoms[ref.index].is_isotropic)
        actual_isor = Counter(reference_key(parsed,names[0],operations.items())
            for kw,names in table_rows(observed) if kw=='ISOR')
        if actual_isor != Counter({key: 6*n for key,n in expected_isor.items()}):
            raise AssertionError((name, 'ISOR selection', expected_isor, actual_isor))
    if name.startswith('range_eqiv_') and observed['count'] != (
            6 if name.endswith('right') else 0):
        raise AssertionError((name, 'EQIV range count', observed['count']))
    return dict(case=name,instructions=len(restraints.read_instructions(parsed)),
                pairs=sum(expected.values()),matched=True)




def verify_numeric_probe(name, parsed, resolved, observed):
    """Fixed targets/sigmas and labels, independent of product parameter parsing."""
    instruction, = restraints.read_instructions(parsed)
    kw = instruction.keyword
    expected_numbers = {
        'DFIX':(1.6,.0001), 'DANG':(1.6,.0001), 'SADI':(.0001,),
        'FLAT':(.0001,), 'CHIV':(8.,.0001), 'SIMU':(.0001,.0002,3.),
        'DELU':(.0001,.0002), 'RIGU':(.0001,.0002), 'ISOR':(.0001,.0002),
        'SAME':(.0001,.0002)}[kw]
    if instruction.numbers != expected_numbers:
        raise AssertionError((name, 'Numeric arguments', instruction.numbers))
    for keyword, labels, sigma in observed['sigmas']:
        expected_sigma = (.0002 if kw == 'SIMU' else .001 if kw == 'DELU' else
            {'zz':.0017, 'xz':.003, 'yz':.0053}[labels[0]] if kw == 'RIGU' else
            .0002 if kw == 'ISOR' and labels[-1]=='C1' else
            .0002 if kw == 'SAME' and labels[:2]==('C4','C6') else .0001)
        if sigma != expected_sigma:
            raise AssertionError((name, 'Numeric sigma', labels, sigma, expected_sigma))
    if not observed['sigmas']:
        raise AssertionError((name, 'Missing numerical observation'))
    if kw in ('DFIX', 'DANG', 'CHIV'):
        targets = [float(m[1]) for m in re.finditer(
            r'^\s*[-\d.]+\s+([-\d.]+)\s+[-\d.]+\s+[-\d.]+\s+'+kw+r'\b',
            observed['table'] or '', re.M)]
        if targets != [expected_numbers[0]] * (2 if '_class_' in name else 1):
            raise AssertionError((name, 'Numeric targets', targets))
    if kw == 'CHIV':
        item, = resolved
        if tuple(ref.index for ref in item.atoms) != (2,):
            raise AssertionError((name, 'CHIV selection', item.atoms))
        if table_rows(observed) != [('CHIV', ('C3','C2','C4','C5'))]:
            raise AssertionError((name, 'CHIV central atom/neighbours', table_rows(observed)))
    if kw == 'SAME':
        item, = resolved
        if tuple(ref.index for ref in item.atoms) != (3,4,5):
            raise AssertionError((name, 'SAME selection', item.atoms))
        expected = Counter([('SAME/SADI', labels) for labels in (
            ('C4','C5','C1','C2'), ('C5','C6','C2','C3'), ('C4','C6','C1','C3'))])
        if Counter(table_rows(observed)) != expected or observed['count'] != 3:
            raise AssertionError((name, 'SAME correspondence', table_rows(observed)))


def verify_adp_probe(name, parsed, resolved, observed):
    """Independent, fixed micro geometry; no product connectivity as oracle."""
    item, = resolved
    keyword = item.instruction.keyword
    selected = {ref.index for ref in item.atoms}
    if keyword == 'ISOR':
        return  # six tensor components are checked by verify_synthetic
    direct = ((0,1), (1,2), (2,3), (2,4), (3,5), (4,5))
    extended = direct + ((0,2), (1,3), (1,4), (1,5), (2,5), (3,4))
    pairs = direct if keyword == 'SIMU' else extended
    pairs = tuple(pair for pair in pairs if set(pair) <= selected)
    components = {'DELU':1, 'SIMU':6, 'RIGU':3}[keyword]
    expected = Counter({tuple((i, restraints.IDENTITY) for i in pair):components
                        for pair in pairs})
    actual = Counter(tuple(reference_key(parsed,t,()) for t in names)
                     for kw,names in table_rows(observed) if kw == keyword)
    if actual != expected or observed['count'] != len(pairs)*components:
        raise AssertionError((name, 'ADP pair membership/count', expected, actual))


def verify_defaults(name, parsed, observed):
    """Read actual sigma/sof effects, rather than only defaults in the input."""
    instructions = restraints.read_instructions(parsed)
    if name == 'defs_maxsof':
        # This probe writes DEFS before its freely refined C1, with no restraint.
        record, = parsed.by_keyword('DEFS')
        defaults = restraints.Defaults().updated(record)
        if observed['final_sof']['C1_0'] != defaults.maxsof:
            raise AssertionError((name, 'DEFS maxsof', observed['final_sof']))
        return
    for keyword, names, sigma in observed['sigmas']:
        if keyword in ('ISOR', 'RIGU'):
            continue  # independent defaults; RIGU additionally scales with geometry
        source_keyword = 'SADI' if keyword == 'SAME/SADI' else keyword
        candidates = [i for i in instructions if i.keyword == source_keyword]
        if source_keyword in ('DFIX', 'DANG'):
            candidates = [i for i in candidates if tuple(i.tokens) == tuple(names)]
        if len(candidates) != 1:
            raise AssertionError((name, 'Non-unique sigma source', keyword, names))
        instruction = candidates[0]
        parameters = instruction.parameters
        expected = parameters[1] if source_keyword in ('DFIX','DANG') else parameters[0]
        if keyword == 'SIMU' and 'C1' in names:
            expected = parameters[1]  # the fixed micro input has only C1 terminal
        if abs(sigma - expected) > .00005:
            raise AssertionError((name, 'DEFS sigma', keyword, names, sigma, expected))
    required = {i.keyword for i in instructions} & {'DFIX','DANG','SADI','FLAT','DELU','SIMU'}
    seen = {'SADI' if kw == 'SAME/SADI' else kw for kw, _, _ in observed['sigmas']}
    if not required <= seen:
        raise AssertionError((name, 'Missing sigma rows', required-seen))


def tightened(ins):
    parsed = insfile.read(ins)
    by_record = {id(i.record):i for i in restraints.read_instructions(parsed)}
    lines = []
    for r in parsed.records:
        i = by_record.get(id(r))
        if i is None:
            lines.append(r.text)
            continue
        if i.keyword=='SAME':
            continue
        n = i.parameters
        if i.keyword in ('DFIX','DANG','CHIV'):
            numbers = [str(n[0]),'.000001']
        elif i.keyword in ('SIMU','ISOR','DELU','RIGU'):
            numbers = ['.000001','.000002'] + ([str(n[2])] if i.keyword=='SIMU' else [])
        else:
            numbers = ['.000001']
        suffix = '_'+i.suffix if i.suffix else ''
        words = numbers+list(i.tokens)
        # SHELXL input has an 80-column limit, including generated audit inputs.
        lines.append(wrapped(i.keyword+suffix,words))
    return shelxl.edited('\n'.join(lines)+'\n',drop={'ACTA','MORE','DAMP'},
                         add=['MORE 3','DAMP .7 0.000000001'],ls_cycles=0)


def wrapped(keyword,words):
    lines, line = [], keyword
    for word in words:
        if len(line)+len(word)+1 > 72:
            lines.append(line+' =')
            line = ' '+word
        else:
            line += ' '+word
    return '\n'.join(lines+[line])


def verify_deposited(output, reuse):
    """Holdouts: check actual pairs/counts and independently expose ADP selections.

    ADP pair generation needs the next step's connectivity graph. For each ADP
    instruction, an additional input changes only its keyword/sigmas to ISOR,
    keeping its residue suffix and original selectors/ranges unchanged. Its
    six-component listing exposes the independently resolved atom membership.
    """
    rows = []
    for number in ('1569231','1569852','2506278','2333601'):
        path = ROOT/('tests/data/cod/extra/'+number+'.cif' if number.startswith('15')
                     else 'tests/data/'+number+'.cif')
        deposit = cifref.read_deposit(path)
        ins = tightened(deposit.res_text)
        observed = run_case(output,'deposited_'+number,ins,deposit.hkl_text,reuse)
        row = verify_synthetic(number,ins,observed)
        parsed = insfile.read(ins)
        selected_total = 0
        list_count = 0
        original = insfile.read(deposit.res_text)
        original_instructions = restraints.read_instructions(original)
        by_id = {id(i.record):i for i in original_instructions}
        for instruction in original_instructions:
            if instruction.keyword not in ('SIMU','DELU','RIGU','ISOR'):
                continue
            lines = []
            for r in original.records:
                if id(r) not in by_id:
                    lines.append(r.text)
                elif r is instruction.record:
                    lines.append(wrapped('ISOR'+('_'+r.suffix if r.suffix else ''),
                                         ['.000001','.000001']+list(instruction.tokens)))
            projected = shelxl.edited('\n'.join(lines)+'\n',drop={'ACTA','MORE'},
                                     add=['MORE 3'],ls_cycles=0)
            case = 'selection_'+number+'_'+str(instruction.position)
            result = run_case(output,case,projected,deposit.hkl_text,reuse)
            projected_ins = insfile.read(projected)
            selected = restraints.resolve_instructions(projected_ins)
            expected = {ref.index for item in selected for ref in item.atoms
                        if not projected_ins.atoms[ref.index].is_isotropic}
            actual_rows = [reference_key(projected_ins,names[0],())
                           for kw,names in table_rows(result) if kw=='ISOR']
            actual = {key[0] for key in actual_rows}
            if actual != expected or result['counts'][10] != 6*len(expected):
                raise AssertionError((case,expected-actual,actual-expected,result['counts']))
            selected_total += len(expected)
            list_count += 1
        row.update(adp_instructions=list_count,selected_atoms=selected_total,
                   original_counts=observed['counts'])
        rows.append(row)
    (output/'verification-deposited.json').write_text(json.dumps(rows,indent=2)+'\n')
    print('VERIFIED',json.dumps(rows),flush=True)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('names',nargs='*')
    p.add_argument('--output',type=Path,default=ROOT/'out/restraint-names')
    p.add_argument('--reuse',action='store_true')
    p.add_argument('--verify',action='store_true')
    p.add_argument('--deposited',action='store_true')
    args = p.parse_args()
    if args.deposited:
        verify_deposited(args.output,args.reuse)
        return
    available = cases()
    rows = []
    hkl = survey.probe.hkl_text(survey.micro(),d_min=1.0,seed=14)
    for name in args.names or available:
        data = survey.probe.hkl_text(survey.probe.ins_text(1)) if name=='riding_h' else hkl
        result = run_case(args.output,name,available[name],data,args.reuse)
        if args.verify:
            rows.append(verify_synthetic(name,available[name],result))
    if args.verify:
        (args.output/'verification-synthetic.json').write_text(json.dumps(rows,indent=2)+'\n')
        print('VERIFIED',json.dumps(rows),flush=True)


if __name__=='__main__':
    main()
