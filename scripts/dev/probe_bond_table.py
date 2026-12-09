"""Bounded, sequential SHELXL connectivity observations (step 13-2)."""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import sys

from cctbx import sgtbx
from takanawa.dev import cifref, shelxl
from takanawa.shelx import build, connectivity, insfile, lexer, restraints

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_restraints_survey as survey

EXPECTED_REJECTIONS = {
    'conn_empty': ['** WRONG NUMBER OF NUMERICAL PARAMETERS **'],
    **{name: ['** WRONG NUMBER OF ATOM NAMES **'] for name in
       ('conn_default', 'conn_global_zero', 'conn_global_one')},
    **{'missing_'+kw.lower(): [f'** No match for XX in {kw} **',
                               f'** No match for 1 atoms in  {kw} **'] for kw in ('BIND','FREE')},
    **{'residue_'+kw.lower()+'_current': [f'** No match for {names} in {kw} **',
                                         f'** No match for 2 atoms in  {kw} **']
       for kw, names in (('BIND','C1 C3'), ('FREE','C1 C2'))},
    **{name: ['** TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS **']
       for name in ('riding_free','riding_conn')},
}


def verify(row):
    """Expected rejection is distinct from an observed successful comparison."""
    name = row['case']
    if name in EXPECTED_REJECTIONS:
        return row['outcome'] == 'input_error' and row['errors'] == EXPECTED_REJECTIONS[name]
    if name == 'residue_range':
        return row['outcome'] == 'refinement' and row.get('native_error') == 'Explicit _0 with this restraint suffix is not supported'
    g = row.get('graph', {})
    return (row['outcome'] == 'refinement' and not g.get('missing', [None])
            and not g.get('extra', [None]) and g.get('adp_match', False)
            and g.get('paths_match', False)
            and g['terminal_shelxl'] == g['terminal_native'])


def hfix_parity(output):
    from takanawa.shelx import hydrogens
    rows = []
    for path in sorted((survey.ROOT/'tests/data/cod').glob('*.cif')):
        dep = cifref.read_deposit(path)
        model = build.build(dep.res_text, disp_defaults=dep.reference.dispersion)
        old, new = hydrogens.HeavyAtoms(model), model.bond_table()
        parents, differences = [], []
        for group in model.afix_groups:
            if group.pivot is None or not (group.kind == 'riding_h' or group.placed):
                continue
            i = group.pivot
            before = {(j, op.as_xyz()) for _, _, j, op in old.neighbours(i)}
            after = {(ref.index, ref.operation) for ref in new.neighbours(i)}
            parents.append(i)
            if before != after:
                differences.append(dict(parent=i, missing=sorted(before-after), extra=sorted(after-before)))
        row = dict(structure=path.stem, parents=parents, differences=differences)
        rows.append(row)
        print(json.dumps(dict(structure=path.stem, parents=len(parents), differences=len(differences))), flush=True)
    output.mkdir(parents=True, exist_ok=True)
    (output/'hfix-parity.json').write_text(json.dumps(rows, indent=2)+'\n')
    if any(row['differences'] for row in rows):
        raise AssertionError('HFIX parent connectivity differs')


def listing_graph(ins, listing):
    """Read the printed directed table independently of the product resolver."""
    operations = {0: 'x,y,z'}
    block = listing.split('Operators for generating equivalent atoms:', 1)
    if len(block) == 2:
        for line in block[1].splitlines():
            m = re.fullmatch(r'\s*\$(\d+)\s+([^,]+,[^,]+,[^,]+)\s*', line)
            if m:
                operations[int(m[1])] = sgtbx.rt_mx(''.join(m[2].split())).as_xyz()
            elif line.strip() and not line.lstrip().startswith('$'):
                break
    def label(token):
        op = re.search(r'_\$(\d+)', token)
        token = re.sub(r'_\$\d+', '', token).upper()
        part = re.search(r'\^([A-Z])', token)
        token = re.sub(r'\^[A-Z]', '', token)
        residue = re.search(r'_(\d+)$', token)
        name = re.sub(r'_\d+$', '', token)
        matches = [a.index for a in ins.atoms if a.name.upper() == name
                   and a.residue_number == (int(residue[1]) if residue else 0)
                   and abs(a.part) == (ord(part[1])-ord('A')+1 if part else 0)]
        if len(matches) != 1:
            raise ValueError(f'Cannot independently map {token}: {matches}')
        return matches[0], operations[int(op[1]) if op else 0]
    graph, printed = [[] for _ in ins.atoms], set()
    section = listing.split('Covalent radii and connectivity table for', 1)[1]
    previous = None
    for line in section.splitlines()[1:]:
        m = re.fullmatch(r'\s*(\S+) - (.*)', line)
        if m:
            i, _ = label(m[1])
            printed.add(i)
            previous = i
            if m[2].strip() != 'no bonds found':
                graph[i].extend(label(t) for t in m[2].split())
        elif previous is not None and line.startswith('     ') and line.strip():
            graph[previous].extend(label(t) for t in line.split())
        elif previous is not None and not line.strip():
            break
    return graph, printed


def listing_paths(ins, sites, adjacency):
    """Independently walk the printed graph, without product graph helpers.

    Physical coordinates identify revisits on special positions. Operations
    retain their full cell translation; this is not a minimum-image search.
    """
    links = set()
    for record in ins.records:
        if record.keyword == 'HKLF':
            break
        if record.keyword == 'BIND' and len(record.words) == 2 and all(
                insfile.is_number(word) for word in record.words):
            links.add(frozenset(int(float(word)) for word in record.words))

    def physical(index, operation):
        return index, tuple(round(x, 8) for x in operation * sites[index])

    levels = [set(), set(), set()]
    for start, atom in enumerate(ins.atoms):
        identity = sgtbx.rt_mx()
        frontier = [(start, identity, {physical(start, identity)})]
        for depth in range(3):
            following = []
            for middle, operation, visited in frontier:
                for end, edge in adjacency[middle]:
                    composed = operation.multiply(sgtbx.rt_mx(edge))
                    node = physical(end, composed)
                    if node in visited:
                        continue
                    following.append((end, composed, visited | {node}))
                    a, b = atom.part, ins.atoms[end].part
                    if a and b and ((not composed.is_unit_mx() and (a < 0 or b < 0))
                            or (a != b and frozenset((abs(a), abs(b))) not in links)):
                        continue
                    levels[depth].add(min((start, end, composed.as_xyz()),
                                         (end, start, composed.inverse().as_xyz())))
            frontier = following
    return (levels[0], levels[1] - levels[0], levels[2] - levels[0] - levels[1])


def compare_graph(text, listing):
    # Geometry checks in the product may refuse the very AFIX case under study.
    # Remove AFIX and native ADP commands only for constructing xs, retaining atom indices.
    parsed = insfile.read(text)
    plain = '\n'.join(r.text for r in parsed.records if r.keyword not in ('AFIX', 'SIMU', 'ISOR'))+'\n'
    model = build.build(plain)
    assert len(parsed.atoms) == len(model.ins.atoms)
    graph = connectivity.build(parsed, model.xray_structure)
    observed, printed = listing_graph(parsed, listing)
    observed_paths = listing_paths(parsed, model.xray_structure.sites_frac(), observed)
    native_paths = [{connectivity.pair_key(*pair) for pair in graph.pairs(order)}
                    for order in (1, 2, 3)]
    expected = [[(ref.index, ref.operation) for ref in graph.neighbours(i)]
                for i in range(len(model.ins.atoms))]
    missing, extra = [], []
    for i, (actual, proposed) in enumerate(zip(observed, expected)):
        missing.extend((i, j, op) for j, op in set(actual)-set(proposed))
        extra.extend((i, j, op) for j, op in set(proposed)-set(actual))
    result = dict(missing=missing, extra=extra,
                  directed_shelxl=sum(map(len, observed)),
                  directed_native=sum(map(len, expected)),
                  pairs=[len(graph.pairs(n)) for n in (1, 2, 3)],
                  pairs_shelxl=[len(pairs) for pairs in observed_paths],
                  paths_match=native_paths == list(observed_paths),
                  paths_missing=[sorted(a-b) for a, b in zip(observed_paths, native_paths)],
                  paths_extra=[sorted(b-a) for a, b in zip(observed_paths, native_paths)],
                  terminal_shelxl=[i for i, row in enumerate(observed)
                                   if sum(j in printed for j, _ in row) == 1
                                   and not insfile._is_hydrogen(parsed.atoms[i])],
                  terminal_native=[i for i in range(len(observed)) if graph.terminal(i)])
    result['pairs14_keys'] = [connectivity.pair_key(*pair) for pair in graph.pairs(3)]
    # Compare complete printed ADP pair multisets, not just restraint counts.
    expected_adp, observed_adp, simu_sigmas = Counter(), Counter(), {}
    for item in restraints.resolve_instructions(parsed):
        kw = item.instruction.keyword
        if kw not in ('DELU', 'RIGU', 'SIMU'):
            continue
        selected = {ref.index for ref in item.atoms}
        anis = {i for i in selected if not parsed.atoms[i].is_isotropic
                and not insfile._is_hydrogen(parsed.atoms[i])}
        if kw == 'SIMU':
            s1, s2, cutoff = item.instruction.parameters
            for i in sorted(anis):
                for j in sorted(anis):
                    if i < j and graph.distance(i, restraints.AtomRef(j)) < cutoff:
                        sigma = s2 if graph.terminal(i) or graph.terminal(j) else s1
                        key = (kw, i, j)
                        simu_sigmas[key] = min(simu_sigmas.get(key, sigma), sigma)
        else:
            # DELU: the 1,2 pairs take the first sigma, the 1,3 pairs the second.
            # RIGU's printed sigma varies by component and distance (not the input
            # sigma), so its sigma stays out of this comparison.
            s1, s2 = item.instruction.parameters[:2]
            for order, sigma in ((1, s1), (2, s2)):
                for a, b in graph.pairs(order, selected=selected, identity_only=True, for_adp=True):
                    if a.index in anis and b.index in anis:
                        key = round(sigma, 4) if kw == 'DELU' else None
                        expected_adp[(kw, a.index, b.index, key)] += 1 if kw == 'DELU' else 3
    expected_adp.update({key+(round(sigma, 4),): 6 for key, sigma in simu_sigmas.items()})
    def index(token):
        match = re.fullmatch(r'([A-Za-z0-9\'\"]+)(?:_(\d+))?(?:\^([a-z]))?', token, re.I)
        if not match:
            raise ValueError('Unrecognised ADP label: '+token)
        candidates = [a.index for a in parsed.atoms
                      if a.name.upper() == match[1].upper()
                      and a.residue_number == int(match[2] or 0)
                      and abs(a.part) == (ord(match[3].lower())-ord('a')+1 if match[3] else 0)]
        if len(candidates) != 1:
            raise ValueError('Ambiguous ADP label: '+token)
        return candidates[0]
    for line in listing.splitlines():
        match = re.fullmatch(r'\s*[-.\d]+\s+([-.\d]+)\s+(DELU|RIGU|SIMU)\s+(?:(?:U\d\d|zz|xz|yz)\s+)?(\S+)\s+(\S+)\s*', line)
        if match:
            i, j = sorted((index(match[3]), index(match[4])))
            observed_adp[(match[2], i, j, round(float(match[1]), 4) if match[2] in ('SIMU', 'DELU') else None)] += 1
    result['adp_match'] = expected_adp == observed_adp
    result['adp_native'] = {k: sum(n for key, n in expected_adp.items() if key[0] == k) for k in ('DELU','RIGU','SIMU')}
    result['adp_shelxl'] = {k: sum(n for key, n in observed_adp.items() if key[0] == k) for k in ('DELU','RIGU','SIMU')}
    result['adp_missing'] = list((observed_adp-expected_adp).items())
    result['adp_extra'] = list((expected_adp-observed_adp).items())
    return result


def cases():
    base = shelxl.edited(survey.micro(), ls_cycles=0,
                         add=['BOND', 'MORE 3', 'DELU', 'SIMU .004 .008 2'])
    edits = {
        'base': [], 'free': ['FREE C1 C2'], 'bind': ['BIND C1 C6'],
        'conn_zero': ['CONN 0 C3'], 'conn_one': ['CONN 1 C3'],
        'conn_radius': ['CONN 12 .2 C3'], 'conn_default': ['CONN 12'],
        'bind_free': ['BIND C1 C6', 'FREE C1 C6'],
        'free_bind': ['FREE C1 C6', 'BIND C1 C6'],
        'conn_bind': ['CONN 0 C3', 'BIND C1 C3'],
        'bind_conn': ['BIND C1 C3', 'CONN 0 C3'],
        'missing_conn': ['CONN 0 XX'], 'missing_bind': ['BIND C1 XX'],
        'missing_free': ['FREE C1 XX'],
        'bind_eqiv': ['EQIV $1 -X,-Y,-Z', 'BIND C1 C6_$1'],
        'free_eqiv': ['EQIV $1 -X,-Y,-Z', 'FREE C1 C2_$1'],
        'conn_element': ['CONN 0 $C'],
    }
    result = {name: shelxl.edited(base, add=lines) for name, lines in edits.items()}
    for kw, line in [('conn', 'CONN 0 C3'), ('bind', 'BIND C1 C6'),
                     ('free', 'FREE C1 C2')]:
        result[kw+'_late'] = base.replace('HKLF 4', line+'\nHKLF 4')
        result[kw+'_after_hklf'] = base.replace('HKLF 4', 'HKLF 4\n'+line)
    part = base.replace('C2 1', 'PART 1\nC2 1').replace('C3 1', 'PART 2\nC3 1').replace('C4 1', 'PART 0\nC4 1')
    for name, lines in [('parts', []), ('parts_bind', ['BIND 1 2']),
                        ('parts_explicit', ['BIND C2 C3'])]:
        result[name] = shelxl.edited(part, add=lines)
    result['parts_negative'] = part.replace('PART 1', 'PART -1').replace('PART 2', 'PART -2')
    result['parts_negative_bind'] = shelxl.edited(result['parts_negative'], add=['BIND -1 -2'])
    result['parts_negative_positive_bind'] = shelxl.edited(result['parts_negative'], add=['BIND 1 2'])
    result['parts_mixed_bind'] = shelxl.edited(part.replace('PART 2', 'PART -2'), add=['BIND 1 2'])
    result['parts_explicit_tagged'] = shelxl.edited(part, add=['BIND C2^a C3^b'])
    result['conn_empty'] = shelxl.edited(base, add=['CONN'])
    result['conn_global_zero'] = shelxl.edited(base, add=['CONN 0'])
    result['conn_global_one'] = shelxl.edited(base, add=['CONN 1'])
    result['conn_reverse'] = shelxl.edited(base, add=['CONN 0 C3', 'CONN 12 C3'])
    result['conn_reverse_late'] = base.replace('C4 1', 'CONN 0 C3\nCONN 12 C3\nC4 1')
    result['conn_order_late'] = shelxl.edited(base, add=['CONN 0 C3']).replace('HKLF 4', 'CONN 12 C3\nHKLF 4')
    # One geometry, three alternatives for signed PART symmetry exclusion.
    sym = base.replace('C1 1 0.142857143 0.133333333 0.125000000',
                       'C1 1 .04 .03 .02')
    for p in (0, 1, -1):
        result['sym_part_'+str(p)] = sym.replace('C1 1', f'PART {p}\nC1 1').replace('C2 1', 'PART 0\nC2 1')
    # An H within the C--C distance limit is not a connectivity node.
    result['hydrogen'] = base.replace('SFAC C', 'SFAC C H').replace('UNIT 12', 'UNIT 12 2').replace('HKLF 4', 'H1 2 .15 .14 .13 11 .04\nHKLF 4')
    result['bind_eqiv_first'] = shelxl.edited(base, add=['EQIV $1 -X,-Y,-Z', 'BIND C6_$1 C1'])
    result['free_bound_eqiv'] = shelxl.edited(base, add=['EQIV $1 -X,-Y,-Z', 'BIND C1 C6_$1', 'FREE C1 C6_$1'])
    translated = base.replace('C1 1 0.142857143 0.133333333 0.125000000', 'C1 1 .04 .2 .3').replace('C2 1 0.246428571 0.133333333 0.125000000', 'C2 1 .94 .2 .3')
    result['sym_translation'] = translated
    result['sym_translation_free'] = shelxl.edited(translated, add=['EQIV $1 -1+X,Y,Z', 'FREE C1 C2_$1'])
    # Residue name scope: current, zero, explicit, number and class.
    residue = base.replace('C1 1', 'RESI 1 LIG\nC1 1').replace('C4 1', 'RESI 0\nC4 1')
    for name, line in [('current', 'CONN 0 C3'), ('explicit', 'CONN 0 C3_1'),
                       ('number', 'CONN_1 0 C3'), ('class', 'CONN_LIG 0 C3')]:
        result['residue_'+name] = residue.replace('C2 1', line+'\nC2 1')
    for name, line in [('bind_current', 'BIND C1 C3'), ('bind_number', 'BIND_1 C1 C3'),
                       ('bind_class', 'BIND_LIG C1 C3'), ('free_current', 'FREE C1 C2'),
                       ('free_number', 'FREE_1 C1 C2'), ('free_class', 'FREE_LIG C1 C2'),
                       ('element', 'CONN 0 $C'), ('range', 'CONN 0 C2_1 > C5_0')]:
        result['residue_'+name] = residue.replace('C2 1', line+'\nC2 1')
    result['conn_radius_zero'] = shelxl.edited(base, add=['CONN 12 0 C3'])
    result['conn_radius_small'] = shelxl.edited(base, add=['CONN 12 .01 C3'])
    result['conn_radius_omitted_after_small'] = shelxl.edited(base, add=['CONN 12 .01 C3', 'CONN 12 C3'])
    result['conn_radius_zero_after_small'] = shelxl.edited(base, add=['CONN 12 .01 C3', 'CONN 12 0 C3'])
    # HFIX parent: one regular bond plus an artificial second neighbour.
    hfix = shelxl.edited(survey.probe.ins_text(0), add=['BOND', 'MORE 3'])
    for name, line in [('base', ''), ('free', 'FREE C2 C3'),
                       ('bind', 'BIND C3 C1'), ('conn', 'CONN 0 C3')]:
        result['riding_'+name] = shelxl.edited(hfix, add=[line] if line else [])
    # Same carbon test at a forced 2.4 A parent contact instead of 7.1455 A.
    close = hfix.replace('C1 1 0.10000 0.20000 0.12000', 'C1 1 .60200 .568181818 .60000')
    result['riding_bind_close'] = shelxl.edited(close, add=['BIND C3 C1'])
    for label, names in [('endpoints', 'C1 C3'), ('chain', 'C1 C2 C3'),
                         ('ends14', 'C1 C4')]:
        result['selected_'+label] = shelxl.edited(base, drop={'DELU','SIMU'}, add=['DELU '+names])
    for label, sigmas in [('weak_last', (.01, .04)), ('strong_last', (.04, .01)),
                           ('equal', (.04, .04))]:
        result['simu_overlap_'+label] = shelxl.edited(base, drop={'DELU','SIMU'},
            add=[f'SIMU {s} {2*s} 2 C1 C2' for s in sigmas])
    result['conn_range'] = shelxl.edited(base, add=['CONN 0 C2 > C4'])
    # I-4: preserve the common neighbour, choose between PART 1 and PART 2.
    i4 = ('TITL I4\nCELL .71073 30 30 30 90 90 90\nZERR 2 .001 .001 .001 0 0 0\nLATT 1\nSFAC C H\n'
          'DISP C 0 0 0\nDISP H 0 0 0\nUNIT 6 2\nL.S. 0\nFVAR 1\n'
          'C0 1 .4 .4 .4 11 .03\nAFIX 43\nH0 2 0 0 0 11 -1.2\nAFIX 0\n'
          'C1 1 .45 .4 .4 11 .03\nPART 1\nC2 1 .4 .45 .4 10.5 .03\n'
          'PART 2\nC3 1 .4 .4 .45 10.5 .03\nPART 0\nHKLF 4\nEND\n')
    for label, first, second in [('positive', 1, 2), ('reordered', 2, 1), ('signed', -1, 2)]:
        result['i4_'+label] = i4.replace('PART 1\n', f'PART {first}\n').replace('PART 2\n', f'PART {second}\n') if label != 'reordered' else i4.replace('PART 1\n', 'PART 9\n').replace('PART 2\n', 'PART 1\n').replace('PART 9\n', 'PART 2\n')
    # A four-atom chain whose 1,4 ends are a short nonbonded contact after FREE.
    chain = base
    sites = [(.2, .2, .2), (.3, .2, .2), (.3, .3, .2), (.2, .3, .2)]
    lines = []
    for r in lexer.lex(chain):
        if r.keyword in ('C5', 'C6'):
            continue
        if r.keyword in ('C1', 'C2', 'C3', 'C4'):
            k = int(r.keyword[1:])-1
            lines.append(f'{r.keyword} 1 '+ ' '.join(map(str, sites[k]))+' 11 .03 .04 =\n .05 .001 .002 .003')
        else:
            lines.append(r.text)
    chain = shelxl.edited('\n'.join(lines).replace('UNIT 12', 'UNIT 8')+'\n', drop={'DELU','SIMU'}, add=['FREE C1 C4', 'BUMP'])
    result['path14'] = chain
    result['path14_broken'] = shelxl.edited(chain, add=['FREE C2 C3'])
    result['path14_parts'] = chain.replace('C1 1', 'PART 1\nC1 1').replace('C2 1', 'PART 0\nC2 1').replace('C3 1', 'PART 2\nC3 1').replace('C4 1', 'PART 0\nC4 1')
    result['part_bridge'] = shelxl.edited(base.replace('C1 1', 'PART 1\nC1 1').replace('C2 1', 'PART 0\nC2 1').replace('C3 1', 'PART 2\nC3 1').replace('C4 1', 'PART 0\nC4 1'), drop={'SIMU'})
    # Two symmetry edges cancel in a 1,3 endpoint operation. DELU may still
    # require the intermediate site to be in the supplied asymmetric-unit list.
    symmetry_bridge = base.replace('C1 1 0.142857143 0.133333333 0.125000000', 'C1 1 .94 .2 .3').replace('C2 1 0.246428571 0.133333333 0.125000000', 'C2 1 .04 .295 .3').replace('C3 1 0.303571429 0.213333333 0.136250000', 'C3 1 .94 .39 .3')
    result['sym_bridge'] = shelxl.edited(symmetry_bridge, drop={'SIMU'})
    return result


def run_case(output, name, ins, hkl, reuse=False, reuse_only=False):
    directory = output/name
    directory.mkdir(parents=True, exist_ok=True)
    paths = ('t.ins', 't.hkl', 't.lst', 't.res', 'stdout.txt')
    def hashes():
        return {p: hashlib.sha256((directory/p).read_bytes()).hexdigest() for p in paths}
    marker = directory/'complete.json'
    valid = False
    if (reuse or reuse_only) and marker.exists():
        try:
            saved = json.loads(marker.read_text())
            valid = (saved['returncode'] == 0 and saved['hashes'] == hashes()
                     and (directory/'t.ins').read_bytes() == ins.encode('latin-1')
                     and (directory/'t.hkl').read_bytes() == hkl.encode('latin-1'))
        except (OSError, ValueError, KeyError):
            pass
    if not valid:
        if reuse_only:
            raise RuntimeError(f'{name}: no matching completed observation; reuse-only forbids rerunning SHELXL')
        marker.unlink(missing_ok=True)
        for p in paths:
            (directory/p).unlink(missing_ok=True)
        # Bytes, not text: reuse compares these files byte for byte with the
        # inputs, and text mode would turn \n into \r\n on Windows.
        (directory/'t.ins').write_bytes(ins.encode('latin-1'))
        (directory/'t.hkl').write_bytes(hkl.encode('latin-1'))
        run = shelxl.run(directory.resolve(), 't', flags=('-t1',), mem='2g', timeout=240)
        (directory/'stdout.txt').write_text(run.stdout+run.stderr)
        if run.returncode:
            raise RuntimeError(f'{name}: launcher exit {run.returncode}: {run.stderr}')
        for p in ('t.lst', 'stdout.txt'):
            if not re.search(r'finished at[^\n]+Total elapsed time:', (directory/p).read_text(encoding='latin-1')):
                raise RuntimeError(f'{name}: incomplete {p}')
        marker.write_text(json.dumps(dict(returncode=0, hashes=hashes()), indent=2)+'\n')
    listing = (directory/'t.lst').read_text(encoding='latin-1')
    parsed = shelxl.read_listing(listing)
    res = (directory/'t.res').read_text(encoding='latin-1')
    if parsed.goof is None and not parsed.errors:
        raise RuntimeError(f'{name}: no refinement or diagnosed rejection')
    if parsed.goof is None:
        if res.strip():
            raise RuntimeError(f'{name}: rejected input has a nonempty res')
    else:
        # A completed refinement must write the same atoms, in the same order, to .res.
        if not res.strip():
            raise RuntimeError(f'{name}: refinement finished but .res is empty')
        if [a.name for a in insfile.read(res).atoms] != [a.name for a in insfile.read(ins).atoms]:
            raise RuntimeError(f'{name}: .res atom names differ from the input')
    row = dict(case=name, errors=parsed.errors, restraints=parsed.n_restraints,
               outcome='refinement' if parsed.goof is not None else 'input_error',
               delu=len(re.findall(r'^\s+[-.\d]+\s+[-.\d]+\s+DELU ', listing, re.M)),
               simu=len(re.findall(r'^\s+[-.\d]+\s+[-.\d]+\s+SIMU ', listing, re.M)))
    if name.startswith('path14'):
        row['bump_pairs'] = re.findall(r'\bBUMP (C\d+) (C\d+)\s*$', listing, re.M)
    if parsed.goof is not None:
        try:
            row['graph'] = compare_graph(ins, listing)
        except insfile.ShelxError as error:
            row['native_error'] = str(error)
    (directory/'summary.json').write_text(json.dumps(row, indent=2)+'\n')
    print(json.dumps({k: v for k, v in row.items() if k != 'graph'} |
                     ({'graph_difference': [len(row['graph']['missing']), len(row['graph']['extra'])]} if 'graph' in row else {})), flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('names', nargs='*')
    parser.add_argument('--output', type=Path, default=Path('out/bond-table/synthetic'))
    parser.add_argument('--reuse', action='store_true')
    parser.add_argument('--reuse-only', action='store_true',
                        help='Require matching completed output; never run SHELXL')
    parser.add_argument('--deposited', action='store_true')
    parser.add_argument('--global-adp', action='store_true')
    parser.add_argument('--hfix-parity', action='store_true')
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    if args.hfix_parity:
        hfix_parity(args.output)
        return
    if args.deposited:
        rows = []
        for name in (args.names or ['1569231', '1569852', '2022795', '2023082', '2333601', '2506278']):
            root = survey.ROOT/'tests/data'
            path = root/(name+'.cif') if name in ('2333601', '2506278') else root/'cod/extra'/(name+'.cif')
            dep = cifref.read_deposit(path)
            text = shelxl.with_disp(shelxl.edited(dep.res_text, drop={'ACTA'}, ls_cycles=0,
                                                add=['BOND', 'MORE 3']), dep.reference.dispersion)
            if args.global_adp:
                text = shelxl.edited(text, drop=set(restraints.COMMANDS)|{'DEFS'},
                                     add=['DELU', 'SIMU .004 .008 2'])
            rows.append(run_case(args.output, name, text, dep.hkl_text, args.reuse, args.reuse_only))
        (args.output/'results.json').write_text(json.dumps(rows, indent=2)+'\n')
        if args.verify and not all(verify(row) for row in rows):
            raise AssertionError('Deposited comparison differs; inspect results.json')
        return
    hkl = survey.probe.hkl_text(survey.micro(), d_min=1., seed=14)
    available = cases()
    rows = [run_case(args.output, n, available[n],
                     survey.probe.hkl_text(survey.probe.ins_text(0)) if n.startswith('riding_')
                     else hkl, args.reuse, args.reuse_only)
            for n in (args.names or available)]
    (args.output/'results.json').write_text(json.dumps(rows, indent=2)+'\n')
    if args.verify and not all(verify(row) for row in rows):
        raise AssertionError('Synthetic comparison differs; inspect results.json')


if __name__ == '__main__':
    main()
