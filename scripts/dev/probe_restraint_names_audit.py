"""Recheck step 13-1 audit inputs against saved, input-matched SHELXL runs.

The audit checkout is read only. This script performs no SHELXL invocation.
Numerical ADP definitions remain the responsibility of steps 16-1 through 16-3.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import importlib.util
import io
import json
import re
from pathlib import Path

from takanawa import job
from takanawa.dev import shelxl
from takanawa.shelx import build, insfile
from probe_restraint_names import reference_key, table_rows

ROOT = Path(__file__).resolve().parents[2]
CASES = ("isor_element isor_named simu_element delu_element rigu_element "
         "isor_residue isor_residue_named isor_class isor_star "
         "delu_part rigu_part simu_part delu_atom "
         "delu_atom_sym isor_cross_range isor_cross_explicit "
         "eqiv_undefined eqiv_duplicate eqiv_forward sadi_even sadi_odd star "
         "range_reverse range_chain last cross_range isor_reverse "
         "isor_range isor_last isor_chain sym_res_first sym_op_first").split()
REJECTED = set(("eqiv_undefined eqiv_duplicate sadi_odd range range_reverse "
                "range_chain last cross_range isor_reverse "
                "sym_res_first sym_op_first").split())
UNSUPPORTED = {"delu_part", "rigu_part", "delu_atom_sym"}
COMPONENTS = {"bond": 1, "bond_similarity": 1, "isotropic_adp": 6,
              "adp_similarity": 6, "rigid_bond": 1, "rigu": 3}
EXPECTED = {
    "isor_element": (6, [(5,)]), "isor_named": (6, [(5,)]),
    "simu_element": (0, []), "delu_element": (0, []), "rigu_element": (0, []),
    "isor_residue": (12, [(0,), (1,)]),
    "isor_residue_named": (12, [(0,), (1,)]),
    "isor_class": (36, [(i,) for i in range(6)]),
    "isor_star": (36, [(i,) for i in range(6)]),
    "simu_part": (6, [(0, 1)]), "delu_atom": (1, [(0, 1)]),
    "isor_cross_range": (24, [(i,) for i in range(4)]),
    "isor_cross_explicit": (24, [(i,) for i in range(4)]),
    "eqiv_forward": (1, [(0, 1)]),
    "star": (0, []),
    "sadi_even": (1, [((0, 1), (2, 3))]),
    "isor_range": (24, [(i,) for i in range(4)]),
    "isor_last": (24, [(i,) for i in range(2, 6)]),
    "isor_chain": (18, [(0,), (1,), (3,)]),
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check_listing_pairs(text, listing_text, model):
    """Compare each printed identity, and report when the saved table is absent.

    Most original ADP audit runs have no disagreeable rows. Their counts and
    fixed EXPECTED selections cannot independently establish SHELXL identities.
    """
    parsed = insfile.read(text)
    operations = [(int(r.words[0][1:]), ''.join(r.words[1:]).lower())
                  for r in parsed.by_keyword('EQIV')]
    table = re.search(r'Disagreeable restraints[^\n]*\n(.*?)Summary of restraints applied',
                      listing_text, re.S)
    printed = table_rows({'table': table[1] if table else None})
    actual = Counter()
    for kw, labels in printed:
        refs = tuple(reference_key(parsed, label, operations) for label in labels)
        # These saved audit rows use identity EQIVs. Do not erase a future
        # nonidentity operation to make it compare equal by atom indices alone.
        if any(not build.sgtbx.rt_mx(op).is_unit_mx() for _, op in refs):
            raise AssertionError(('Audit listing needs symmetry comparison', refs))
        indices = tuple(i for i, _ in refs)
        key = (tuple(sorted((tuple(sorted(indices[:2])), tuple(sorted(indices[2:])))))
               if kw == 'SAME/SADI' else tuple(sorted(indices)))
        actual[kw, key] += 1
    expected = Counter()
    for kind, kw in (('bond', 'DFIX'), ('bond_similarity', 'SAME/SADI'),
                     ('isotropic_adp', 'ISOR'), ('adp_similarity', 'SIMU'),
                     ('rigid_bond', 'DELU'), ('rigu', 'RIGU')):
        for proxy in getattr(model.restraints_manager, kind+'_proxies', None) or ():
            indices = proxy.i_seqs
            key = (tuple(sorted(tuple(sorted(pair)) for pair in indices))
                   if kind == 'bond_similarity' else tuple(sorted(indices)))
            expected[kw, key] += COMPONENTS[kind]
    if actual - expected:
        raise AssertionError(('SHELXL listing atom identities differ', actual, expected))
    # For the two distance audit inputs the complete disagreeable table exists.
    if any(kw in ('DFIX', 'SAME/SADI') for kw, _ in expected) and actual != expected:
        raise AssertionError(('Missing SHELXL distance audit rows', actual, expected))
    return dict(printed_components=sum(actual.values()),
                identity_comparison=('complete' if actual and actual == expected else
                                     'partial' if actual else 'no printed identities'))


def check(audit_root, output):
    spec = importlib.util.spec_from_file_location(
        'saved_silent_audit', audit_root/'scripts/dev/probe_silent_input.py')
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    definitions, hkl = audit.cases()
    rows = []
    for name in CASES:
        text, data = definitions[name]
        directory = audit_root/'out/silent-audit'/name
        saved = json.loads((directory/'result.json').read_text())
        for suffix, expected in (('ins', text), ('hkl', data or hkl)):
            content = expected.encode('latin-1')
            assert saved[suffix+'_sha256'] == digest(content), (name, 'stale metadata')
            assert (directory/'shelxl'/('t.'+suffix)).read_bytes() == content, name
        listing_text = (directory/'shelxl/t.lst').read_text(encoding='latin-1')
        listing = shelxl.read_listing(listing_text)
        assert listing.n_restraints == saved['shelxl']['n_restraints'], name
        assert saved['shelxl']['finished'], name
        row = dict(case=name, shelxl=saved['shelxl']['outcome'],
                   shelxl_count=listing.n_restraints, shelxl_errors=listing.errors)
        try:
            model = build.build(text)
        except insfile.ShelxError as error:
            row.update(takanawa='rejected', error=str(error))
            assert name in REJECTED and row['shelxl'] == 'rejected_or_incomplete', row
        else:
            row.update(unsupported=model.unsupported, pairs=[], components=0)
            for kind, factor in COMPONENTS.items():
                proxies = getattr(model.restraints_manager, kind+'_proxies', None)
                for proxy in proxies or ():
                    pair = tuple(proxy.i_seqs)
                    row['pairs'].append(pair)
                    row['components'] += factor
            if name in UNSUPPORTED:
                assert model.unsupported, row
                required = ('distinct positive PARTs' if name.endswith('_part')
                            else 'symmetry references in ADP')
                assert any(required in u for u in model.unsupported), row
                row['takanawa'] = 'unsupported'
            else:
                assert not model.unsupported and name not in REJECTED, row
                count, pairs = EXPECTED[name]
                assert row['components'] == listing.n_restraints == count, row
                assert sorted(row['pairs']) == sorted(pairs), row
                if name == 'eqiv_forward':
                    proxy, = model.restraints_manager.bond_proxies
                    assert proxy.rt_mx_ji is None or proxy.rt_mx_ji.is_unit_mx()
                row.update(check_listing_pairs(text, listing_text, model))
                row['takanawa'] = 'matched'
        target = output/'audit'/name
        target.mkdir(parents=True, exist_ok=True)
        (target/'t.ins').write_text(text, encoding='latin-1')
        (target/'t.hkl').write_text(data or hkl, encoding='latin-1')
        stream = io.StringIO()
        assert job.run(str(target/'t'), threads=1, stream=stream) == 0, name
        stdout = stream.getvalue()
        (target/'stdout.txt').write_text(stdout)
        assert 'Total elapsed time:' in stdout, name
        completed = bool((target/'t.res').read_text(encoding='latin-1').strip())
        assert completed == (row['takanawa'] == 'matched'), row
        row['job_completed'] = completed
        rows.append(row)
        print(json.dumps(row), flush=True)
    output.mkdir(parents=True, exist_ok=True)
    (output/'audit-verification.json').write_text(json.dumps(rows, indent=2)+'\n')
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit-root', type=Path, default=ROOT.parent/'silent-audit')
    parser.add_argument('--output', type=Path, default=ROOT/'out/restraint-names')
    args = parser.parse_args()
    check(args.audit_root, args.output)


if __name__ == '__main__':
    main()
