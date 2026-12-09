"""Count deposited constraint forms; detailed private results stay under out/."""


def main():
    from collections import Counter
    from pathlib import Path
    import json
    from takanawa.dev import cifref
    from takanawa.shelx import hfix, insfile, lexer, policy

    ROOT = Path(__file__).resolve().parents[2]
    OUT = ROOT / 'out/constraints-survey'
    OUT.mkdir(parents=True, exist_ok=True)
    paths = sorted((ROOT / 'tests/data/cod').rglob('*.cif')) + [ROOT / f'tests/data/{n}.cif' for n in (2333601, 2506278)]
    rows = []
    paths += [ROOT / f'tests/data/{n}.res' for n in (2333601, 2506278)]
    for path in paths:
        try:
            ins = insfile.read(cifref.read_deposit(path).res_text if path.suffix == '.cif' else path.read_text(encoding='latin-1'))
            counts = Counter()
            for a in ins.atoms:
                for label, fields in [('site', a.site), ('u_iso' if a.is_isotropic else 'u_aniso', a.u)]:
                    counts[label + '_fv_fields'] += sum(c.kind in ('fv', 'fv_minus_1') for c in fields)
                    counts[label + '_fv_atoms'] += any(c.kind in ('fv', 'fv_minus_1') for c in fields)
                    counts[label + '_part_fixed_atoms'] += 0 < sum(c.kind == 'fixed' for c in fields) < len(fields)
            for g in ins.afix_groups:
                counts['afix_' + str(g.mn)] += 1
                if g.mn in (33, 137) and g.atoms:
                    atoms = [ins.atoms[i] for i in g.atoms]
                    if not hfix.has_no_coordinates(atoms):
                        counts['afix_' + str(g.mn) + '_with_coordinates'] += 1
            for r in ins.records:
                if r.keyword == 'HKLF': break
                if r.kind != lexer.INSTRUCTION: continue
                if r.keyword in ('EADP','EXYZ','SPEC','FRAG','FEND','MOVE'):
                    counts[r.keyword] += 1
                    if r.keyword in ('EADP','EXYZ'):
                        names = [w.upper() for w in r.words if not insfile.is_number(w) and w not in ('>', '<')]
                        counts[r.keyword + '_named_tokens'] += len(names)
                        atoms = [a for a in ins.atoms if a.name.upper() in names]
                        if len({a.is_isotropic for a in atoms}) > 1: counts[r.keyword + '_mixed_lines'] += 1
            verdict = policy.check(ins)
            needles = ('coordinates tied to free', 'partly fixed coordinates', 'U tied to free', 'partly fixed Uij', 'AFIX ', 'fit FRAG', 'fit the shape', 'idealise the hydrogen', 'does not support EADP', 'does not support EXYZ', 'does not support SPEC', 'does not support MOVE')
            stage3_errors = [e for e in verdict.errors if any(s in e for s in needles)]
            rows.append(dict(source=str(path.relative_to(ROOT)), counts=dict(+counts), stage3_errors=stage3_errors, all_errors=len(verdict.errors)))
        except Exception as e:
            rows.append(dict(source=str(path.relative_to(ROOT)), error=repr(e)))
    total = sum((Counter(r.get('counts', {})) for r in rows), Counter())
    summary = dict(files=len(rows), failed=sum('error' in r for r in rows), stage3_refused=sum(bool(r.get('stage3_errors')) for r in rows), any_refused=sum(r.get('all_errors',0)>0 for r in rows), totals=dict(total), structures_per_form={k:sum(r.get('counts',{}).get(k,0)>0 for r in rows) for k in total})
    (OUT / 'inventory.json').write_text(json.dumps(dict(summary=summary,rows=rows), indent=2)+'\n')
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
