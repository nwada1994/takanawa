"""Survey a paced sample of COD deposits for stage 3 constraints."""


def main():
    import collections
    import json
    import pathlib
    import re
    import time
    import urllib.request
    from takanawa.shelx import insfile, lexer

    root = pathlib.Path(__file__).resolve().parents[2]
    out = root / 'out/linear-constraints/inventory'
    out.mkdir(parents=True, exist_ok=True)
    totals = collections.Counter()
    rows = []
    for number in list(range(2023000, 2023100)) + list(range(1570000, 1570100)):
        path = out / f'{number}.cif'
        try:
            if not path.exists():
                with urllib.request.urlopen(f'https://www.crystallography.net/cod/{number}.cif', timeout=20) as response:
                    data = response.read(4_000_001)
                path.write_bytes(data)
                time.sleep(2.0)
            text = path.read_text(encoding='utf-8', errors='replace')
            if len(text) > 4_000_000:
                continue
            match = re.search(r'(?ms)^_shelx_res_file\s*\n;\s*\n(.*?)\n;', text)
            if not match or '_shelx_hkl_file' not in text:
                continue
            ins = insfile.read(match.group(1))
            found = set()
            for atom in ins.atoms:
                for name, fields in [('site', atom.site), ('u_iso' if atom.is_isotropic else 'u_aniso', atom.u)]:
                    if any(c.kind in ('fv', 'fv_minus_1') for c in fields):
                        found.add(name + '_fv')
                    if len(fields) > 1 and 0 < sum(c.kind in ('fixed', 'zero') for c in fields) < len(fields):
                        found.add(name + '_part_fixed')
            for group in ins.afix_groups:
                if group.m == 12: found.add('afix_12')
                if group.m in (5, 6, 7, 10, 11) and group.n in (6, 9): found.add(f'afix_{group.mn}')
                if group.m > 16: found.add('afix_frag')
            for record in ins.records:
                if record.keyword == 'HKLF': break
                if record.kind == lexer.INSTRUCTION and record.keyword in ('EADP', 'EXYZ', 'SPEC', 'FRAG', 'MOVE'):
                    found.add(record.keyword)
            totals.update(found)
            rows.append({'cod': number, 'features': sorted(found)})
            (out / 'results.json').write_text(json.dumps({'totals': totals, 'rows': rows}, indent=2) + '\n')
            print(number, ','.join(sorted(found)), flush=True)
        except Exception as exc:
            print(number, type(exc).__name__, str(exc), flush=True)
            time.sleep(2.0)


if __name__ == '__main__':
    main()
