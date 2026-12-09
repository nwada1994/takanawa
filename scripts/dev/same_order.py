"""Predict SAME/SADI group order from input and observed connectivity only.

Development tool, inferred from SHELXL output; no SHELXL code is read.
Prediction functions use only Python's standard library and do not mutate
inputs. The reader resolves SHELX syntax with takanawa, without building
restraint rows or reading their order from the observed sigma section.

Validate every saved synthetic input, failing on mismatch or missing data:
  PYTHONPATH=src:scripts/dev <main env>/bin/python scripts/dev/same_order.py \
    --expect-inputs 148 --expect-rejections 1 out/same-order/{train,holdout,\
class-holdout,class-four,class-equal,suffix,explore,extra}
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import re

from delu_pair_order import checked_output


def generate_groups(order, connectivity, commands):
    """Generate raw groups: later target endpoint outside, earlier inside.

    SAME targets must be in atom-row order. References are the corresponding
    resolved atom identifiers, in instruction order. A command has kind
    'same', reference, target, sigmas, or kind 'sadi', pairs, sigma. Residue
    class expansion is performed by the reader before calling this function.
    Both endpoints of each distance are normalized to atom-row order.
    """
    rank = {atom: i for i, atom in enumerate(order)}
    if len(rank) != len(order):
        raise ValueError('duplicate atom identifier in order')
    result = []
    for command in commands:
        if command['kind'] == 'sadi':
            pairs = [tuple(sorted(pair, key=rank.__getitem__))
                     for pair in command['pairs']]
            result.append((command['sigma'], pairs))
            continue
        if command['kind'] != 'same':
            raise ValueError('unknown resolved command kind')
        target, reference = command['target'], command['reference']
        if len(target) != len(reference):
            raise ValueError('SAME correspondence lengths differ')
        if (len(set(target)) != len(target)
                or list(target) != sorted(target, key=rank.__getitem__)):
            raise ValueError('SAME targets must be unique and in atom-row order')
        if not target or not connectivity[target[0]]:
            continue
        for j in range(1, len(target)):
            for i in range(j):
                a, b = target[i], target[j]
                if b in connectivity[a]:
                    depth = 1
                elif any(b in connectivity.get(n, ()) for n in connectivity[a]):
                    depth = 2
                else:
                    continue
                pair = tuple(sorted((reference[i], reference[j]), key=rank.__getitem__))
                result.append((command['sigmas'][depth - 1], [pair, (a, b)]))
    return result


def remove_degenerate_groups(raw):
    """Remove self-distance/identical-distance groups with tail exchanges."""
    result = list(raw)
    index = 0
    while index < len(result):
        pairs = result[index][1]
        if len({frozenset(pair) for pair in pairs}) < 2 or any(a == b for a, b in pairs):
            result[index] = result[-1]
            result.pop()
        else:
            index += 1
    return result


def partition_sigma_two_pointer(raw):
    """Gather ascending sigma keys; skip nonmatching items at the right."""
    result = list(raw)
    start = 0
    for sigma in sorted({s for s, _ in result}):
        left, right = start, len(result) - 1
        while left <= right:
            while left <= right and result[left][0] == sigma:
                left += 1
            while left <= right and result[right][0] != sigma:
                right -= 1
            if left < right:
                result[left], result[right] = result[right], result[left]
                left += 1
                right -= 1
        start = left
    return result


def gather_equivalence_groups(raw):
    """Gather overlapping groups by forward swaps, repeating for closure.

    The next group starts at the current unprocessed head. Collect every
    group at the same sigma that shares a distance already collected. Swap
    each match into the next position at the front. Repeat the forward scan
    when newly collected distances may connect previously skipped groups.
    Deduplicate distances only after gathering, preserving first occurrences.
    """
    items = [(sigma, list(pairs)) for sigma, pairs in raw]
    result = []
    start = 0
    while start < len(items):
        sigma = items[start][0]
        keys = set(map(frozenset, items[start][1]))
        end = start + 1
        changed = True
        while changed:
            changed = False
            for index in range(end, len(items)):
                if (items[index][0] == sigma
                        and any(frozenset(pair) in keys for pair in items[index][1])):
                    keys.update(map(frozenset, items[index][1]))
                    items[end], items[index] = items[index], items[end]
                    end += 1
                    changed = True
        pairs, seen = [], set()
        for _, group in items[start:end]:
            for pair in group:
                key = frozenset(pair)
                if key not in seen:
                    pairs.append(pair)
                    seen.add(key)
        if len(pairs) > 1:
            result.append((sigma, pairs))
        start = end
    return result


def same_group_order(order, connectivity, commands):
    """Predict ordered sigma-section groups for resolved SAME/SADI commands.

    Only identity-image endpoints and ordinary PART 0 atoms are modeled.
    Connectivity may include intermediates outside a SAME target fragment.
    Inputs are not modified. Numerical restraint equations are not built.
    """
    raw = generate_groups(order, connectivity, commands)
    raw = remove_degenerate_groups(raw)
    return gather_equivalence_groups(partition_sigma_two_pointer(raw))


def representative_rows(groups, coordinates, more=3):
    """Maximum difference per group, with the observed etc. rule.

    Represent the two distances in their group occurrence order, irrespective
    of which is longer. Append etc. iff the second distance has index > 1
    (zero based). Tied maximum differences are outside these observations.
    """
    rows = []
    for sigma, pairs in groups:
        distances = [math.dist(coordinates[a], coordinates[b]) for a, b in pairs]
        candidates = [(abs(distances[i] - distances[j]), i, j)
                      for i, j in combinations(range(len(pairs)), 2)]
        if not candidates:
            continue
        candidates.sort(reverse=True)
        if len(candidates) > 1 and candidates[0][0] - candidates[1][0] < 1e-9:
            raise ValueError('tied maximum distance difference is unverified')
        error, i, j = candidates[0]
        if more == 3 or error > 3 * sigma:
            rows.append((error, sigma, tuple(pairs[i] + pairs[j]), j > 1))
    return rows


def read_sigma_groups(listing):
    title = 'Sigma and equivalent (non)bonds for SAME, SADI and NCSY'
    if title not in listing:
        return []
    section = listing.split(title, 1)[1].split('\n\n', 1)[0]
    groups = []
    for line in section.splitlines():
        match = re.match(r'\s+([.\d]+)\s+(.*)', line)
        if match:
            groups.append((float(match[1]), re.findall(r'(\S+) - (\S+)', match[2])))
        elif line.strip():
            pairs = re.findall(r'(\S+) - (\S+)', line)
            if not groups or not pairs:
                raise ValueError('unparsed sigma line ' + line)
            groups[-1][1].extend(pairs)
    return groups


def read_connectivity(listing, order):
    section = listing.split('Covalent radii and connectivity table', 1)[1]
    blocks = section.split('\n\n', 2)
    if len(blocks) < 2:
        raise ValueError('missing connectivity block')
    section = blocks[1]
    adjacency = {atom: [] for atom in order}
    for line in section.splitlines():
        match = re.match(r'\s+(\S+) - (.*)', line)
        if match and match[1] in adjacency:
            tokens = match[2].split()
            if match[2] != 'no bonds found' and any(a not in adjacency for a in tokens):
                raise ValueError('unverified connectivity image or continuation: ' + line)
            adjacency[match[1]] = [a for a in tokens if a in adjacency]
    return adjacency


def read_rows(listing):
    rows = []
    for line in listing.splitlines():
        match = re.match(r'\s+([.\d]+)\s+([.\d]+)\s+SAME/SADI (.*)', line)
        if not match:
            continue
        tail = match[3].split()
        etc = tail[-1] == 'etc.'
        if etc:
            tail.pop()
        if len(tail) != 4 or match[3] != ' '.join(tail) + ('  etc.' if etc else ''):
            raise ValueError('unparsed SAME/SADI row or spacing: ' + line)
        rows.append((float(match[1]), float(match[2]), tuple(tail), etc))
    return rows


def observations(path):
    from same_order_saved import read_meta

    text, listing = checked_output(path)
    case_path = path / 'case.json'
    metadata = json.loads(case_path.read_text()) if case_path.exists() else {}
    if ('ins_sha256' in metadata
            and metadata['ins_sha256'] != hashlib.sha256(text.encode('latin1')).hexdigest()):
        raise ValueError('case metadata is from another input')
    # Resolve the actual checked input. Do not trust manifest coordinates or
    # correspondence guesses, and do not use observed groups to predict them.
    metadata.update(read_meta(text))
    graph_listing = listing
    if 'Covalent radii and connectivity table' not in listing:
        # MORE 0 omits connectivity. Use a separately checked MORE 3 control
        # with byte-identical input after removing only the MORE instruction.
        source = metadata.get('connectivity_source')
        if not source:
            raise ValueError('missing connectivity and no checked control')
        other_text, graph_listing = checked_output((path / source).resolve())
        strip_more = lambda s: re.sub(r'^MORE[^\n]*\n', '', s, flags=re.M)
        if strip_more(text) != strip_more(other_text):
            raise ValueError('connectivity control input differs beyond MORE')
    return (metadata, read_connectivity(graph_listing, metadata['order']),
            read_sigma_groups(listing), read_rows(listing))


def validate_case(path):
    metadata, adjacency, observed, rows = observations(path)
    if metadata['ls_cycles'] != 0:
        raise ValueError('synthetic validator requires one L.S. 0 table')
    predicted = same_group_order(metadata['order'], adjacency, metadata['commands'])
    errors = []
    # In the observed MORE 0/1/default inputs the sigma section is absent.
    printed_groups = predicted if metadata['more'] >= 2 else []
    if printed_groups != observed:
        errors.append(dict(kind='groups', predicted=printed_groups, observed=observed))
    predicted_rows = representative_rows(predicted, metadata['coords'], metadata['more'])
    signature = lambda rs: [(sigma, atoms, etc) for _, sigma, atoms, etc in rs]
    if signature(predicted_rows) != signature(rows):
        errors.append(dict(kind='rows', predicted=predicted_rows, observed=rows))
    elif any(abs(a[0] - b[0]) > .000055 for a, b in zip(predicted_rows, rows)):
        errors.append(dict(kind='errors', predicted=predicted_rows, observed=rows))
    return metadata, predicted, rows, errors


def checked_rejection(path):
    """Accept only the deliberately generated SAME_0 input rejection."""
    from probe_restraints_survey import reusable

    expected = ('CANNOT RESOLVE SAME_0',)
    return (path.name == 'explicit_star0'
            and reusable(path, (path / 't.ins').read_text(encoding='latin1'),
                         (path / 't.hkl').read_text(encoding='latin1'), expected))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('roots', nargs='+', type=Path)
    parser.add_argument('--expect-inputs', type=int, required=True)
    parser.add_argument('--expect-rejections', type=int, default=0)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    counts = dict(inputs=0, refinements=0, rejections=0, groups=0, rows=0, etc=0, failures=0)
    families = defaultdict(lambda: dict(inputs=0, matched=0))
    details = []
    seen = set()
    for root in args.roots:
        if not root.is_dir():
            counts['failures'] += 1
            print('FAIL missing root', root)
            continue
        paths = sorted(path for path in root.iterdir() if path.is_dir())
        if not paths:
            counts['failures'] += 1
            print('FAIL empty root', root)
        for path in paths:
            counts['inputs'] += 1
            try:
                if path.resolve() in seen:
                    raise ValueError('duplicate input path')
                seen.add(path.resolve())
                record = json.loads((path / 'complete.json').read_text())
                if record.get('outcome') == 'input_error':
                    if not checked_rejection(path):
                        raise ValueError('unexpected or incomplete input rejection')
                    counts['rejections'] += 1
                    details.append(dict(path=str(path), outcome='expected_rejection'))
                    continue
                metadata, groups, rows, errors = validate_case(path)
                family = root.name + '/' + metadata.get('family', 'focused')
                families[family]['inputs'] += 1
                families[family]['matched'] += not errors
                counts['refinements'] += 1
                counts['groups'] += len(groups)
                counts['rows'] += len(rows)
                counts['etc'] += sum(row[3] for row in rows)
                details.append(dict(path=str(path), groups=len(groups), rows=len(rows),
                                    etc=sum(row[3] for row in rows), errors=errors))
                if errors:
                    counts['failures'] += 1
                    print('FAIL', path, json.dumps(errors))
            except (OSError, ValueError, IndexError, KeyError) as error:
                counts['failures'] += 1
                print('FAIL', path, str(error))
        print(root, 'inputs', len(paths))
    for key, expected in [('inputs', args.expect_inputs), ('rejections', args.expect_rejections)]:
        if counts[key] != expected:
            counts['failures'] += 1
            print(f'FAIL {key}: {counts[key]} != {expected}')
    report = dict(counts=counts, families=dict(sorted(families.items())), details=details)
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(counts, sort_keys=True))
    return 1 if counts['failures'] else 0


if __name__ == '__main__':
    raise SystemExit(main())
