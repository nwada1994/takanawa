"""Resolve observed SAME input syntax and check the two saved COD outputs.

Syntax resolution uses takanawa's lexer/name resolver, without constructing
restraint groups, refinement rows, or a crystallographic refinement model.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path
import re

from delu_pair_order import checked_output
from same_order import (read_connectivity, read_rows, read_sigma_groups,
                        representative_rows, same_group_order)

SAVED = Path(str(Path.home()) + '/claude/takanawa/out/same/final/shelxl')


def read_meta(text):
    from takanawa.shelx import insfile, restraints

    ins = insfile.read(text)
    resolver = restraints.Resolver(ins)
    names = [atom.label for atom in ins.atoms]
    heavy = [atom for atom in ins.atoms if not insfile._is_hydrogen(atom)]
    commands = []
    for command in restraints.read_instructions(ins):
        if command.keyword == 'SAME':
            resolved = list(resolver.resolve(command))
            if command.suffix and not command.suffix.isdigit():
                # Observed class/* expansion: residue-row order, all residue
                # pairs with the later residue outside. The earlier target
                # starts at that residue's first non-H atom, even when the
                # first written reference name names another atom or residue.
                resolved.sort(key=lambda item: min(
                    (atom.index for atom in heavy if atom.residue_number == item.residue),
                    default=len(ins.atoms)))
                correspondences = []
                for j in range(1, len(resolved)):
                    for i in range(j):
                        start = next(atom.index for atom in heavy
                                     if atom.residue_number == resolved[i].residue)
                        correspondences.append((resolved[j], start))
            else:
                item, = resolved
                correspondences = [(item, command.atom_position)]
            for item, start in correspondences:
                reference = item.ordered_atoms or item.atoms
                if any(ref.symmetry is not None or ref.part for ref in reference):
                    raise ValueError('symmetry/PART reference is unverified here')
                target = [atom for atom in heavy if atom.index >= start][:len(reference)]
                if any(atom.part for atom in target):
                    raise ValueError('PART target is unverified here')
                commands.append(dict(kind='same', sigmas=command.parameters,
                                     reference=[names[ref.index] for ref in reference[:len(target)]],
                                     target=[atom.label for atom in target]))
        elif command.keyword == 'SADI':
            pairs = []
            for item in resolver.resolve(command):
                for pair in item.pairs:
                    if any(ref.symmetry is not None or ref.part for ref in pair):
                        raise ValueError('symmetry/PART SADI pair is unverified here')
                    pairs.append(tuple(names[ref.index] for ref in pair))
            commands.append(dict(kind='sadi', pairs=pairs, sigma=command.parameters[0]))
    a, b, c, alpha, beta, gamma = ins.cell
    alpha, beta, gamma = map(math.radians, (alpha, beta, gamma))
    cx = c * math.cos(beta)
    cy = c * (math.cos(alpha) - math.cos(beta) * math.cos(gamma)) / math.sin(gamma)
    cz = math.sqrt(c * c - cx * cx - cy * cy)
    coordinates = {}
    for atom in ins.atoms:
        x, y, z = (value.value(ins.fvar) for value in atom.site)
        coordinates[atom.label] = (a*x + b*math.cos(gamma)*y + cx*z,
                                   b*math.sin(gamma)*y + cy*z, cz*z)
    more = re.findall(r'^MORE\s+(-?\d+)', text, re.M)
    return dict(order=names, coords=coordinates, commands=commands,
                more=int(more[-1]) if more else 1, ls_cycles=ins.ls_cycles)


def sections(listing, order):
    tables = [read_rows(text.split('Summary of restraints applied', 1)[0])
              for text in listing.split('Disagreeable restraints before cycle')[1:]]
    return read_connectivity(listing, order), read_sigma_groups(listing), tables


def validate_saved(path):
    text, listing = checked_output(path)
    metadata = read_meta(text)
    adjacency, observed_groups, tables = sections(listing, metadata['order'])
    predicted = same_group_order(metadata['order'], adjacency, metadata['commands'])
    errors = []
    if predicted != observed_groups:
        errors.append(('groups', predicted, observed_groups))
    if len(tables) != metadata['ls_cycles'] + 1:
        errors.append(('table_count', len(tables), metadata['ls_cycles'] + 1))
    # All cycles use the same group order. Independently check orientation
    # and etc. against the group's distance indices in every saved table.
    for cycle, rows in enumerate(tables, 1):
        if len(rows) != len(predicted):
            errors.append(('rows_in_cycle', cycle, len(rows), len(predicted)))
            continue
        for (sigma, pairs), (_, observed_sigma, atoms, etc) in zip(predicted, rows):
            try:
                i, j = pairs.index(atoms[:2]), pairs.index(atoms[2:])
            except ValueError:
                errors.append(('group_in_cycle', cycle, atoms, pairs))
                continue
            if sigma != observed_sigma or i >= j or etc != (j > 1):
                errors.append(('orientation_or_etc', cycle, sigma, atoms, etc))
    if tables:
        first = representative_rows(predicted, metadata['coords'])
        final_metadata = read_meta((path / 't.res').read_text(encoding='latin1'))
        final = representative_rows(predicted, final_metadata['coords'])
        signature = lambda rows: [(s, pair, etc) for _, s, pair, etc in rows]
        for label, expected, actual in [('cycle1', first, tables[0]), ('final', final, tables[-1])]:
            if signature(expected) != signature(actual):
                errors.append((label, expected, actual))
        if len(first) == len(tables[0]) and any(
                abs(a[0] - b[0]) > .000055 for a, b in zip(first, tables[0])):
            errors.append(('cycle1_error', first, tables[0]))
    return errors, len(predicted), len(tables)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path, nargs='?', default=SAVED)
    args = parser.parse_args()
    failures = 0
    for name in ('1567881_100', '1566848_100'):
        try:
            errors, groups, tables = validate_saved(args.root / name)
            failures += bool(errors)
            print(name, 'groups', groups, 'tables', tables, 'errors', errors)
        except (ValueError, KeyError, IndexError, OSError) as error:
            failures += 1
            print(name, 'ERROR', error)
    return 1 if failures else 0


if __name__ == '__main__':
    raise SystemExit(main())
