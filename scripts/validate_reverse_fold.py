#!/usr/bin/env python3
"""Rebuild every reversing fold in codes/reverse_fold from its spec and check the catalogues.

Each (J,L) family directory has a catalogue, spec files, fold logicals in
witnesses.json and a SHA256SUMS manifest; catalogue.json at the top indexes the
families. The certificate searches behind the lower bounds are not in the
repository and are not rerun.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from catalogue_files import data_files
from fold_common import basis, popcount, require, sha

DEFAULT = Path(__file__).resolve().parents[1] / 'codes/reverse_fold'
FAMILIES = ('j3l8', 'j3l10', 'j3l12', 'j3l14', 'j4l10', 'j4l12', 'j4l14', 'j4l16')
STATUSES = ('exact', 'bracketed', 'upper_bound_only')


def rank(rows):
    return len(basis(rows))


def lift(exponents, P):
    """Block-major rows: row (j, s) meets column c*P + ((s - exponents[j][c]) mod P)."""
    return [sum(1 << (c * P + (s - row[c]) % P) for c in range(len(row))) for row in exponents for s in range(P)]


def fold(spec):
    """Return (n, folded checks) of the fold, checking the parent, the involution and the folded checks."""
    P, E, rho, sigma, A, B = (spec[key] for key in ('P', 'E', 'rho', 'sigma', 'A', 'B'))
    J, L = len(E), len(E[0])
    require(sorted(rho) == list(range(J)) and sorted(sigma) == list(range(L)), 'rho or sigma is not a permutation')
    D = [[(A[j] + B[c] - E[rho[j]][sigma[c]]) % P for c in range(L)] for j in range(J)]
    hx, hz = lift(E, P), lift(D, P)
    require(all(popcount(x & z) % 2 == 0 for x in hx for z in hz), 'parent X and Z checks do not commute')
    n = L * P
    pi = [sigma[q // P] * P + (-(q % P) - B[sigma[q // P]]) % P for q in range(n)]
    require(all(pi[q] != q and pi[pi[q]] == q for q in range(n)), 'involution is not fixed-point free')

    def moved(row):
        return sum(1 << pi[q] for q in range(n) if row >> q & 1)

    require({moved(h) for h in hx} == set(hz), 'involution does not exchange the parent X and Z checks')
    sites = [q for q in range(n) if q < pi[q]]
    nf = len(sites)
    folded = []
    for h in hx:
        x = sum(1 << i for i, q in enumerate(sites) if h >> q & 1)
        z = sum(1 << i for i, q in enumerate(sites) if h >> pi[q] & 1)
        folded.append((x, z))
    require(all((popcount(x1 & z2) + popcount(z1 & x2)) % 2 == 0
                for x1, z1 in folded for x2, z2 in folded), 'folded checks do not commute')
    return nf, folded


def rebuild(spec):
    """Return (n, k) of the fold."""
    nf, folded = fold(spec)
    return nf, nf - rank([x | (z << nf) for x, z in folded])


def code_hash(spec):
    """sha256 of the folded X matrix bytes, b'|', the Z matrix bytes (uint8, row-major); 16 hex digits."""
    nf, folded = fold(spec)
    X = bytes(x >> i & 1 for x, _ in folded for i in range(nf))
    Z = bytes(z >> i & 1 for _, z in folded for i in range(nf))
    return hashlib.sha256(X + b'|' + Z).hexdigest()[:16]


def check_distance(distance, where):
    status, lower, upper = distance['status'], distance['lower_bound'], distance['upper_bound']
    require(status in STATUSES and type(upper) is int, f'{where}: invalid distance record')
    if status == 'exact':
        require(lower == upper, f'{where}: exact distance needs equal bounds')
    elif status == 'bracketed':
        require(type(lower) is int and lower < upper, f'{where}: bracketed distance needs lower < upper')
    else:
        require(lower is None, f'{where}: upper-bound-only distance has a lower bound')


def check_lower_bound_summary(record, where):
    """An external search summary must exclude every weight below the lower bound of this code."""
    summary = record.get('lower_bound_summary')
    if summary is None:
        return
    require(summary['excluded_through_weight'] == record['distance']['lower_bound'] - 1,
            f'{where}: excluded weight does not match the lower bound')
    if 'code_sha256_16' in summary:
        require(summary['code_sha256_16'] == code_hash(record['spec']),
                f'{where}: certificate code hash does not match the rebuilt fold')


def checksums(root):
    listed = {}
    for line in (root / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        require(name not in listed, f'{root.name}: duplicate checksum entry')
        listed[name] = digest
    actual = {str(p.relative_to(root)) for p in data_files(root)}
    require(set(listed) == actual, f'{root.name}: checksum inventory does not match the data files')
    for name, digest in listed.items():
        require(sha(root / name) == digest, f'{root.name}: checksum mismatch: {name}')


def inside(root, relative, where):
    path = (root / relative).resolve()
    require(root.resolve() in path.parents and path.is_file(), f'{where}: definition outside its family directory')
    return path


def validate_witnesses(root):
    """Check every fold logical in a family's witnesses.json against its rebuilt spec; return the count."""
    root = Path(root).resolve()
    doc = json.loads((root / 'witnesses.json').read_text())
    require(doc['schema'] == 'reversing-fold-spec-witnesses-v1', 'wrong witness schema')
    entries = {e['id']: e for e in json.loads((root / 'catalogue.json').read_text())['codes']
               if e['definition']['path'].startswith('specs/')}
    for ident, w in doc['witnesses'].items():
        require(ident in entries, f'witness for {ident}, which is not a spec file in the catalogue')
        spec = json.loads((root / entries[ident]['definition']['path']).read_text())['spec']
        nf, folded = fold(spec)
        x, z = sum(1 << i for i in set(w['x'])), sum(1 << i for i in set(w['z']))
        weight = popcount(x | z)
        stabilizers = [a | (b << nf) for a, b in folded]
        require(len(set(w['x'])) == len(w['x']) and len(set(w['z'])) == len(w['z']) and (x | z) >> nf == 0,
                f'{ident}: malformed witness')
        require(weight == w['weight'] == entries[ident]['distance']['upper_bound'],
                f'{ident}: witness weight does not equal the recorded upper bound')
        require(all((popcount(x & b) + popcount(z & a)) % 2 == 0 for a, b in folded),
                f'{ident}: witness does not commute with the folded checks')
        require(rank(stabilizers + [x | (z << nf)]) > rank(stabilizers), f'{ident}: witness is a stabilizer')
    return len(doc['witnesses'])


def validate_family(root):
    """Rebuild every fold of one family; return (folds, witnesses)."""
    root = Path(root).resolve()
    checksums(root)
    catalogue = json.loads((root / 'catalogue.json').read_text())
    require(catalogue['schema'] == 'reversing-fold-catalogue-v2', f'{root.name}: wrong catalogue schema')
    J, L = catalogue['family']['J'], catalogue['family']['L']
    require(root.name == f'j{J}l{L}', f'{root.name}: catalogue family does not match the directory')
    codes = catalogue['codes']
    require(catalogue['count'] == len(codes) == len({e['id'] for e in codes}), f'{root.name}: catalogue count or ids wrong')
    for entry in codes:
        where = entry['id']
        path = inside(root, entry['definition']['path'], where)
        require(sha(path) == entry['definition']['sha256'], f'{where}: definition hash mismatch')
        record = json.loads(path.read_text())
        if record['schema'] == 'reversing-fold-spec-v1':
            source = record
            require(record['id'] == where and record['distance'] == entry['distance'],
                    f'{where}: catalogue does not match its definition')
            check_lower_bound_summary(record, where)
        else:
            require(record['schema'] == 'reverse-foldable-pp-parent-v1', f'{where}: unknown definition schema')
            source = record['source_folded_entry']
        require(entry['family'] == root.name and (entry['J'], entry['L']) == (J, L) and
                all(source[key] == entry[key] for key in ('family', 'J', 'L', 'P', 'n', 'k')),
                f'{where}: catalogue does not match its definition')
        if 'lower_bound_record' in entry['distance']:
            inside(root, entry['distance']['lower_bound_record'], where)
        spec = source['spec']
        require(spec['P'] == entry['P'] and (len(spec['E']), len(spec['E'][0])) == (J, L),
                f'{where}: spec shape does not match J, L and P')
        check_distance(entry['distance'], where)
        n, k = rebuild(spec)
        require(n == entry['n'] == L * entry['P'] // 2, f'{where}: rebuilt n {n} != {entry["n"]}')
        require(k == entry['k'], f'{where}: rebuilt k {k} != {entry["k"]}')
    return len(codes), validate_witnesses(root)


def validate_all(root=DEFAULT):
    """Check the family index and every family; return the totals."""
    root = Path(root).resolve()
    index = json.loads((root / 'catalogue.json').read_text())
    require(index['schema'] == 'reversing-fold-family-index-v1', 'wrong family index schema')
    families = index['families']
    require([f['id'] for f in families] == list(FAMILIES) and
            sorted(p.name for p in root.iterdir() if p.is_dir()) == sorted(FAMILIES),
            'family index does not match the family directories')
    folds = witnesses = 0
    for item in families:
        base = root / item['id']
        require(item['catalogue']['path'] == f"{item['id']}/catalogue.json" and
                sha(base / 'catalogue.json') == item['catalogue']['sha256'],
                f"family index does not pin {item['id']}/catalogue.json")
        count, checked = validate_family(base)
        statuses = [e['distance']['status'] for e in json.loads((base / 'catalogue.json').read_text())['codes']]
        require(item['count'] == count and all(item[s] == statuses.count(s) for s in STATUSES),
                f"family index counts are wrong for {item['id']}")
        folds += count
        witnesses += checked
    require(index['count'] == folds, 'family index total is wrong')
    return dict(families=len(families), folds=folds, witnesses=witnesses)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=DEFAULT)
    totals = validate_all(parser.parse_args().directory)
    print(f"OK: {totals['folds']} reversing folds in {totals['families']} families rebuilt, "
          f"{totals['witnesses']} fold logicals checked")
