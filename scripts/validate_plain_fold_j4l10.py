#!/usr/bin/env python3
"""Validate shared J4L10 code algebra, witnesses and compact distance metadata.

Distance records summarize external searches. Lower bounds are not recomputed.
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import fold_common as a

DEFAULT = Path(__file__).resolve().parents[1] / 'codes/plain_fold/j4l10'


def load_case(cpm, involution):
    tokens = cpm.read_text().split()
    a.require(tokens[0] == 'CPM_CSS_V1', 'Invalid CPM format')
    p, ell, jx, jz = map(int, tokens[2:6])
    a.require(p > 0 and (ell, jx, jz) == (10, 4, 4), 'Wrong parent family')
    values = list(map(int, tokens[6:]))
    a.require(len(values) == 80 and all(0 <= v < p for v in values), 'Invalid exponents')
    arrays = [values[i:i + 10] for i in range(0, 80, 10)]
    e, d = arrays[:4], arrays[4:]
    def lift(rows):
        return [sum(1 << (((t - x) % p) * 10 + l) for l, x in enumerate(row))
                for row in rows for t in range(p)]
    hx, hz = lift(e), lift(d)
    bx, bz = a.basis(hx), a.basis(hz)
    n = 10 * p
    a.require(all(a.popcount(x & z) % 2 == 0 for x in hx for z in hz), 'Noncommuting CSS checks')
    a.require(all(a.popcount(h) == 10 for h in hx + hz), 'Wrong parent check weights')
    a.require(all(sum((h >> q) & 1 for h in rows) == 4 for rows in (hx, hz) for q in range(n)),
              'Wrong parent column weights')
    sigma, offsets = involution['sigma'], involution['B']
    a.require(sorted(sigma) == list(range(10)) and len(offsets) == 10 and
              all(type(v) is int and 0 <= v < p for v in offsets), 'Invalid involution metadata')
    pi = [((q // 10 - offsets[sigma[q % 10]]) % p) * 10 + sigma[q % 10] for q in range(n)]
    tau = [((q // 10 + 1) % p) * 10 + q % 10 for q in range(n)]
    a.require(sorted(pi) == list(range(n)) and all(pi[q] != q and pi[pi[q]] == q and
              pi[tau[q]] == tau[pi[q]] for q in range(n)), 'Not a fixed-point-free plain involution')
    a.require(len(bx) == len(bz) and all(a.member(a.permute(h, pi), bz) for h in hx),
              'Involution does not interchange the check spaces')
    reps = [q for q in range(n) if q < pi[q]]
    folded = [a.fold(h, reps, pi) for h in hx]
    stabs = [x | (z << len(reps)) for x, z in folded]
    a.require(all(a.popcount((x & zz) ^ (z & xx)) % 2 == 0
                  for x, z in folded for xx, zz in folded), 'Noncommuting folded checks')
    profile = Counter(tuple(sorted(Counter((b[l] - x[l]) % p for l in range(10)).values()))
                      for x in e for b in d)
    a.require(all(all(v % 2 == 0 for v in key) for key in profile), 'Odd mixed multiplicity')
    four_free = all(len({(m[r][l] - m[s][l]) % p for l in range(10)}) == 10
                    for m in (e, d) for r in range(4) for s in range(r))
    return dict(instance=tokens[1], P=p, n=n, k=n-len(bx)-len(bz), E=e, D=d, hx=hx, hz=hz,
                bx=bx, bz=bz, pi=pi, tau=tau, reps=reps, stabs=stabs,
                folded_n=len(reps), folded_k=len(reps)-len(bx),
                checks=[dict(x=a.support(x), z=a.support(z), pauli_weight=a.popcount(x | z)) for x, z in folded],
                strict_pair_partition=set(profile) == {(2, 2, 2, 2, 2)},
                mixed_multiplicity_profile={str(k): v for k, v in sorted(profile.items())},
                no_same_side_four_cycles=four_free, cpm_sha256=a.sha(cpm),
                fold_map_sha256=a.digest(dict(pi=pi, representatives=reps)))


def logical(indices, case):
    word = a.vector(indices, case['n'])
    a.require(word and all(a.popcount(word & h) % 2 == 0 for h in case['hz']) and
              not a.member(word, case['bx']), 'Witness is not a nontrivial parent X logical')
    return word


def validate_case(root, row):
    definition = a.read(a.referenced(root, row['definition']))
    distance = a.read(a.referenced(root, row['distance_record']))
    case = load_case(a.referenced(root, row['parent_cpm']), definition['plain_involution'])
    a.require(row['task_id'] == definition['task_id'] == distance['task_id'] == case['instance'], 'Wrong code identity')
    a.require((row['J'], row['L'], row['P'], row['n'], row['k']) ==
              (4, 10, case['P'], case['folded_n'], case['folded_k']), 'Wrong folded parameters')
    a.require(all(definition[k] == row[k] for k in ('J', 'L', 'P', 'n', 'k')), 'Definition parameters mismatch')
    a.require(definition['fold_representatives'] == case['reps'] and
              definition['fold_partners'] == [case['pi'][q] for q in case['reps']], 'Wrong folded coordinates')
    a.require(definition['checks'] == case['checks'] and
              definition['independent_check_indices'] == a.independent_indices(case['stabs']), 'Wrong sparse checks')
    maximum = max(c['pauli_weight'] for c in case['checks'])
    a.require(row['max_check_weight'] == definition['max_check_weight'] == maximum, 'Wrong check weight')
    for key in ('strict_pair_partition', 'mixed_multiplicity_profile', 'no_same_side_four_cycles'):
        a.require(definition[key] == case[key], 'Construction audit mismatch: '+key)
    parent = distance['parent']
    plo, phi = parent['lower_bound'], parent['upper_bound']
    lo, hi = distance['lower_bound'], distance['upper_bound']
    a.require(1 <= plo <= phi and (plo+1)//2 <= lo <= hi, 'Inconsistent distance bounds')
    a.require((parent['n'], parent['k']) == (case['n'], case['k']) and
              definition['parent'] == dict(parent, cpm_sha256=case['cpm_sha256']), 'Wrong parent parameters')
    a.require(parent['exact_distance'] == (plo if plo == phi else None) and
              parent['status'] == ('exact' if plo == phi else 'bounded'), 'False parent exact claim')
    a.require(distance['status'] == row['distance_status'] == ('exact' if lo == hi else 'bounded') and
              row['d'] == definition['exact_distance'] == distance['exact_distance'] == (lo if lo == hi else None) and
              (row['lower_bound'], row['upper_bound']) == (lo, hi), 'False folded exact claim')
    a.require(distance['parent_cpm_sha256'] == case['cpm_sha256'], 'Distance matrix digest mismatch')
    parent_word = logical(distance['parent_witness_support'], case)
    a.require(a.popcount(parent_word) == phi, 'Parent witness does not attain upper bound')
    witness = distance['folded_witness']
    word = logical(witness['parent_support'], case)
    x, z = a.fold(word, case['reps'], case['pi'])
    a.require((a.support(x), a.support(z)) == (witness['x'], witness['z']) and a.popcount(x | z) == hi,
              'Folded witness does not attain upper bound')
    a.require(distance['schema'] == 'plain-folded-pp-distance-summary-v1', 'Unsupported distance schema; only the summary schema is shared')
    # The distance-summary schema is shared by the two J4 families.
    a.validate_summary(distance, case)
    a.require(row['evidence_level'] == distance['evidence_level'], 'Wrong summary validation scope')
    return case



def validate_catalogue(root=DEFAULT):
    root = root.resolve()
    a.checksums(root)
    cat = a.read(root/'catalogue.json')
    a.require(cat['schema'] == 'plain-folded-pp-j4l10-catalogue-v1' and cat['family'] == dict(J=4, L=10),
              'Wrong J4L10 catalogue')
    rows = cat['codes']
    a.require(len(rows) == len({r['task_id'] for r in rows}) == cat['total_count'] == 33, 'Missing/duplicate code')
    a.require(cat['evidence_level'] == 'external_distance_audit_summary', 'Wrong catalogue validation scope')
    for row in rows:
        a.require(a.read(a.referenced(root, row['distance_record']))['schema'] ==
                  'plain-folded-pp-distance-summary-v1', 'Shared catalogue contains an evidence record that is not a summary')
        validate_case(root, row)
    a.require(cat['exact_count'] == sum(r['distance_status'] == 'exact' for r in rows) == 10 and
              cat['bounded_count'] == sum(r['distance_status'] == 'bounded' for r in rows) == 23 and
              cat['selected_count'] == sum(r['selected'] for r in rows) == 25,
              'Wrong completion/selection counts')
    return len(rows)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--directory', type=Path, default=DEFAULT)
    print('OK:', validate_catalogue(p.parse_args().directory),
          'J4L10 plain folds (10 exact, 23 bounded); algebra, witnesses and metadata checked; lower-bound evidence is external')
