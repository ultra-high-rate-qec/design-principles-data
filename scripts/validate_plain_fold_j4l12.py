#!/usr/bin/env python3
"""Validate shared J4L12 code algebra, witnesses and distance-summary metadata.

Distance records summarize external searches. Lower bounds are not recomputed.
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import fold_common as a

DEFAULT = Path(__file__).resolve().parents[1] / 'codes/plain_fold/j4l12'
FLAGSHIP = 'plain412_six_060b7201d7_t61_p41_06'
pc = int.bit_count


def load_case(path, involution, representatives=None):
    tokens = path.read_text().split()
    a.require(tokens[0] == 'CPM_CSS_V1', 'Invalid parent CPM')
    p, ell, jx, jz = map(int, tokens[2:6])
    a.require(p > 0 and (ell, jx, jz) == (12, 4, 4), 'Wrong J4L12 family')
    values = list(map(int, tokens[6:]))
    a.require(len(values) == 96 and all(0 <= x < p for x in values), 'Invalid exponents')
    arrays = [values[i:i+12] for i in range(0, 96, 12)]
    e, d = arrays[:4], arrays[4:]
    def lift(matrix):
        return [sum(1 << (((t-x) % p)*12+l) for l, x in enumerate(row))
                for row in matrix for t in range(p)]
    hx, hz = lift(e), lift(d)
    n = 12*p
    a.require(all(pc(x & z) % 2 == 0 for x in hx for z in hz), 'CSS commutation failed')
    a.require(all(pc(h) == 12 for h in hx+hz), 'Wrong parent check weights')
    a.require(all(sum((h >> q) & 1 for h in rows) == 4 for rows in (hx, hz) for q in range(n)),
              'Wrong parent column weights')
    a.require(all(len({(m[i][l]-m[j][l]) % p for l in range(12)}) == 12
                  for m in (e, d) for i in range(4) for j in range(i)), 'Same-side four-cycle')
    a.require(all(sorted(Counter((z[l]-x[l]) % p for l in range(12)).values()) == [2]*6
                  for x in e for z in d), 'Not strict pair partition')
    sigma, offsets = involution['sigma'], involution['B']
    a.require(sorted(sigma) == list(range(12)) and len(offsets) == 12 and
              all(type(x) is int and 0 <= x < p for x in offsets), 'Invalid involution metadata')
    pi = [((q//12-offsets[sigma[q % 12]]) % p)*12+sigma[q % 12] for q in range(n)]
    tau = [((q//12+1) % p)*12+q % 12 for q in range(n)]
    a.require(sorted(pi) == list(range(n)) and
              all(pi[q] != q and pi[pi[q]] == q and pi[tau[q]] == tau[pi[q]] for q in range(n)),
              'Not a fixed-point-free plain involution')
    a.require({a.permute(h, pi) for h in hx} == set(hz), 'Involution does not exchange check sets')
    a.require({a.permute(h, tau) for h in hx} == set(hx) and
              {a.permute(h, tau) for h in hz} == set(hz), 'Translation is not a symmetry')
    reps = representatives if representatives is not None else [q for q in range(n) if q < pi[q]]
    a.require(len(reps) == n//2 and len(set(reps)) == n//2 and
              sorted(reps+[pi[q] for q in reps]) == list(range(n)), 'Invalid fold representatives')
    bx, bz = a.basis(hx), a.basis(hz)
    folded = [a.fold(h, reps, pi) for h in hx]
    stabs = [x | (z << len(reps)) for x, z in folded]
    a.require(all(pc((x & zz) ^ (z & xx)) % 2 == 0
                  for x, z in folded for xx, zz in folded), 'Folded checks do not commute')
    a.require(len(a.basis(stabs)) == len(bx) == len(bz), 'Folded rank mismatch')
    parity = 0
    for h in hz[:p]:
        parity ^= h
    a.require(parity == (1 << n)-1, 'Even-normalizer certificate failed')
    return dict(instance=tokens[1], P=p, n=n, k=n-len(bx)-len(bz), E=e, D=d,
        hx=hx, hz=hz, bx=bx, bz=bz, pi=pi, tau=tau, reps=reps, stabs=stabs,
        folded_n=len(reps), folded_k=len(reps)-len(bx), cpm_sha256=a.sha(path),
        checks=[dict(x=a.support(x), z=a.support(z), pauli_weight=pc(x | z)) for x, z in folded],
        fold_map_sha256=a.digest(dict(pi=pi, representatives=reps)))


def logical(indices, case):
    word = a.vector(indices, case['n'])
    a.require(word and all(pc(word & h) % 2 == 0 for h in case['hz']) and
              not a.member(word, case['bx']), 'Invalid parent logical witness')
    return word


def validate_case(root, entry):
    code = a.read(a.referenced(root, entry['definition']))
    distance = a.read(a.referenced(root, entry['distance_record']))
    case = load_case(a.referenced(root, entry['parent_cpm']), code['plain_involution'], code['fold_representatives'])
    a.require(entry['task_id'] == code['task_id'] == distance['task_id'] and
              code['source_instance'] == case['instance'], 'Code identity mismatch')
    a.require((entry['J'], entry['L'], entry['P'], entry['n'], entry['k']) ==
              (4, 12, case['P'], case['folded_n'], case['folded_k']), 'Wrong parameters')
    a.require(all(code[k] == entry[k] for k in ('J', 'L', 'P', 'n', 'k')), 'Definition parameter mismatch')
    a.require(code['checks'] == case['checks'] and
              code['independent_check_indices'] == a.independent_indices(case['stabs']) and
              code['fold_partners'] == [case['pi'][q] for q in case['reps']], 'Explicit checks/coordinates do not reconstruct')
    a.require(code['max_check_weight'] == entry['max_check_weight'] ==
              max(c['pauli_weight'] for c in case['checks']), 'Incorrect check weight')
    parent = distance['parent']
    plo, phi = parent['lower_bound'], parent['upper_bound']
    lo, hi = distance['lower_bound'], distance['upper_bound']
    a.require(1 <= plo <= phi and (plo+1)//2 <= lo <= hi, 'Inconsistent bounds')
    a.require((parent['n'], parent['k']) == (case['n'], case['k']) and
              code['parent'] == dict(parent, cpm_sha256=case['cpm_sha256']), 'Wrong parent record')
    a.require(parent['status'] == ('exact' if plo == phi else 'bounded') and
              parent['exact_distance'] == (plo if plo == phi else None), 'False parent exactness')
    a.require(entry['distance_status'] == distance['status'] == ('exact' if lo == hi else 'bounded') and
              entry['d'] == code['exact_distance'] == distance['exact_distance'] == (lo if lo == hi else None)
              and (entry['lower_bound'], entry['upper_bound']) == (lo, hi), 'False folded exactness')
    a.require(distance['parent_cpm_sha256'] == case['cpm_sha256'], 'Distance refers to another matrix')
    a.require(pc(logical(distance['parent_witness_support'], case)) == phi, 'Wrong parent upper witness')
    witness = distance['folded_witness']
    word = logical(witness['parent_support'], case)
    x, z = a.fold(word, case['reps'], case['pi'])
    a.require((a.support(x), a.support(z)) == (witness['x'], witness['z']) and pc(x | z) == hi,
              'Wrong folded upper witness; Y counts once')
    a.require(distance['schema'] == 'plain-folded-pp-distance-summary-v1', 'Unsupported distance schema; only the summary schema is shared')
    a.validate_summary(distance, case)
    return case



def validate_catalogue(root=DEFAULT):
    root = root.resolve()
    a.checksums(root)
    catalogue = a.read(root/'catalogue.json')
    a.require(catalogue['schema'] == 'plain-folded-pp-j4l12-catalogue-v1' and
              catalogue['family'] == dict(J=4, L=12), 'Wrong catalogue family')
    entries = catalogue['codes']
    a.require(len(entries) == len({e['task_id'] for e in entries}) == catalogue['total_count'] == 4,
              'Missing or duplicate realization')
    a.require(len({(e['n'],e['k']) for e in entries}) == 4, 'Duplicate active code parameters')
    for entry in entries:
        validate_case(root, entry)
    parent_exact = sum(a.read(a.referenced(root, e['distance_record']))['parent']['status'] == 'exact'
                       for e in entries)
    a.require(catalogue['parent_exact_count'] == parent_exact and
              catalogue['parent_bounded_count'] == len(entries)-parent_exact, 'Wrong parent status counts')
    exact = sum(e['distance_status'] == 'exact' for e in entries)
    a.require(catalogue['exact_count'] == exact and catalogue['bounded_count'] == len(entries)-exact,
              'Wrong exact/bounded counts')
    a.require(catalogue['selected_count'] == sum(e['selected'] for e in entries) == 4 and
              sorted(e['P'] for e in entries if e['selected']) == [31, 41, 61, 83], 'Wrong selected size points')
    listed = {e[field]['path'] for e in entries for field in ('parent_cpm', 'definition', 'distance_record')}
    present = {f'{folder}/{path.name}' for folder in ('parents', 'instances', 'distance')
               for path in (root/folder).iterdir()}
    a.require(present == listed, 'Uncatalogued code file')
    return len(entries)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=DEFAULT)
    print('OK:', validate_catalogue(parser.parse_args().directory),
          'J4L12 codes; algebra, witnesses and metadata checked; lower-bound evidence is external')
