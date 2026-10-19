#!/usr/bin/env python3
"""Validate the (4,10) plain-involution CSS parents and their distance records.

Exclusion outputs are kept outside the repository. Each record carries a
summary of each exclusion output it uses, identified by SHA-256, and the
summaries are checked. Distances are not recomputed.
"""
import argparse
from collections import Counter
from pathlib import Path

from fold_common import basis, checksums, external, member, permute, popcount, read, referenced, require, sha, vector

DEFAULT = Path(__file__).resolve().parents[1] / 'codes/plain_fold/j4l10'


def audit(root, record):
    cpm = referenced(root, record['cpm'])
    meta = read(referenced(root, record['involution_metadata']))
    tok = cpm.read_text().split()
    require(tok[:2] == ['CPM_CSS_V1', record['id']], 'Code identity mismatch')
    p, ell, jx, jz = map(int, tok[2:6])
    require(p == record['P'] and (ell, jx, jz) == (10, 4, 4), 'Wrong family')
    entries = list(map(int, tok[6:]))
    require(len(entries) == 80 and all(0 <= q < p for q in entries), 'Invalid exponent array')
    arrays = [entries[i:i + ell] for i in range(0, 80, ell)]
    e, d = arrays[:4], arrays[4:]
    require(meta['E'] == e and meta['D'] == d and meta['P'] == p and meta['cpm_sha256'] == sha(cpm), 'Metadata mismatch')
    sigma, offsets = meta['sigma'], meta['B']
    require(sorted(sigma) == list(range(ell)) and len(offsets) == ell, 'Invalid involution metadata')
    n = p * ell
    def lift(matrix):
        return [sum(1 << (((t - x) % p) * ell + col) for col, x in enumerate(row))
                for row in matrix for t in range(p)]
    hx, hz = lift(e), lift(d)
    bx, bz = basis(hx), basis(hz)
    require(all(popcount(a & b) % 2 == 0 for a in hx for b in hz), 'CSS checks do not commute')
    require((n, n - len(bx) - len(bz)) == (record['n'], record['k']), 'Rank/dimension mismatch')
    require(all(popcount(h) == 10 for h in hx + hz), 'Check weight mismatch')
    require(all(sum((h >> q) & 1 for h in rows) == 4 for rows in (hx, hz) for q in range(n)), 'Column weight mismatch')
    for matrix in (e, d):
        require(all(len({(matrix[r][col] - matrix[s][col]) % p for col in range(10)}) == 10
                    for r in range(4) for s in range(r)), 'Same-side four-cycle')
    profile = Counter()
    for a in e:
        for b in d:
            groups = Counter((b[l] - a[l]) % p for l in range(ell))
            require(all(v % 2 == 0 for v in groups.values()), 'Odd mixed multiplicity')
            profile[str(tuple(sorted(groups.values())))] += 1
    require(dict(profile) == record['mixed_multiplicity_profile'], 'Construction profile mismatch')
    pi = [((q // ell - offsets[sigma[q % ell]]) % p) * ell + sigma[q % ell] for q in range(n)]
    tau = [((q // ell + 1) % p) * ell + q % ell for q in range(n)]
    require(sorted(pi) == list(range(n)) and all(pi[q] != q and pi[pi[q]] == q and pi[tau[q]] == tau[pi[q]]
                                                for q in range(n)), 'Not a fixed-point-free plain involution')
    require(len(bx) == len(bz) and all(member(permute(h, pi), bz) for h in hx), 'Involution does not swap check spaces')
    require(set(permute(h, tau) for h in hx) == set(hx) and set(permute(h, tau) for h in hz) == set(hz), 'Invalid translation symmetry')
    reps = [q for q in range(n) if q < pi[q]]
    def fold_weight(word):
        return sum(bool(((word >> q) | (word >> pi[q])) & 1) for q in reps)
    require(all(fold_weight(h) == 10 for h in hx), 'Folded generator weight mismatch')
    require((len(reps), len(reps) - len(bx)) == (record['plain_fold']['n'], record['plain_fold']['k']), 'Fold dimension mismatch')
    return dict(n=n, p=p, hx=hx, hz=hz, bx=bx, pi=pi, fold_weight=fold_weight)


def even_weight_kernel(case, rows):
    total = 0
    for r in rows:
        require(type(r) is int and 0 <= r < len(case['hz']), 'Bad parity certificate')
        total ^= case['hz'][r]
    require(total == (1 << case['n']) - 1, 'Invalid even-normalizer certificate')


def verify_exclusion(raw, case, record, cutoff):
    require(raw['instance'] == record['id'] and raw['n'] == case['n'] and raw['P'] == case['p'] and raw['base_columns'] == 10,
            'Exclusion input mismatch')
    require(raw['mode'] == 'css' and raw['side'] == 'X' and raw['max_weight'] == cutoff and raw['qc_root_reduction'], 'Wrong exclusion request')
    require(raw['effective_max_weight'] == cutoff - cutoff % 2 and raw['kernel_even_weight'], 'Wrong parity cutoff')
    begin, end = raw['root_start'], raw['root_end']
    require(type(begin) is int and type(end) is int and 0 <= begin < end <= 10, 'Wrong root range')
    require(raw['complete'] and not raw['found'] and raw['witness'] is None and
            raw['completed_roots'] == list(range(begin, end)) and not raw.get('speculative_roots', []), 'Incomplete exclusion')
    return list(range(begin, end))


def validate_record(root, entry):
    record = read(referenced(root, entry['record']))
    case = audit(root, record)
    require((entry['id'], entry['n'], entry['k'], entry['lower_bound'], entry['upper_bound']) ==
            (record['id'], record['n'], record['k'], record['lower_bound'], record['upper_bound']), 'Catalogue/record mismatch')
    witness = vector(record['parent_X_witness_support'], case['n'])
    require(witness and all(popcount(witness & h) % 2 == 0 for h in case['hz']) and not member(witness, case['bx']), 'Trivial or nonlogical upper witness')
    require(popcount(witness) == record['upper_bound'], 'Upper bound not attained')
    z = permute(witness, case['pi'])
    require(all(popcount(z & h) % 2 == 0 for h in case['hx']), 'Transported Z witness invalid')
    even_weight_kernel(case, record['kernel_even_weight_rows'])
    cutoff = record['lower_bound'] - 1
    roots = []
    for ref in record['lower_exclusion_records']:
        roots.extend(verify_exclusion(external(ref), case, record, cutoff))
    require(sorted(roots) == list(range(10)), 'Missing/duplicate lower-proof roots')
    require(record['lower_bound'] <= record['upper_bound'] and
            (record['distance_status'] == 'exact') == (record['lower_bound'] == record['upper_bound']), 'Invalid exact-distance status')
    require(entry['distance_status'] == record['distance_status'] and record['family_distance_optimality'] == 'not_established', 'Wrong optimality/status label')
    partial = record['unfinished_next_cutoff']
    if partial:
        roots = []
        for ref in partial['completed_exclusions']:
            roots.extend(verify_exclusion(external(ref), case, record, partial['cutoff']))
        require(sorted(roots) == partial['completed_roots'] and len(set(roots)) == len(roots), 'Partial coverage mismatch')
        require(sorted(set(range(10)) - set(roots)) == partial['unresolved_roots'], 'Wrong retry roots')
    folded = vector(record['plain_fold']['upper_witness_parent_support'], case['n'])
    require(folded and all(popcount(folded & h) % 2 == 0 for h in case['hz']) and not member(folded, case['bx']), 'Bad folded logical witness')
    require(case['fold_weight'](folded) == record['plain_fold']['upper_bound'], 'Wrong folded symbol weight')
    require(record['plain_fold']['lower_bound_from_parent'] == (record['lower_bound'] + 1) // 2, 'Wrong inherited folded floor')
    return record


def validate(root):
    catalogue = read(root / 'parent_catalogue.json')
    checksums(root)
    require(len({e['id'] for e in catalogue['codes']}) == len(catalogue['codes']), 'Duplicate code')
    records = [validate_record(root, entry) for entry in catalogue['codes']]
    require(sum(r['distance_status'] == 'exact' for r in records) == catalogue['exact_count'], 'Wrong exact count')
    print('PASS:', len(records), 'physical parents;', catalogue['exact_count'], 'exact,', len(records) - catalogue['exact_count'], 'bounded')
    return records


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=DEFAULT)
    args = parser.parse_args()
    validate(args.directory.resolve())
