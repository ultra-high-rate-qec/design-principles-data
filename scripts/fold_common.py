"""Helpers shared by the plain-fold validators and the reverse-foldable (4,10) parents validator.

Binary vectors are Python ints with bit q for coordinate q. Requires only the
Python standard library.
"""
from __future__ import annotations

import hashlib
import json

from catalogue_files import data_files


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def external(ref):
    """Return the summary of an external search output referenced by path and SHA-256."""
    digest = str(ref.get("sha256", "")) if isinstance(ref, dict) else ""
    require(isinstance(ref, dict) and str(ref.get("path", "")).startswith("evidence/") and
            len(digest) == 64 and set(digest) <= set("0123456789abcdef") and
            isinstance(ref.get("summary"), dict), "Invalid external evidence reference")
    return ref["summary"]


def popcount(word):
    return bin(word).count("1")


def basis(words):
    pivots = {}
    for word in words:
        while word:
            pivot = word.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = word
                break
            word ^= pivots[pivot]
    return pivots


def member(word, pivots):
    while word:
        pivot = word.bit_length() - 1
        if pivot not in pivots:
            return False
        word ^= pivots[pivot]
    return True


def support(word):
    result = []
    while word:
        bit = word & -word
        result.append(bit.bit_length() - 1)
        word ^= bit
    return result


def vector(indices, size):
    require(isinstance(indices, list) and indices == sorted(set(indices)), "Unsorted/duplicate support")
    require(all(type(q) is int and 0 <= q < size for q in indices), "Support coordinate out of range")
    return sum(1 << q for q in indices)


def permute(word, permutation):
    return sum(1 << permutation[q] for q in support(word))


def fold(word, reps, pi):
    x = sum(((word >> q) & 1) << i for i, q in enumerate(reps))
    z = sum(((word >> pi[q]) & 1) << i for i, q in enumerate(reps))
    return x, z


def action(permutation, reps, pi):
    site = {q: i for i, r in enumerate(reps) for q in (r, pi[r])}
    out = []
    for r in reps:
        i = site[permutation[r]]
        require(site[permutation[pi[r]]] == i, "Symmetry splits a folded pair")
        swap = int(permutation[r] != reps[i])
        out.extend([3 * i + swap, 3 * i + 1 - swap, 3 * i + 2])
    require(sorted(out) == list(range(3 * len(reps))), "Invalid Pauli action")
    return out


def orbit_roots(generators):
    seen, roots = set(), []
    for q in range(len(generators[0])):
        if q in seen:
            continue
        roots.append(q)
        seen.add(q)
        pending = [q]
        while pending:
            r = pending.pop()
            for g in generators:
                if g[r] not in seen:
                    seen.add(g[r])
                    pending.append(g[r])
    return roots


def independent_indices(words):
    pivots, indices = {}, []
    for i, word in enumerate(words):
        while word:
            pivot = word.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = word
                indices.append(i)
                break
            word ^= pivots[pivot]
    return indices


def referenced(root, ref):
    path = (root / ref["path"]).resolve()
    require(root.resolve() in path.parents, "Reference escapes catalogue")
    require(path.is_file() and sha(path) == ref["sha256"], "Reference hash mismatch: " + ref["path"])
    return path


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def checksums(root):
    listed = set()
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,relative = line.split(maxsplit=1)
        require(relative not in listed, 'Duplicate checksum entry')
        listed.add(relative)
        referenced(root,dict(path=relative,sha256=digest))
    actual = {str(p.relative_to(root)) for p in data_files(root)}
    require(listed == actual,'Checksum coverage mismatch')


def validate_summary(distance, case):
    """Check the audit summary against the code's CPM and fold-map hashes and its distance bounds."""
    summary = distance['audit_summary']
    require(summary['full_evidence_included'] is False and
              summary['local_validation'] == 'algebra_and_witnesses_only' and
              distance['evidence_level'] == 'external_distance_audit_summary',
              'Compact summary cannot claim a bundled proof')
    require(summary['parent_cpm_sha256'] == case['cpm_sha256'] and
              summary['fold_map_sha256'] == case['fold_map_sha256'], 'Summary physical binding mismatch')
    parent = distance['parent']
    require(summary['reported_bounds'] == dict(parent=[parent['lower_bound'], parent['upper_bound']],
              folded=[distance['lower_bound'], distance['upper_bound']]), 'Summary bounds mismatch')
    artifacts = summary['external_artifacts']
    require(artifacts and all(set(x) == {'role','sha256'} and
              isinstance(x['sha256'], str) and len(x['sha256']) == 64 and
              all(ch in '0123456789abcdef' for ch in x['sha256']) for x in artifacts),
              'Missing or malformed external audit identifier')
    roles = {x['role'] for x in artifacts}
    require('parent_exclusion' in roles, 'Missing external parent-audit identifier')
    method = distance['lower_bound_method']
    if method == 'ceil(parent_lower_bound/2)':
        require(distance['lower_bound'] == (parent['lower_bound']+1)//2, 'Wrong inherited lower bound')
    else:
        require(method == 'direct_completed_folded_exclusion' and
                  roles & {'folded_exclusion', 'folded_audit_report'}, 'Missing external folded-audit identifier')
    require(not ({'parent_exclusion','folded_exclusion','provenance','portable_baseline',
                    'earlier_folded_exclusions'} & set(distance)), 'Compact release links to local-only evidence')
